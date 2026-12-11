#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import os
import sys
import shutil
import argparse
import tempfile
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from typing import Optional
from intervaltree import IntervalTree
import HTSeq
import vcf


def status_message(msg):
    print(msg)
    sys.stdout.flush()


def remove(infile):
    if os.path.isfile(infile):
        os.remove(infile)
    elif os.path.isdir(infile):
        shutil.rmtree(infile)


def run_cmd(cmd, msg=None):
    """ """
    status_message(cmd)
    if "," in msg:
        begin, finish = msg.split(",")
        status_message(begin)
    else:
        finish = msg
    try:
        subprocess.check_output(
            cmd,
            shell=True,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as err:
        error_msg = "Error happend!: {}\n{}".format(err, err.output)
    else:
        error_msg = ""
    if not error_msg:
        status_message(finish)
        return True
    else:
        status_message(error_msg)
        return False


@dataclass
class TrxInfo:
    trx_id: Optional[str] = None
    prime: Optional[int] = None

    def __hash__(self) -> int:
        return hash(self.trx_id) ^ hash(self.prime)

    def __eq__(self, other):
        return self.trx_id == other.trx_id and self.prime + other.prime == 8


def parse_reference_gtf(in_file, extended_length=10):
    gtf_file = HTSeq.GFF_Reader(in_file)
    trx_to_exon = defaultdict(list)
    forest_boundary = {}
    forest_transcripts = {}

    forest_exons = {"+": {}, "-": {}}

    for feature in gtf_file:
        gene_name = feature.attr.get("gene_name") or feature.attr.get("gene")

        if feature.type == "exon":
            trx_id = feature.attr["transcript_id"]
            trx_to_exon[trx_id].append(feature.iv)

    for trx_id in trx_to_exon:
        exon_list = trx_to_exon[trx_id]
        exon_list.sort(key=lambda x: x.start)  # type: ignore
        first_exon = exon_list[0]
        strand = first_exon.strand
        chrom = first_exon.chrom

        if chrom in forest_boundary:
            tree_boundary = forest_boundary[chrom]
        else:
            tree_boundary = IntervalTree()
            forest_boundary[chrom] = tree_boundary

        if chrom in forest_transcripts:
            tree_transcripts = forest_transcripts[chrom]
        else:
            tree_transcripts = IntervalTree()
            forest_transcripts[chrom] = tree_transcripts

        # annotated exons
        if chrom in forest_exons[strand]:
            tree_exons = forest_exons[strand][chrom]
        else:
            tree_exons = IntervalTree()
            forest_exons[strand][chrom] = tree_exons

        for _exon in exon_list:
            chrom = _exon.chrom
            start = _exon.start
            end = _exon.end

            trx_id_info = TrxInfo(trx_id, 5)
            tree_boundary.addi(
                start - extended_length, start + extended_length, trx_id_info
            )

            trx_id_info = TrxInfo(trx_id, 3)
            tree_boundary.addi(
                end - extended_length, end + extended_length, trx_id_info
            )

            tree_transcripts.addi(
                start - extended_length, end + extended_length, trx_id
            )

            # annotated exons
            tree_exons.addi(start - extended_length, end + extended_length)

    return forest_boundary, forest_transcripts, forest_exons


@dataclass
class Region:
    """Class to store the information of genomic region."""

    chrom: str
    start: int
    end: int
    strand: str
    trx_id: str

    def __repr__(self) -> str:
        """Get a string representation of an Exon."""
        return (
            f"Region({self.chrom}:{self.start}-{self.end}:{self.strand}--{self.trx_id})"
        )

    def __hash__(self) -> int:
        """Hash an exon."""
        return (
            hash(self.chrom)
            ^ hash(self.start)
            ^ hash(self.end)
            ^ hash(self.strand)
            ^ hash(self.trx_id)
        )

    def to_bed(self) -> str:
        # chr5»■■■130898010»■■130898011»■■trx_id»■■■.»■■-
        return (
            f"{self.chrom}\t{self.start}\t{self.end}\t{self.trx_id}\t.\t{self.strand}"
        )

    def __str__(self) -> str:
        # return f"{self.chrom}:{self.start}-{self.end}({self.strand})"
        return f"{self.chrom}:{self.start}-{self.end}:{self.strand}"


# FIX(prostate): temp files are registered here and removed at the end of main
_TMP_FILES = []


def isoseq_gtf_parser(in_gtf):
    """Read ScanNLS GTF file, obtain mega-exon regions (chrm, start, end) for NLS transcript."""
    tmp_file = tempfile.NamedTemporaryFile(delete=False)
    _TMP_FILES.append(tmp_file.name)

    # .»■■scannls»transcript»■.»■■.»■■.»■■.»■■.»■■sr "8"; osr "8"; transcript_id "003077"; gene_id "2790";

    # dict of SR and OSR
    sr_dict = {}
    pat = re.compile(r'(\S+)\s"(\S+)"')
    with open(in_gtf) as in_f, open(tmp_file.name, "w") as out_f:
        for line in in_f:
            if "insertion" not in line and "\ttranscript\t" not in line:
                out_f.write(line)
            elif "\ttranscript\t" in line:
                # sr "8"; osr "8"; transcript_id "003077"; gene_id "2790";
                tmp = line.rstrip().split("\t")
                feature_dict = dict(pat.findall(tmp[8]))
                trx_id = str(feature_dict["transcript_id"])
                sr = int(feature_dict["sr"])
                osr = int(feature_dict["osr"])
                sr_dict[trx_id] = {"SR": sr, "OSR": osr}

    trx_to_segment_id_region_dict = {}
    trx_to_segment_id_gtf_lines_dict = {}

    # trx_id => segment_id => exons
    trx_to_segment_id_exons_dict = {}

    # trx_id => segment_id => category and subcategory
    trx_to_segment_id_category_dict = {}

    # trx_id => segment_id => associated_gene
    trx_to_segment_id_associated_gene_dict = {}

    # trx_id => segment_id => overlapped_gene
    trx_to_segment_id_overlapped_gene_dict = {}

    # trx_id => segment_id => associated_transcript length
    trx_to_segment_id_ref_length_dict = {}

    gtf_file = HTSeq.GFF_Reader(tmp_file)
    for feature in gtf_file:
        strand = feature.iv.strand
        chrom = feature.iv.chrom
        start = feature.iv.start
        end = feature.iv.end
        if feature.type == "exon":
            _exon = feature.iv
            gff_line = feature.get_gff_line()
            trx_id = str(feature.attr["transcript_id"])
            gene_id = str(feature.attr["gene_id"])

            category = feature.attr.get("category")
            subcategory = feature.attr.get("subcategory")
            associated_gene = feature.attr.get("associated_gene")
            overlapped_gene = feature.attr.get("overlapped_gene")
            ref_length = feature.attr.get("ref_length")
            # TYW
            segment_id = feature.attr["segment_id"]

            # mega exon category
            if category and subcategory:
                segment_category = f"{category}\t{subcategory}"
                if trx_id not in trx_to_segment_id_category_dict:
                    trx_to_segment_id_category_dict[trx_id] = {
                        segment_id: segment_category
                    }
                else:
                    if segment_id not in trx_to_segment_id_category_dict[trx_id]:
                        trx_to_segment_id_category_dict[trx_id].update(
                            {segment_id: segment_category}
                        )

            # associated_gene
            if associated_gene:
                if trx_id not in trx_to_segment_id_associated_gene_dict:
                    trx_to_segment_id_associated_gene_dict[trx_id] = {
                        segment_id: associated_gene
                    }
                else:
                    if segment_id not in trx_to_segment_id_associated_gene_dict[trx_id]:
                        trx_to_segment_id_associated_gene_dict[trx_id].update(
                            {segment_id: associated_gene}
                        )
                # ref_length of associated transcript
                if trx_id not in trx_to_segment_id_ref_length_dict:
                    trx_to_segment_id_ref_length_dict[trx_id] = {segment_id: ref_length}
                else:
                    if segment_id not in trx_to_segment_id_ref_length_dict[trx_id]:
                        trx_to_segment_id_ref_length_dict[trx_id].update(
                            {segment_id: ref_length}
                        )
            # overlapped_gene
            # FIX(prostate): also keep empty values ("" is falsy) -> no KeyError at annotation
            if overlapped_gene is not None:
                if trx_id not in trx_to_segment_id_overlapped_gene_dict:
                    trx_to_segment_id_overlapped_gene_dict[trx_id] = {
                        segment_id: overlapped_gene
                    }
                else:
                    if segment_id not in trx_to_segment_id_overlapped_gene_dict[trx_id]:
                        trx_to_segment_id_overlapped_gene_dict[trx_id].update(
                            {segment_id: overlapped_gene}
                        )

            # region start-end, strand
            if trx_id not in trx_to_segment_id_region_dict:
                trx_to_segment_id_region_dict[trx_id] = []
                trx_to_segment_id_region_dict[trx_id].append(
                    {segment_id: Region(chrom, start, end, strand, trx_id)}
                )
            else:
                is_segment_found = False
                index_found = None
                for _index, segment in enumerate(trx_to_segment_id_region_dict[trx_id]):
                    if segment_id in segment:
                        is_segment_found = True
                        index_found = _index
                        break

                if is_segment_found:
                    if (
                        start
                        < trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].start
                    ):
                        trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].start = start

                    if (
                        end
                        > trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].end
                    ):
                        trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].end = end

                else:
                    trx_to_segment_id_region_dict[trx_id].append(
                        {segment_id: Region(chrom, start, end, strand, trx_id)}
                    )

            # segment => GTF lines (list)
            if trx_id not in trx_to_segment_id_gtf_lines_dict:
                trx_to_segment_id_gtf_lines_dict[trx_id] = {segment_id: [gff_line]}
            else:
                if segment_id in trx_to_segment_id_gtf_lines_dict[trx_id]:
                    trx_to_segment_id_gtf_lines_dict[trx_id][segment_id].append(
                        gff_line
                    )
                else:
                    trx_to_segment_id_gtf_lines_dict[trx_id].update(
                        {segment_id: [gff_line]}
                    )

            # segment => exons (list)
            if trx_id not in trx_to_segment_id_exons_dict:
                trx_to_segment_id_exons_dict[trx_id] = {segment_id: [_exon]}
            else:
                if segment_id in trx_to_segment_id_exons_dict[trx_id]:
                    trx_to_segment_id_exons_dict[trx_id][segment_id].append(_exon)
                else:
                    trx_to_segment_id_exons_dict[trx_id].update({segment_id: [_exon]})

    return (
        sr_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_overlapped_gene_dict,
        trx_to_segment_id_ref_length_dict,
    )


def real_path(output_prefix) -> str:
    """Obtain real path according to the output_prefix."""
    if output_prefix.startswith("~"):
        real_path = os.path.join(
            os.path.expanduser("~"), output_prefix.replace("~/", "")
        )
    else:
        real_path = os.path.abspath(output_prefix)
    return real_path


def anno_parser(in_str):
    # GENES=SEMA3C_intron_2_r:DPP9_exon_0_r
    locus_type = None
    if "INTERGENIC" in in_str:
        locus_type = "intergenic"
        gene_name = "NA"
    else:
        _gene, locus, _, _ = in_str.split("_")
        if _gene.startswith("LOC"):
            locus_type = "intergenic"
            gene_name = "NA"
        else:
            locus_type = locus
            gene_name = _gene
    return gene_name, locus_type


def link_type_determine(sv_type, strand1, strand2):
    """Map an SV junction type to a link type (TDUP->ICRL, INV->ICTL, TRA->ITPL/ITTL by strand)."""
    link_type = None

    if sv_type == "TDUP":
        link_type = "ICRL"
    elif sv_type == "INV":
        link_type = "ICTL"
    else:
        if strand1 == strand2:
            link_type = "ITPL"
        else:
            link_type = "ITTL"
    return link_type


def annotated_vcf_parser(
    in_vcf,
):
    """Annotate VCF as NLS and Fusion events."""
    vcf_reader = vcf.Reader(open(f"{in_vcf}", "r"))

    hop_type_dict = {}
    junction_type_dict = {}

    junction_sr_trx_dict = {}

    trx_id_to_jsr_ids_dict = {}

    trx_id_to_tsr_ids_dict = {}

    trx_id_to_gene_id_dict = {}

    for record in vcf_reader:
        chrom1 = record.CHROM
        pos1 = int(record.POS)
        sv_type = record.INFO["SVTYPE"]
        if sv_type == "IDUP":
            sv_type = "INV"

        chrom2 = record.INFO["CHR2"]
        if "END" in record.INFO:
            pos2 = int(record.INFO["END"])
        elif "SVEND" in record.INFO:
            pos2 = int(record.INFO["SVEND"])

        if "STRAND1" in record.INFO:
            strand1 = str(record.INFO["STRAND1"])
        if "STRAND2" in record.INFO:
            strand2 = str(record.INFO["STRAND2"])

        if "CANONICAL" in record.INFO:
            can_site = "Y"
        else:
            can_site = "N"
        bp1 = f"{chrom1}:{pos1}"
        bp2 = f"{chrom2}:{pos2}"

        #link_type = link_type_determine(sv_type, strand1, strand2)

        link_type = record.INFO["LINKTYPE"]

        junction_sr = int(record.INFO["SR"])
        sr_str = record.INFO["SR_ID"]
        # TYW
        segment_id1_list = record.INFO["SEGMENT1"]
        segment_id2_list = record.INFO["SEGMENT2"]

        transcript_str = record.INFO["TRANSCRIPT_ID"]
        gene_id = record.INFO["GENE_ID"]

        hop_field_list = record.INFO["HOP"]

        jsr_sr_id_set = set()
        for trx_id, segment_id1, segment_id2, sr_id, hop_field in zip(
            transcript_str, segment_id1_list, segment_id2_list, sr_str, hop_field_list
        ):
            trx_id_to_gene_id_dict[trx_id] = gene_id
            tmp_sr_id_set = set(sr_id.split("|"))

            # Treat the minimum junction SR as the transcript SR
            if trx_id not in junction_sr_trx_dict:
                junction_sr_trx_dict[trx_id] = junction_sr
                trx_id_to_tsr_ids_dict[trx_id] = tmp_sr_id_set
            else:
                if junction_sr < junction_sr_trx_dict[trx_id]:
                    junction_sr_trx_dict[trx_id] = junction_sr
                    trx_id_to_tsr_ids_dict[trx_id] = tmp_sr_id_set
                elif junction_sr == junction_sr_trx_dict[trx_id]:
                    trx_id_to_tsr_ids_dict[trx_id].update(tmp_sr_id_set)

            # if trx_id not in trx_id_to_jsr_ids_dict:
            #    trx_id_to_jsr_ids_dict[trx_id] = tmp_sr_id_set
            # else:
            #    trx_id_to_jsr_ids_dict[trx_id].update(tmp_sr_id_set)

            jsr_sr_id_set.update(tmp_sr_id_set)

            sr = sr_dict[trx_id]["SR"]

            if trx_id not in hop_type_dict:
                hop_type_dict[trx_id] = {f"{segment_id1} {segment_id2}": hop_field}
            else:
                hop_type_dict[trx_id].update(
                    {f"{segment_id1} {segment_id2}": hop_field}
                )
            if trx_id not in junction_type_dict:
                junction_type_dict[trx_id] = {f"{segment_id1} {segment_id2}": link_type}
            else:
                junction_type_dict[trx_id].update(
                    {f"{segment_id1} {segment_id2}": link_type}
                )

        for trx_id in transcript_str:
            trx_id_to_jsr_ids_dict[trx_id] = jsr_sr_id_set

    return (
        hop_type_dict,
        junction_type_dict,
        junction_sr_trx_dict,
        trx_id_to_jsr_ids_dict,
        trx_id_to_tsr_ids_dict,
        trx_id_to_gene_id_dict,
    )


def transcripts_annotation(
    trx_to_segment_id_region_dict,
    trx_to_segment_id_associated_gene_dict,
    trx_to_segment_id_overlapped_gene_dict,
    trx_to_segment_id_category_dict,
    trx_to_segment_id_ref_length_dict,
    hop_type_dict,
    junction_type_dict,
    junction_sr_trx_dict,
    sr_dict,
    transcript_length_dict,
    trx_id_to_jsr_ids_dict,
    trx_id_to_tsr_ids_dict,
    trx_id_to_gene_id_dict,
    output_file,
    sr_cutoff=3,
):
    """Annotate each transcript with its segments and link types."""
    category_group = {
        "full-splice_match": "FSM",
        "incomplete-splice_match": "ISM",
        "novel_in_catalog": "NIC",
        "novel_not_in_catalog": "NNC",
        "genic": "genic",
        "fusion": "fusion",
        "antisense": "antisense",
        "intergenic": "intergenic",
        "genic_intron": "intronic",
    }

    trancript_hop_types = defaultdict(list)
    trx_id_to_transcript_annotation = {}
    for trx_id in junction_sr_trx_dict:
        sr = junction_sr_trx_dict[trx_id]
        if sr >= sr_cutoff:
            transcript_annotation = []
            region_list = []
            bridge_list = []
            segment_id_list = []

            segment_list = trx_to_segment_id_region_dict[trx_id]

            for segment_region in segment_list:
                segment_id = next(iter(segment_region))
                region = segment_region[segment_id]

                associated_gene = trx_to_segment_id_associated_gene_dict[trx_id][
                    segment_id
                ]

                if associated_gene.startswith("novel"):
                    associated_gene = "NA"

                overlapped_gene = trx_to_segment_id_overlapped_gene_dict[trx_id][
                    segment_id
                ]

                category, subcategory = trx_to_segment_id_category_dict[trx_id][
                    segment_id
                ].split("\t")

                ref_length = trx_to_segment_id_ref_length_dict[trx_id][segment_id]
                if ref_length == "NA":
                    ref_length = 0
                segment_id_list.append(segment_id)
                region_list.append(
                    f"[{segment_id}|{str(region)}|{associated_gene}|{overlapped_gene}|{category_group[category]}@{subcategory}|{ref_length}]"
                )

            for _segment1, _segment2 in zip(segment_id_list, segment_id_list[1:]):
                hop_type = hop_type_dict[trx_id][f"{_segment1} {_segment2}"]
                junction_type = junction_type_dict[trx_id][f"{_segment1} {_segment2}"]
                trancript_hop_types[trx_id].append(hop_type)
                bridge_list.append(f"___{junction_type}|{hop_type}___")

            for i in range(max(len(bridge_list), len(region_list))):
                if i < len(region_list):
                    transcript_annotation.append(region_list[i])
                if i < len(bridge_list):
                    transcript_annotation.append(bridge_list[i])

            trx_id_to_transcript_annotation[trx_id] = transcript_annotation

    gene_fusion_transcripts = {}
    non_gene_fusion_transcripts = {}
    for trx_id in trancript_hop_types:
        if not all(i == "between_gene" for i in trancript_hop_types[trx_id]):
            non_gene_fusion_transcripts[trx_id] = True

    with open(output_file, "w") as f:
        f.write("transcript_id\tgene_id\tannotation\ttranscript_group\tinfo\n")
        for trx_id in trx_id_to_transcript_annotation:
            gene_id = trx_id_to_gene_id_dict[trx_id]
            annot = "".join(trx_id_to_transcript_annotation[trx_id])

            transcript_sr = sr_dict[trx_id]["SR"]
            junction_sr = junction_sr_trx_dict[trx_id]

            trx_length = transcript_length_dict[trx_id]
            # FIX(prostate): sorted() -> deterministic output (sets)
            junction_read_ids = ",".join(sorted(trx_id_to_jsr_ids_dict[trx_id]))
            transcript_read_ids = ",".join(sorted(trx_id_to_tsr_ids_dict[trx_id]))
            if trx_id in non_gene_fusion_transcripts:
                _group = "non_gene_fusion"
            else:
                _group = "gene_fusion"
            addition_info = f"TSR={transcript_sr};JSR={junction_sr};length={trx_length};TSR_read_ids={transcript_read_ids};JSR_read_ids={junction_read_ids}"
            f.write(f"{trx_id}\t{gene_id}\t{annot}\t{_group}\t{addition_info}\n")


def fasta_parser(in_fasta_file):
    sequences = {}
    trx_id = None

    with open(in_fasta_file, "r") as fasta_file:
        for line in fasta_file:
            line = line.strip()
            if line.startswith(">"):
                trx_id = line[1:].split()[0]
                sequences[trx_id] = ""
            else:
                sequences[trx_id] += line

    transcript_length_dict = {}
    for trx_id in sequences:
        transcript_length_dict[trx_id] = len(sequences[trx_id])
    return transcript_length_dict


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate transcript annotation file.")
    parser.add_argument(
        "--gtf",
        action="store",
        dest="gtf",
        help="Input NLS SQANTI-annotated GTF file",
        required=True,
    )
    parser.add_argument(
        "--vcf",
        action="store",
        dest="vcf",
        help="Input ScanMST annotated VCF file",
        required=True,
    )
    parser.add_argument(
        "--fasta",
        action="store",
        dest="fasta",
        help="Input ScanNCLT FASTA file",
        required=True,
    )
    parser.add_argument(
        "--sr",
        action="store",
        dest="sr_cutoff",
        type=int,
        help="SR cutoff for junction %(default)s",
        default=3,
    )

    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output transcript annotation file with SR cutoff",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_gtf = args.gtf
    in_vcf = args.vcf
    in_fasta = args.fasta
    sr_cutoff = args.sr_cutoff
    output_file = args.output

    (
        sr_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_overlapped_gene_dict,
        trx_to_segment_id_ref_length_dict,
    ) = isoseq_gtf_parser(in_gtf)

    (
        hop_type_dict,
        junction_type_dict,
        junction_sr_trx_dict,
        trx_id_to_jsr_ids_dict,
        trx_id_to_tsr_ids_dict,
        trx_id_to_gene_id_dict,
    ) = annotated_vcf_parser(in_vcf)

    transcript_length_dict = fasta_parser(in_fasta)

    transcripts_annotation(
        trx_to_segment_id_region_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_overlapped_gene_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_ref_length_dict,
        hop_type_dict,
        junction_type_dict,
        junction_sr_trx_dict,
        sr_dict,
        transcript_length_dict,
        trx_id_to_jsr_ids_dict,
        trx_id_to_tsr_ids_dict,
        trx_id_to_gene_id_dict,
        output_file,
        sr_cutoff,
    )

    # FIX(prostate): remove temporary files
    for _tmp in _TMP_FILES:
        remove(_tmp)
