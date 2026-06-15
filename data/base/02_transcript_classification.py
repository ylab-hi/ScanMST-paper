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
from collections import namedtuple
from collections import Counter
from dataclasses import dataclass
from itertools import product
from typing import Optional
from intervaltree import IntervalTree, Interval
import HTSeq
from HTSeq import GenomicInterval
import vcf
from loguru import logger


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


def is_interval_fully_contained(tree: IntervalTree, input_interval: Interval) -> bool:
    """
    Check if the input interval is fully contained within any interval in the tree.
    Args:
    tree (IntervalTree): The interval tree to search
    input_interval (tuple or Interval): The interval to check for containment
    Returns:
    list: A list of intervals that fully contain the input interval
    """
    if not isinstance(input_interval, Interval):
        print(f"{input_interval} is not an Interval object!")

    # Find all intervals that overlap with the input interval
    overlapping_intervals = tree.overlap(input_interval.begin, input_interval.end)

    # Filter for intervals that fully contain the input interval
    fully_containing_intervals = [
        interval
        for interval in overlapping_intervals
        if interval.begin <= input_interval.begin and interval.end >= input_interval.end
    ]
    return len(fully_containing_intervals) > 0


def is_interval_no_overlap(tree: IntervalTree, input_interval: Interval) -> bool:
    """
    Check if the input interval has no overlap with any intervals in the tree.

    Args:
    tree (IntervalTree): The interval tree to search
    input_interval (tuple or Interval): The interval to check for no overlap

    Returns:
    bool: True if the input interval has no overlap with any intervals in the tree, False otherwise
    """
    # Find all intervals that overlap with the input interval
    overlapping_intervals = tree.overlap(input_interval.begin, input_interval.end)

    # Return True if no overlapping intervals are found
    return len(overlapping_intervals) == 0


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


def isoseq_gtf_parser(in_gtf):
    """Read ScanNLS GTF file, obtain mega-exon regions (chrm, start, end) for NLS transcript."""
    tmp_file = tempfile.NamedTemporaryFile(delete=False)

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

            # segment category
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
            if overlapped_gene:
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
                for _index, segment_dict in enumerate(
                    trx_to_segment_id_region_dict[trx_id]
                ):
                    if segment_id in segment_dict:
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

            # segment_id => GTF lines (list)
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


def format_numbers_list(numbers):
    """
    Converts a list of numbers to a new list, formatting each number
    using f"{a:0>4}".

    Args:
      numbers: A list of numbers (integers or floats).

    Returns:
      A new list with the numbers formatted as strings.
    """
    formatted_list = []
    for a in numbers:
        formatted_list.append(f"{a:0>4}")
    return formatted_list


_Info = namedtuple(
    "Info", ["id", "num", "type", "desc", "source", "version", "type_code"]
)


def vcf_annotation(
    in_vcf,
    out_vcf,
    sr_dict,
    trx_to_segment_id_exons_dict,
    trx_to_segment_id_category_dict,
    trx_to_segment_id_associated_gene_dict,
    ref_gtf_interval_trees,
    ref_gtf_interval_trees_transcripts,
    ref_exons_interval_trees,
):
    """Annotate VCF as NLS and Fusion events."""
    counter_trx = defaultdict(int)
    vcf_reader = vcf.Reader(open(f"{in_vcf}", "r"))

    hop_type_dict = {}
    junction_type_dict = {}
    junction_sr_trx_dict = {}

    # add additional header in output VCF file
    hop_group = _Info(
        id="HOP",
        num=".",
        type="String",
        desc="co-linear exons hop type (between_gene, 5prime-neo-exon, 3prime-neo-exon, both-neo-exon, tandem-exon, dispersed-exon, exon-recombination, partial-tandem-exon, novel-exon-insertion)",
        source=None,
        version=None,
        type_code=1,
    )
    nls_group = _Info(
        id="TRANSCRIPT_TYPE",
        num=".",
        type="String",
        desc="Non-gene-fusion transcript type (5prime-neo-exon, middle-neo-exon, 3prime-neo-exon, both-neo-exon, complex-neo-exon, tandem-exon, dispersed-exon, exon-recombination, novel-exon-insertion and other)",
        source=None,
        version=None,
        type_code=1,
    )

    vcf_reader.infos.update({"HOP": hop_group, "TRANSCRIPT_TYPE": nls_group})
    vcf_writer = vcf.Writer(open(f"{out_vcf}", "w"), vcf_reader)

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

        junction_sr = int(record.INFO["SR"])

        # TYW
        # SEGMENT1, SEGMENT2
        # milestone bug, VCF segment id is not consistent with that in GTF.
        segment_id1_list = record.INFO["SEGMENT1"]
        segment_id2_list = record.INFO["SEGMENT2"]

        trancript_str = record.INFO["TRANSCRIPT_ID"]

        # gene1 = record.INFO["GENE1"]
        # gene2 = record.INFO["GENE2"]

        hop_field_list = []

        for trx_id, segment_id1, segment_id2 in zip(
            trancript_str, segment_id1_list, segment_id2_list
        ):
            # Treat the minimum junction SR as the transcript SR
            if trx_id not in junction_sr_trx_dict:
                junction_sr_trx_dict[trx_id] = junction_sr
            else:
                if junction_sr < junction_sr_trx_dict[trx_id]:
                    junction_sr_trx_dict[trx_id] = junction_sr

            # sr = sr_dict[trx_id]["SR"]

            # checking if the hop event is NLS or fusion event
            # novelGene involved
            _is_neo_exon, _neo_exon_category = is_neo_exon(
                trx_to_segment_id_category_dict,
                trx_id,
                segment_id1,
                segment_id2,
            )
            if _is_neo_exon:
                hop_field = f"{_neo_exon_category}"

            # two different genes involved
            elif is_fusion(
                trx_to_segment_id_associated_gene_dict,
                trx_to_segment_id_category_dict,
                trx_id,
                segment_id1,
                segment_id2,
            ):
                hop_field = "between_gene"

            # breakpoint-based classfications
            # same gene involved
            # No novelGene or different gene involved.
            else:
                if is_reused_exon(bp1, bp2, sv_type, ref_gtf_interval_trees):
                    _tandem_or_dispersed = is_tandem_exon_or_dispersed_exon(
                        trx_to_segment_id_exons_dict,
                        trx_id,
                        segment_id1,
                        segment_id2,
                    )
                    if _tandem_or_dispersed == 2:
                        hop_field = "tandem-exon"
                    elif _tandem_or_dispersed == 1:
                        hop_field = "dispersed-exon"
                    else:
                        hop_field = "exon-recombination"
                else:
                    # In-genic other TSVs
                    # hop_field = "other"
                    # last exon overlapping with the first exon, OR they are fully inclusive (mono-exon)
                    if is_partial_tandem_exon(
                        trx_to_segment_id_exons_dict,
                        trx_id,
                        segment_id1,
                        segment_id2,
                    ):
                        hop_field = "partial-tandem-exon"
                    # there are shared exons, all the exons are within annotated exons
                    elif is_dispersed_exon_overlapping_annotated_exons(
                        trx_to_segment_id_exons_dict,
                        trx_id,
                        segment_id1,
                        segment_id2,
                        ref_exons_interval_trees,
                    ):
                        hop_field = "dispersed-exon"
                    # some exons of the transcript segments are novel ones (intergenic, intronic, or antisense)
                    elif is_novel_exon_insertion(
                        trx_to_segment_id_exons_dict,
                        trx_id,
                        segment_id1,
                        segment_id2,
                        ref_exons_interval_trees,
                    ):
                        hop_field = "novel-exon-insertion"
                    else:
                        hop_field = "dispersed-exon"

            hop_field_list.append(hop_field)

            if trx_id not in hop_type_dict:
                hop_type_dict[trx_id] = {f"{segment_id1} {segment_id2}": hop_field}
            else:
                hop_type_dict[trx_id].update(
                    {f"{segment_id1} {segment_id2}": hop_field}
                )
            if trx_id not in junction_type_dict:
                junction_type_dict[trx_id] = {f"{segment_id1} {segment_id2}": sv_type}
            else:
                junction_type_dict[trx_id].update(
                    {f"{segment_id1} {segment_id2}": sv_type}
                )

        record.INFO["HOP"] = ",".join(hop_field_list)
        vcf_writer.write_record(record)

    return out_vcf, hop_type_dict, junction_type_dict, junction_sr_trx_dict


def is_neo_exon(trx_to_segment_id_category_dict, trx_id, segment_id1, segment_id2):
    """Check if mega exon is a neo-exon."""
    # neo-exon sqanti class
    neo_exon_category = {"intergenic", "antisense", "genic_intron"}

    try:
        _category_current, _subcategory_current = trx_to_segment_id_category_dict[
            trx_id
        ][segment_id1].split("\t")
    except KeyError:
        print(f"{trx_id=}; {segment_id1=}")
        _category_current = None

    try:
        _category_next, _subcategory_next = trx_to_segment_id_category_dict[trx_id][
            segment_id2
        ].split("\t")
    except KeyError:
        print(f"{trx_id=}; {segment_id2=}")
        _category_next = None

    if (
        _category_current in neo_exon_category
        and _category_next not in neo_exon_category
    ):
        return True, "5prime-neo-exon"
    elif (
        _category_next in neo_exon_category
        and _category_current not in neo_exon_category
    ):
        return True, "3prime-neo-exon"
    elif _category_current in neo_exon_category and _category_next in neo_exon_category:
        return True, "both-neo-exon"
    else:
        return False, ""


def is_fusion(
    trx_to_segment_id_associated_gene_dict,
    trx_to_segment_id_category_dict,
    trx_id,
    segment_id1,
    segment_id2,
):
    """Check if the hop is fusion."""

    neo_exon_category = {"intergenic", "antisense", "genic_intron"}

    try:
        gene_current = trx_to_segment_id_associated_gene_dict[trx_id][segment_id1]
    except KeyError:
        print(f"{trx_id=}; {segment_id1=}")

    try:
        gene_next = trx_to_segment_id_associated_gene_dict[trx_id][segment_id2]
    except KeyError:
        print(f"{trx_id=}; {segment_id2=}")

    try:
        _category_current, _subcategory_current = trx_to_segment_id_category_dict[trx_id][
            segment_id1
        ].split("\t")
    except KeyError:
        print(f"{trx_id=}; {segment_id1=}")

    try:
        _category_next, _subcategory_next = trx_to_segment_id_category_dict[trx_id][
            segment_id2
        ].split("\t")
    except KeyError:
        print(f"{trx_id=}; {segment_id2=}")

    return (
        gene_current != gene_next
        and _category_current not in neo_exon_category
        and _category_next not in neo_exon_category
    )


def is_reused_exon(bp1, bp2, sv_type, ref_gtf_interval_trees):
    """Check if TDUP junctions overlap with annotated exon boundary.
    [1]->[2]->[3]->[4]
              [3]->[4]->[5]->[6]
              ^      ^

    [6]<-[5]<-[4]<-[3]
              [4]<-[3]<-[2]<-[1]
              ^      ^
    """

    def reorder_bps(bp1, bp2):
        chrom1, pos1 = bp1.split(":")
        chrom2, pos2 = bp2.split(":")
        pos1 = int(pos1)
        pos2 = int(pos2)
        if pos1 < pos2:
            return chrom1, pos1, pos2
        else:
            return chrom1, pos2, pos1

    if sv_type != "TDUP":
        return False
    chrom, small_pos, big_pos = reorder_bps(bp1, bp2)
    tree = ref_gtf_interval_trees[chrom]

    overlapping_region1_ivs = tree.overlap(small_pos - 1, small_pos)
    overlapping_region2_ivs = tree.overlap(big_pos - 1, big_pos)

    overlapping_region1 = [iv.data for iv in overlapping_region1_ivs]
    overlapping_region2 = [iv.data for iv in overlapping_region2_ivs]

    junction_pairs = obtain_matched_junctions(overlapping_region1, overlapping_region2)
    if len(junction_pairs) > 0:
        return True
    else:
        return False


def is_recombinant_exon(
    trx_to_segment_id_exons_dict,
    trx_id,
    segment_id1,
    segment_id2,
    ref_gtf_interval_trees_transcripts,
):
    """Check if adjacent mega exons are recombinant exons from two different transcripts.
    transcript 1: <- [XXX]----------------------------[XXXX]---[XXXXX]
    transcript 2: <- [XXX]---------------[XXXX]
                     [ B ]---------------[  A ]
                                                      [ D  ]---[  C  ]

    transcript 1: <- [XXX]-----[XX]---[XX]---[XXXX]----------[XXXX]
    transcript 2: <-           [XX]---[XX]---[XXXX]
                                             [A]
                     [F ] ---  [E ]-- [D ]-- [ C  ]--------- [ B ]

    overlapping transcripts:  [A][B] => 2,2,1
                              [C][D] => 1,1
    """
    # list of GenomicInterval
    current_exons = trx_to_segment_id_exons_dict[trx_id][segment_id1]
    next_exons = trx_to_segment_id_exons_dict[trx_id][segment_id2]

    chrom = current_exons[0].chrom
    tree = ref_gtf_interval_trees_transcripts[chrom]

    trxs_4_current_exons = []
    trxs_4_next_exons = []

    for i in current_exons:
        # _trx_ivs is a set of Interval(100, 200, 'data')
        _trx_ivs = tree.overlap(i.start, i.end)
        if len(_trx_ivs) > 0:
            _trx = [iv.data for iv in _trx_ivs]
            trxs_4_current_exons.extend(_trx)

    for j in next_exons:
        _trx_ivs = tree.overlap(j.start, j.end)
        if len(_trx_ivs) > 0:
            _trx = [iv.data for iv in _trx_ivs]
            trxs_4_next_exons.extend(_trx)

    c_current = Counter(trxs_4_current_exons)
    c_next = Counter(trxs_4_next_exons)

    assigned_trx_current, overlapping_number_current = c_current.most_common(1)[0]
    assigned_trx_next, overlapping_number_next = c_next.most_common(1)[0]

    return bool(assigned_trx_current != assigned_trx_next)


def compare_list_of_exons(exons_1, exons_2, diff_threshold=5, boundary_threshold=50) -> bool:
    """
    Check whether two lists of exons are identical or represent the same structure.

    For multi-exon segments (same number of exons > 1):
    - All internal splice sites (introns) must be identical
    - Outer boundaries of first and last exons can differ by up to boundary_threshold bp

    Example with 4 exons each:
        exons_1: [E1]----[E2]----[E3]----[E4]
        exons_2: [E1']---[E2]----[E3]----[E4']
                  ^                        ^
        outer boundary (≤50bp diff)   outer boundary (≤50bp diff)

    Requirements for multi-exon match:
        - E1.end == E1'.end (internal splice site must match)
        - E2, E3 must be identical (middle exons match exactly)
        - E4.start == E4'.start (internal splice site must match)
        - |E1.start - E1'.start| <= boundary_threshold
        - |E4.end - E4'.end| <= boundary_threshold

    Args:
        exons_1: The first list of GenomicIntervals.
        exons_2: The second list of GenomicIntervals.
        diff_threshold: Maximum allowed difference for single-exon boundaries (default: 5bp).
        boundary_threshold: Maximum allowed difference for outer boundaries in
            multi-exon matching (default: 50bp).

    Returns:
        True if exon lists are identical or structurally equivalent, False otherwise.
    """
    if exons_1 == exons_2:
        return True
    elif exons_1[0].strand != exons_2[0].strand or exons_1[0].chrom != exons_2[0].chrom:
        return False
    else:
        # Single exon case
        # [xxxx]->         <-[xxxx]
        #  [xxx]->         <-[xxx]
        if len(exons_1) == len(exons_2) == 1:
            if exons_1[0].strand == exons_2[0].strand == "+":
                return (
                    abs(exons_1[0].end - exons_2[0].end) <= diff_threshold
                    and abs(exons_1[0].start - exons_2[0].start) <= diff_threshold
                )
            elif exons_1[0].strand == exons_2[0].strand == "-":
                return (
                    abs(exons_1[0].start - exons_2[0].start) <= diff_threshold
                    and abs(exons_1[0].end - exons_2[0].end) <= diff_threshold
                )
        # Multi-exon case
        # Introns must be identical; outer boundaries can differ by boundary_threshold
        # [xxxx] [xxxx]->         <-[xxxx] [xxx]
        #  [xxx] [xxxx]->         <-[xxxx] [xxxx]
        else:
            return (
                exons_1[1:-1] == exons_2[1:-1]
                and exons_1[0].end == exons_2[0].end
                and exons_1[-1].start == exons_2[-1].start
                and abs(exons_1[0].start - exons_2[0].start) <= boundary_threshold
                and abs(exons_1[-1].end - exons_2[-1].end) <= boundary_threshold
            )


def has_shared_exons_list_of_exons(
    exons_1: list[GenomicInterval],
    exons_2: list[GenomicInterval],
    diff_threshold: int = 10,
) -> bool:
    """
    Check whether two lists of exons have shared exons based on proximity and strand.

    Args:
        exons_1: The first list of GenomicIntervals.
        exons_2: The second list of GenomicIntervals.
        diff_threshold: The maximum allowed difference between start and end positions.

    Returns:
        True if shared exons are found, False otherwise.
    """

    if not exons_1 or not exons_2:
        return False  # Handle empty lists

    if exons_1[0].strand != exons_2[0].strand or exons_1[0].chrom != exons_2[0].chrom:
        return False  # Quick check for strand and chromosome mismatch

    for exon_1 in exons_1:
        for exon_2 in exons_2:
            if (
                exon_1.strand == exon_2.strand
                and exon_1.chrom == exon_2.chrom
                and (
                    (
                        abs(exon_1.start - exon_2.start) <= diff_threshold
                        and abs(exon_1.end - exon_2.end) <= diff_threshold
                    )
                    or (exon_1.start == exon_2.start and exon_1.end != exon_2.end)
                    or (exon_1.start != exon_2.start and exon_1.end == exon_2.end)
                )
            ):
                return True  # Shared exon found

    return False  # No shared exons found


def is_tandem_exon_or_dispersed_exon(
    trx_to_segment_id_exons_dict, trx_id, segment_id1, segment_id2
):
    """
    Check if adjacent mega exons have tandem or dispersed exons.

    Returns:
        2: If tandem exons are found.
        1: If dispersed exons are found.
        0: If recombinant exons are found.
    """

    current_exons = trx_to_segment_id_exons_dict[trx_id][segment_id1]
    next_exons = trx_to_segment_id_exons_dict[trx_id][segment_id2]

    min_exon_number = min(len(current_exons), len(next_exons))
    # last N exons in current_exons VS first N exons in next_exons
    is_tandem_exon = False
    for i in range(min_exon_number):
        if compare_list_of_exons(current_exons[-(i + 1) :], next_exons[: (i + 1)]):
            # is_tandem_exon = True
            # break
            return 2  # Tandem exons found

    if has_shared_exons_list_of_exons(current_exons, next_exons):
        return 1  # dispersed exon

    return 0  # recominant exon


def is_dispersed_exon_overlapping_annotated_exons(
    trx_to_segment_id_exons_dict,
    trx_id,
    segment_id1,
    segment_id2,
    ref_exons_interval_trees,
    majority_cutoff=0.6,
):
    """
    Check if adjacent mega exons have dispersed exons.

    Returns:
    """

    current_exons = trx_to_segment_id_exons_dict[trx_id][segment_id1]
    next_exons = trx_to_segment_id_exons_dict[trx_id][segment_id2]

    current_strand = current_exons[0].strand
    current_chrom = current_exons[0].chrom

    next_strand = next_exons[0].strand
    next_chrom = next_exons[0].chrom

    num_current_exons = sum(
        1
        for _exon in current_exons
        if is_interval_fully_contained(
            ref_exons_interval_trees[current_strand][current_chrom],
            Interval(_exon.start, _exon.end),
        )
    )

    num_next_exons = sum(
        1
        for _exon in next_exons
        if is_interval_fully_contained(
            ref_exons_interval_trees[next_strand][next_chrom],
            Interval(_exon.start, _exon.end),
        )
    )

    condition_on_current_exons = (
        num_current_exons / len(current_exons) >= majority_cutoff
    )
    condition_on_next_exons = num_next_exons / len(next_exons) >= majority_cutoff

    return (
        condition_on_current_exons
        and condition_on_next_exons
        and has_shared_exons_list_of_exons(current_exons, next_exons)
    )


def is_novel_exon_insertion(
    trx_to_segment_id_exons_dict,
    trx_id,
    segment_id1,
    segment_id2,
    ref_exons_interval_trees,
):
    """
    Check if adjacent mega exons have novel exon insertion.

    Returns:
    """

    current_exons = trx_to_segment_id_exons_dict[trx_id][segment_id1]
    next_exons = trx_to_segment_id_exons_dict[trx_id][segment_id2]

    current_strand = current_exons[0].strand
    current_chrom = current_exons[0].chrom

    next_strand = current_exons[0].strand
    next_chrom = current_exons[0].chrom

    condition_on_current_exons = any(
        is_interval_no_overlap(
            ref_exons_interval_trees[current_strand][current_chrom],
            Interval(_exon.start, _exon.end),
        )
        for _exon in current_exons
    )

    condition_on_next_exons = any(
        is_interval_no_overlap(
            ref_exons_interval_trees[next_strand][next_chrom],
            Interval(_exon.start, _exon.end),
        )
        for _exon in next_exons
    )

    return condition_on_current_exons or condition_on_next_exons


def is_partial_tandem_exon(
    trx_to_segment_id_exons_dict, trx_id, segment_id1, segment_id2
):
    """Check if adjacent segments have partial exon duplication."""

    current_exons = trx_to_segment_id_exons_dict[trx_id][segment_id1]
    next_exons = trx_to_segment_id_exons_dict[trx_id][segment_id2]

    last_exon_of_current_segment = current_exons[-1]
    first_exon_of_next_segment = next_exons[0]
    strand = last_exon_of_current_segment.strand

    if strand == "+":
        return (
            last_exon_of_current_segment.start
            <= first_exon_of_next_segment.start
            < last_exon_of_current_segment.end
            <= first_exon_of_next_segment.end
        ) or fully_inclusive_relationship(
            last_exon_of_current_segment, first_exon_of_next_segment
        )
    elif strand == "-":
        return (
            first_exon_of_next_segment.start
            <= last_exon_of_current_segment.start
            < first_exon_of_next_segment.end
            <= last_exon_of_current_segment.end
        ) or fully_inclusive_relationship(
            last_exon_of_current_segment, first_exon_of_next_segment
        )
    else:
        return False


def fully_inclusive_relationship(exon1, exon2):
    """exon1 and exon2 have fully inclusive relationship."""
    return (exon1.start < exon2.start and exon2.end < exon1.end) or (
        exon2.start < exon1.start and exon1.end < exon2.end
    )


def obtain_matched_junctions(bp1, bp2):
    """Obtain matched breakpoint pair.
    Matched breakpoint should have the same 'trx_id' and sum('prime') == 8.
    """
    tmp_list = [bp1, bp2]
    out_set = set()
    for a, b in product(*tmp_list):
        if a == b:
            out_set.add(a)
    return out_set


def non_gene_fusion_type_compression(hop_type_list):
    if len(hop_type_list) == 1:
        non_gene_fusion_type = hop_type_list[0]
    elif len(hop_type_list) == 2:
        first_hop, second_hop = hop_type_list
        # 5 + 3 WARN not found in real data!
        if first_hop == "5prime-neo-exon" and second_hop == "3prime-neo-exon":
            non_gene_fusion_type = "both-neo-exon"
        # 3 + 5
        elif first_hop == "3prime-neo-exon" and second_hop == "5prime-neo-exon":
            non_gene_fusion_type = "middle-neo-exon"
        # 3 + 53
        elif first_hop == "3prime-neo-exon" and second_hop == "both-neo-exon":
            non_gene_fusion_type = "3prime-neo-exon"
        # 5 + b
        elif first_hop == "5prime-neo-exon" and second_hop == "between_gene":
            non_gene_fusion_type = "5prime-neo-exon"
        # b + 3
        elif first_hop == "between_gene" and second_hop == "3prime-neo-exon":
            non_gene_fusion_type = "3prime-neo-exon"
        else:
            non_gene_fusion_type = f"{first_hop}|{second_hop}"
    elif len(hop_type_list) >= 3:
        # b + b + 3
        if hop_type_list == ["between_gene", "between_gene", "3prime-neo-exon"]:
            non_gene_fusion_type = "3prime-neo-exon"
        # b + 3 + 5
        elif hop_type_list == ["between_gene", "3prime-neo-exon", "5prime-neo-exon"]:
            non_gene_fusion_type = "middle-neo-exon"
        # b + 3 + 53
        elif hop_type_list == ["between_gene", "3prime-neo-exon", "both-neo-exon"]:
            non_gene_fusion_type = "3prime-neo-exon"
        # 3 + 5 + 3
        elif hop_type_list == ["3prime-neo-exon", "5prime-neo-exon", "3prime-neo-exon"]:
            # non_gene_fusion_type = "middle-neo-exon+3prime-neo-exon"
            non_gene_fusion_type = "complex-neo-exon"
        # 5 + 3 + 5 + 3
        elif hop_type_list == [
            "5prime-neo-exon",
            "3prime-neo-exon",
            "5prime-neo-exon",
            "3prime-neo-exon",
        ]:
            # non_gene_fusion_type = "both-end-neo-exon+middle-neo-exon"
            non_gene_fusion_type = "complex-neo-exon"
        else:
            non_gene_fusion_type = "|".join(hop_type_list)
    return non_gene_fusion_type


def transcripts_classification(
    trx_to_segment_id_region_dict,
    hop_type_dict,
    junction_type_dict,
    junction_sr_trx_dict,
    sr_cutoff=3,
):
    """
    trx_to_segment_id_region_dict[trx_id] = [{segment_id: Region(chrom, start, end, strand, trx_id)}]
    """
    trancript_hop_types = defaultdict(list)
    for trx_id in junction_sr_trx_dict:
        sr = junction_sr_trx_dict[trx_id]
        if sr >= sr_cutoff:
            segment_id_list = []
            for _idx, tmp_segment_id in enumerate(
                trx_to_segment_id_region_dict[trx_id]
            ):
                segment_id = list(tmp_segment_id.keys())[0]
                segment_id_list.append(segment_id)

            for _segment1, _segment2 in zip(segment_id_list, segment_id_list[1:]):
                hop_type = hop_type_dict[trx_id][f"{_segment1} {_segment2}"]
                junction_type = junction_type_dict[trx_id][f"{_segment1} {_segment2}"]
                trancript_hop_types[trx_id].append(hop_type)

    gene_fusion_transcripts = {}
    non_gene_fusion_transcripts = {}
    for trx_id in trancript_hop_types:
        if not all(i == "between_gene" for i in trancript_hop_types[trx_id]):
            non_gene_fusion_type = non_gene_fusion_type_compression(
                trancript_hop_types[trx_id]
            )
            non_gene_fusion_transcripts[trx_id] = non_gene_fusion_type
        else:
            gene_fusion_transcripts[trx_id] = None
    return gene_fusion_transcripts, non_gene_fusion_transcripts


def vcf_selection(in_vcf, out_vcf, selected_transcripts: dict):
    """Select transcripts according to 'selected_trx_ids'."""

    vcf_reader = vcf.Reader(open(f"{in_vcf}", "r"))
    vcf_writer = vcf.Writer(open(f"{out_vcf}", "w"), vcf_reader)
    for record in vcf_reader:
        trancript_str = record.INFO["TRANSCRIPT_ID"]
        sr_str = record.INFO["SR_ID"]
        # TYW
        segment_id1_list = record.INFO["SEGMENT1"]
        segment_id2_list = record.INFO["SEGMENT2"]
        hop_fields = record.INFO["HOP"]

        __trx_id_list = []
        __sr_id_list = []
        __segment_id1 = []
        __segment_id2 = []
        __hop_field_list = []
        __non_gene_fusion_type_list = []
        for trx_id, segment_id1, segment_id2, hop_field, sr_id in zip(
            trancript_str, segment_id1_list, segment_id2_list, hop_fields, sr_str
        ):
            if trx_id in selected_transcripts:
                __trx_id_list.append(trx_id)
                __sr_id_list.append(sr_id)
                __segment_id1.append(segment_id1)
                __segment_id2.append(segment_id2)
                __hop_field_list.append(hop_field)

                non_gene_fusion_type = selected_transcripts[trx_id]
                if non_gene_fusion_type:
                    __non_gene_fusion_type_list.append(non_gene_fusion_type)

        if len(__trx_id_list) > 0:
            record.INFO["TRANSCRIPT_ID"] = __trx_id_list
            record.INFO["SR_ID"] = __sr_id_list
            record.INFO["SEGMENT1"] = __segment_id1
            record.INFO["SEGMENT2"] = __segment_id2
            record.INFO["HOP"] = __hop_field_list
            if len(__non_gene_fusion_type_list) > 0:
                record.INFO["TRANSCRIPT_TYPE"] = __non_gene_fusion_type_list
            vcf_writer.write_record(record)

    vcf_writer.close()
    return out_vcf


def parse_to_dict_regex(s):
    pattern = r'(\w+)\s+"([^"]+)"'
    matches = re.findall(pattern, s)
    return dict(matches)


def gtf_selection(in_gtf, out_gtf, selected_transcripts: dict):
    """Only output selected transcripts."""
    with open(in_gtf, "r") as in_f, open(out_gtf, "w") as out_f:
        for line in in_f:
            attr_str = line.rstrip().split("\t")[-1]
            attr_dict = parse_to_dict_regex(attr_str)
            trx_id = attr_dict["transcript_id"]
            if trx_id in selected_transcripts:
                out_f.write(line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Hop and transcript with SR junction (JSR) cutoff"
    )
    parser.add_argument(
        "--gtf",
        action="store",
        dest="gtf",
        help="Input ScanNLS SQANTI-annotated GTF file",
        required=True,
    )
    parser.add_argument(
        "--vcf",
        action="store",
        dest="vcf",
        help="Input ScanNLS VCF file",
        required=True,
    )
    parser.add_argument(
        "--sr",
        action="store",
        dest="sr_cutoff",
        type=int,
        help="SR cutoff for junction (JSR) %(default)s",
        default=3,
    )
    parser.add_argument(
        "--ref-gtf",
        action="store",
        dest="ref_gtf",
        help="reference annotation GTF file",
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output prefix ScanNLS annotated VCF and GTF file with JSR cutoff",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_gtf = args.gtf
    in_vcf = args.vcf
    ref_annotation_gtf = args.ref_gtf
    sr_cutoff = args.sr_cutoff
    output_prefix = args.output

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
        ref_gtf_interval_trees,
        ref_gtf_interval_trees_transcripts,
        ref_exons_interval_trees,
    ) = parse_reference_gtf(ref_annotation_gtf)

    temp_file = tempfile.NamedTemporaryFile(delete=False)
    annotated_vcf = temp_file.name

    annotated_vcf, hop_type_dict, junction_type_dict, junction_sr_trx_dict = (
        vcf_annotation(
            in_vcf,
            annotated_vcf,
            sr_dict,
            trx_to_segment_id_exons_dict,
            trx_to_segment_id_category_dict,
            trx_to_segment_id_associated_gene_dict,
            ref_gtf_interval_trees,
            ref_gtf_interval_trees_transcripts,
            ref_exons_interval_trees,
        )
    )

    gene_fusion_transcripts, non_gene_fusion_transcripts = transcripts_classification(
        trx_to_segment_id_region_dict,
        hop_type_dict,
        junction_type_dict,
        junction_sr_trx_dict,
        sr_cutoff,
    )

    # Get the directory and base name
    output_dir = os.path.dirname(output_prefix)
    base_name = os.path.basename(output_prefix)

    # If no directory specified, use current directory
    if not output_dir:
        output_dir = "."

    # Create directory if it doesn't exist (for absolute paths)
    if output_dir and output_dir != ".":
        os.makedirs(output_dir, exist_ok=True)

    # Create full output path
    full_output_path = os.path.join(output_dir, base_name)

    out_vcf = f"{full_output_path}.vcf"
    out_gtf = f"{full_output_path}.gtf"

    # output all the transcripts with JSR >= 3
    gene_fusion_transcripts.update(non_gene_fusion_transcripts)
    vcf_selection(annotated_vcf, out_vcf, gene_fusion_transcripts)

    # output all the transcripts with JSR >=3
    gtf_selection(in_gtf, out_gtf, gene_fusion_transcripts)
