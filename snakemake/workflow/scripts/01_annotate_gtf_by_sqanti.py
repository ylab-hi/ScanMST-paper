#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import re
import os
import sys
import shutil
import argparse
import tempfile
import subprocess
from dataclasses import dataclass
from intervaltree import IntervalTree
import HTSeq
import csv
from loguru import logger


def status_message(msg):
    print(msg)
    sys.stdout.flush()


def remove(infile):
    if os.path.isfile(infile):
        os.remove(infile)
    elif os.path.isdir(infile):
        shutil.rmtree(infile)
    else:
        pass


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
        # FIX(prostate): fail loudly instead of returning False (return value was ignored)
        raise RuntimeError(error_msg)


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


def isoseq_gtf_parser(in_gtf, work_dir=None):
    """Read ScanNLS GTF file, obtain mega-exon regions (chrm, start, end) for NLS transcript."""
    # FIX(prostate): temp file inside the private per-run work dir (removed at exit)
    tmp_file = tempfile.NamedTemporaryFile(delete=False, dir=work_dir)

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
    # transcript id => TSS
    trx_to_tss_dict = {}
    # transcript id => TES
    trx_to_tes_dict = {}

    gtf_file = HTSeq.GFF_Reader(tmp_file)
    for feature in gtf_file:
        strand = feature.iv.strand
        chrom = feature.iv.chrom
        start = feature.iv.start
        end = feature.iv.end
        if feature.type == "exon":
            gff_line = feature.get_gff_line()
            trx_id = str(feature.attr["transcript_id"])
            gene_id = str(feature.attr["gene_id"])

            # segment_id is a barcode # TYW
            segment_id = feature.attr["segment_id"]

            # if mega_exon_id > maximum_mega_exon_id:
            #    maximum_mega_exon_id = mega_exon_id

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

            # obtain TSS via the first exon of the transcript
            if trx_id not in trx_to_tss_dict:
                if strand == "+":
                    trx_to_tss_dict[trx_id] = Region(
                        chrom, start - 1, start, strand, trx_id
                    )
                elif strand == "-":
                    trx_to_tss_dict[trx_id] = Region(
                        chrom, end - 1, end, strand, trx_id
                    )

    # obtain TES positions for transcript
    # transcript id => TES
    trx_to_tes_dict = {}
    for trx_id in trx_to_segment_id_region_dict:
        segment_num = len(trx_to_segment_id_region_dict[trx_id])
        # last_segment is a dict of one element
        last_segment = trx_to_segment_id_region_dict[trx_id][segment_num - 1]
        # Region object
        _region = list(last_segment.values())[0]
        # FIX(prostate): use the region's own strand, not the leftover loop variable
        if _region.strand == "+":
            trx_to_tes_dict[trx_id] = Region(
                _region.chrom,
                _region.end - 1,
                _region.end,
                _region.strand,
                trx_id,
            )
        elif _region.strand == "-":
            trx_to_tes_dict[trx_id] = Region(
                _region.chrom,
                _region.start - 1,
                _region.start,
                _region.strand,
                trx_id,
            )

    return (
        sr_dict,
        trx_to_tss_dict,
        trx_to_tes_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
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


def sqanti3_qc_wrapper(
    in_gtf, ref_annotation_gtf, ref_fa, work_dir, sqanti_bin, polya_motif
):
    # FIX(prostate): SQANTI3 used `-d /tmp/` while results were read from
    # $TMPDIR (tempfile default) -> FileNotFoundError when TMPDIR != /tmp, and
    # parallel jobs raced on fixed-name files (unknown_strand.gtf, GMST/).
    # Each batch now gets its own directory inside the private per-run work dir.
    out_dir = tempfile.mkdtemp(prefix="sqanti_", dir=work_dir)
    prefix = "batch"

    # cmd = f"sqanti3_qc.py {in_gtf} {ref_annotation_gtf} {ref_fa} -d /tmp/ --report skip --skipORF -o {prefix}"
    # cmd = f"sqanti3_qc.py {in_gtf} {ref_annotation_gtf} {ref_fa} -d /tmp/ --report skip --skipORF -o {prefix}"

    # polyA_motif: TRUE or FALSE

    # FIX(prostate): sqanti3_qc.py path and polyA motif list are CLI arguments
    cmd = f"{sqanti_bin} {in_gtf} {ref_annotation_gtf} {ref_fa} -d {out_dir} --report skip --min_ref_len 0 --skipORF --polyA_motif_list {polya_motif} -o {prefix}"

    run_cmd(cmd, f"sqanti3 classfication for {in_gtf}")

    sqanti_dict = {}
    with open(os.path.join(out_dir, f"{prefix}_classification.txt")) as f:
        f.readline()
        for line in f:
            tmp = line.rstrip().split("\t")
            trx_id = str(tmp[0])
            category = tmp[5]
            associated_gene = tmp[6]
            associated_transcript = tmp[7]
            ref_length = tmp[8]
            subcategory = tmp[14]

            _polya_motif_found_or_not = tmp[-3]
            if _polya_motif_found_or_not == "TRUE":
                polya_motif_found_or_not = True
            # FALSE
            else:
                polya_motif_found_or_not = False

            sqanti_dict[trx_id] = {
                "category": category,
                "subcategory": subcategory,
                "associated_gene": associated_gene,
                "associated_transcript": associated_transcript,
                "ref_length": ref_length,
                "polya_motif": polya_motif_found_or_not,
            }

    remove(in_gtf)
    # FIX(prostate): remove the whole batch dir (old code missed refAnnotation_*.genePred,
    # params.txt, unknown_strand.gtf, GMST/ ... and looked in the wrong directory)
    remove(out_dir)
    return sqanti_dict


def obtain_classification_of_segment(
    trx_to_segment_id_region_dict,
    trx_to_segment_id_gtf_lines_dict,
    ref_annotation_gtf,
    ref_fa,
    work_dir,
    sqanti_bin,
    polya_motif,
):
    """Obtain classification information for transcript segment of transcripts."""
    classification_dict = {}

    # Obtain the maximum transcript segment number
    maximum_tg_num = 0
    for trx_id in trx_to_segment_id_region_dict:
        segment_list = trx_to_segment_id_region_dict[trx_id]
        tg_number = len(segment_list)
        if tg_number > maximum_tg_num:
            maximum_tg_num = tg_number

    for tg_index in range(maximum_tg_num):
        # FIX(prostate): temp stub inside the work dir; the empty stub is removed below
        tmp_file = tempfile.NamedTemporaryFile(delete=False, dir=work_dir)
        tmp_gtf = tmp_file.name
        tmp_file.close()

        # SQANTI3 using suffix to determin file type.
        new_gtf_path = tmp_gtf + ".gtf"

        # store the segment_id in this batch,
        # the segment in the batch has one corresponding trx_id
        trx_id_to_segment_id = {}
        with open(new_gtf_path, "w") as out_file:
            for trx_id in trx_to_segment_id_gtf_lines_dict:
                segment_list = trx_to_segment_id_region_dict[trx_id]
                if tg_index < len(segment_list):
                    segment_id = next(iter(segment_list[tg_index]))
                    trx_id_to_segment_id[trx_id] = segment_id
                    gff_line_list = trx_to_segment_id_gtf_lines_dict[trx_id][segment_id]
                    for line in gff_line_list:
                        out_file.write(f"{line}")

        remove(tmp_gtf)
        if os.path.isfile(new_gtf_path) and os.path.getsize(new_gtf_path) > 0:
            sqanti_dict = sqanti3_qc_wrapper(
                new_gtf_path,
                ref_annotation_gtf,
                ref_fa,
                work_dir,
                sqanti_bin,
                polya_motif,
            )
            for _trx_id in sqanti_dict:
                segment_id = trx_id_to_segment_id[_trx_id]
                classification_dict[f"{_trx_id}\t{segment_id}"] = sqanti_dict[_trx_id]
            del sqanti_dict

    return classification_dict


def update_gtf_with_classifiaction_info(
    in_gtf,
    out_gtf,
    classification_dict,
    trx_to_segment_id_region_dict,
    ref_gtf_gene_trees,
):
    """Update ScanNLS GTF with classfication annotation for the mega-exons."""

    pat = re.compile(r'(\S+)\s"(\S+)"')
    out = open(out_gtf, "w")
    with open(in_gtf) as f:
        for line in f:
            # .	scannls	transcript	.	.	.	.	.	sr "1"; osr "1"; transcript_id "007589"; gene_id "4";
            # chr1  scannls exon  853528 854093 . + . transcript_id "000001"; mega_exon_id "002"; exon_id "008"; gene_id "1";
            (
                chrom,
                source,
                feature,
                start,
                end,
                score,
                strand,
                frame,
                attribute,
            ) = line.rstrip("\n").split("\t")
            old_line = line.rstrip("\n")
            if feature == "transcript":
                out.write(f"{old_line}\n")
            elif feature == "insertion":
                out.write(f"{old_line}\n")
            else:
                attr = dict(pat.findall(attribute))
                trx_id = str(attr["transcript_id"])
                # TYW
                segment_id = attr["segment_id"]
                #logger.info(f"{attr=}, {segment_id=}, {trx_id=}")
                gene_id = attr["gene_id"]

                key = f"{trx_id}\t{segment_id}"
                old_line = line.rstrip("\n")
                if key in classification_dict:
                    category = classification_dict[key]["category"]
                    subcategory = classification_dict[key]["subcategory"]
                    associated_gene = classification_dict[key]["associated_gene"]
                    associated_transcript = classification_dict[key][
                        "associated_transcript"
                    ]
                    ref_length = classification_dict[key]["ref_length"]
                    __polya_motif = classification_dict[key]["polya_motif"]
                    if __polya_motif:
                        polya_motif_found_or_not = "True"
                    else:
                        polya_motif_found_or_not = "False"

                    region = obatin_segment_id_region(
                        trx_to_segment_id_region_dict, trx_id, segment_id
                    )
                    overlapped_gene = obtain_overlaped_gene(
                        associated_gene, category, region, ref_gtf_gene_trees
                    )

                    updated_line = f'{old_line} category "{category}"; subcategory "{subcategory}"; associated_gene "{associated_gene}"; overlapped_gene "{overlapped_gene}"; polyA_motif "{polya_motif_found_or_not}"; associated_transcript "{associated_transcript}"; ref_length "{ref_length}";'
                    out.write(f"{updated_line}\n")
                else:
                    logger.warning(f"{trx_id=}, {segment_id=} not found in classification_dict!")
                    out.write(f"{old_line}\n")
    out.close()


def obatin_segment_id_region(trx_to_segment_id_region_dict, trx_id, target_segment_id):
    for segment in trx_to_segment_id_region_dict[trx_id]:
        if target_segment_id in segment:
            region = segment[target_segment_id]
            return region
    return None


def parse_reference_gtf_for_gene(in_file):
    gtf_file = HTSeq.GFF_Reader(in_file)
    forest_genes = {}

    for feature in gtf_file:
        gene_name = feature.attr.get("gene_name") or feature.attr.get("gene")

        if feature.type == "gene":
            genomic_interval = feature.iv
            start = genomic_interval.start
            end = genomic_interval.end
            chrom = genomic_interval.chrom
            # strand = genomic_interval.strand

            if chrom in forest_genes:
                tree_genes = forest_genes[chrom]
            else:
                tree_genes = IntervalTree()
                forest_genes[chrom] = tree_genes
            tree_genes.addi(start, end, gene_name)

    return forest_genes


def obtain_overlapping_gene_using_region(
    query_chrom, query_start, query_end, ref_gtf_gene_trees
):
    """Obtain overlapped gene according to the region. mainly for genic_intron."""
    tree = ref_gtf_gene_trees[query_chrom]

    gene_set = set()

    interval_set = tree.overlap(query_start, query_end)
    for iv in interval_set:
        if iv.begin <= query_start and query_end <= iv.end:
            gene_set.add(iv.data)

    if len(gene_set) == 0:
        return "NA"
    else:
        # FIX(prostate): sorted() -> deterministic output
        return ",".join(sorted(gene_set))


def obtain_overlaped_gene(associated_gene, category, region, ref_gtf_gene_trees):
    if not associated_gene.startswith("novel"):
        overlapping_gene = associated_gene
    else:
        if category == "antisense":
            # FIX(prostate): old pattern [-a-zA-Z0-9]+ missed symbols such as
            # CAND1.11 / CD99_1 and produced an empty overlapped_gene
            pat = re.compile(r"novelGene_(.+?)_AS(?:_|$)")
            overlapping_gene = ",".join(pat.findall(associated_gene)) or "NA"

        elif category == "genic_intron":
            query_chrom = region.chrom
            # query_strand = region.strand
            query_start = region.start
            query_end = region.end
            overlapping_gene = obtain_overlapping_gene_using_region(
                query_chrom, query_start, query_end, ref_gtf_gene_trees
            )

        elif category == "intergenic":
            overlapping_gene = "NA"

        else:
            # FIX(prostate): avoid UnboundLocalError for an unexpected novel* category
            logger.warning(f"unexpected novel gene {associated_gene=} with {category=}")
            overlapping_gene = "NA"

    return overlapping_gene


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Update GTF annotation with SQANTI3")
    parser.add_argument(
        "-i",
        "--in-gtf",
        action="store",
        dest="gtf",
        help="Input ScanNLS GTF file",
        required=True,
    )
    parser.add_argument(
        "--ref-gtf",
        action="store",
        dest="ref_gtf",
        help="reference annotation GTF file",
    )
    parser.add_argument(
        "--ref-fa",
        action="store",
        dest="ref_fa",
        help="reference genome FASTA file",
    )
    parser.add_argument(
        "-o",
        "--out-gtf",
        action="store",
        dest="out_gtf",
        help="output updated GTF file with SQANTI3",
    )
    '''
    parser.add_argument(
        "-t",
        "--threads",
        action="store",
        dest="threads",
        type=int,
        help="threads default: %(default)s",
        default=8,
    )
    '''

    # FIX(prostate): SQANTI3 executable, polyA motif list and temp root are arguments
    parser.add_argument(
        "--sqanti",
        dest="sqanti",
        default="sqanti3_qc.py",
        help="sqanti3_qc.py executable (default: %(default)s)",
    )
    parser.add_argument(
        "--polya-motif",
        dest="polya_motif",
        default=None,
        help="polyA motif list for SQANTI3 (required)",
    )
    parser.add_argument(
        "--tmpdir",
        dest="tmpdir",
        default=None,
        help="root for the private per-run temp dir (default: $TMPDIR)",
    )
    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_gtf = args.gtf
    ref_fa = args.ref_fa
    ref_annotation_gtf = args.ref_gtf
    out_gtf = args.out_gtf

    if not (ref_fa and ref_annotation_gtf and out_gtf):
        parser.error("--ref-gtf, --ref-fa and --out-gtf are required")

    # FIX(prostate): one private work dir per run, always removed
    if args.tmpdir:
        os.makedirs(args.tmpdir, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix="annotate_gtf_", dir=args.tmpdir)
    try:
        (
            sr_dict,
            trx_to_tss_dict,
            trx_to_tes_dict,
            trx_to_segment_id_region_dict,
            trx_to_segment_id_gtf_lines_dict,
        ) = isoseq_gtf_parser(in_gtf, work_dir)

        classification_dict = obtain_classification_of_segment(
            trx_to_segment_id_region_dict,
            trx_to_segment_id_gtf_lines_dict,
            ref_annotation_gtf,
            ref_fa,
            work_dir,
            args.sqanti,
            args.polya_motif,
        )

        ref_gtf_gene_trees = parse_reference_gtf_for_gene(ref_annotation_gtf)

        update_gtf_with_classifiaction_info(
            in_gtf,
            out_gtf,
            classification_dict,
            trx_to_segment_id_region_dict,
            ref_gtf_gene_trees,
        )
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
