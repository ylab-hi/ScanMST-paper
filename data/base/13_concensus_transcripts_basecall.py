#!/projects/b1171/twp7981/bin/mambaforge/envs/bio/bin/python
# -*- coding: utf-8 -*-
import pysam
import argparse
from alignparse import cs_tag
from pyfaidx import Fasta
import os
import subprocess
from io import BytesIO
import pandas as pd
import sys
import re
import csv


def remove(infile):
    if os.path.isfile(infile):
        os.remove(infile)


def status_message(msg):
    print(msg)
    sys.stdout.flush()


def run_cmd(cmd, msg=None):
    # status_message(cmd)
    if "," in msg:
        begin, finish = msg.split(",")
        status_message(begin)
    else:
        finish = msg
    try:
        result = subprocess.check_output(
            cmd, shell=True, stderr=subprocess.STDOUT, stdin=subprocess.PIPE
        )
    except subprocess.CalledProcessError as err:
        error_msg = "Error happend!: {}\n{}".format(err, err.output)
    else:
        error_msg = ""
    if not error_msg:
        status_message(finish)
        return True, result
    else:
        status_message(error_msg)
        return False, None


def parse_cs_tag(cs_string: str, chrom: str, ref_start: int, genome_fasta: Fasta):
    """Parse the CS tag and return a list of operations"""
    cs_tuples = cs_tag.split_cs(cs_string, allow_intron=True)
    variants_dict = {}

    pos = ref_start
    for cs in cs_tuples:
        # perfect match
        if cs.startswith(":"):
            op_len = int(cs[1:])
            pos += op_len
        # 1 mismatch
        elif cs.startswith("*"):
            op_len = 1
            ref = cs[1].upper()
            alt = cs[2].upper()
            variants_dict[pos] = ("SNV", ref, alt)
            pos += op_len
        # insertion
        elif cs.startswith("+"):
            pos_base = genome_fasta[chrom][pos - 1 : pos].seq
            ref = pos_base
            alt = pos_base + cs[1:].upper()
            variants_dict[pos - 1] = ("INS", ref, alt)
        # deletion
        elif cs.startswith("-"):
            op_len = len(cs[1:])
            pos_base = genome_fasta[chrom][pos - 1 : pos].seq
            ref = pos_base + cs[1:].upper()
            alt = pos_base
            variants_dict[pos - 1] = ("DEL", ref, alt)
            pos += op_len
        # intron
        elif cs.startswith("~"):
            op_len = int(cs[3:-2])
            pos += op_len

    return variants_dict


def info_parser(str_data):
    """Parse TSR=10;JSR=8;length=3944 string."""
    pairs = str_data.split(";")
    result_dict = {}
    for pair in pairs:
        key, value = pair.split("=")
        result_dict[key] = int(value) if value.isdigit() else value
    return result_dict


def read_annotation_file(in_file):

    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    node_pat = re.compile(
        r"\[([^|]+)\|([-+\w:]+)\|([-\w]+)\|([-,\w]+)\|([\s\w]+)@([-\s\w]+)\|\d+]"
    )

    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    trx_to_sr_dict = {}
    with open(in_file) as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            trx_id = row["transcript_id"]
            annotation = row["annotation"]
            transcript_group = row["transcript_group"]
            info = row["info"]
            tsr = info_parser(info)["TSR"]
            trx_to_sr_dict[trx_id] = tsr
    return trx_to_sr_dict


def bam_parser(in_bam, in_annotation_file, ref_genome):

    genome_fasta = Fasta(str(ref_genome), sequence_always_upper=True)

    # Open BAM file with long-read alignments
    bamfile = pysam.AlignmentFile(in_bam, "rb")

    trx_to_sr_dict = read_annotation_file(in_annotation_file)

    position_type_dict = {}
    # Iterate over each read in the BAM file
    # consider all the reads including primary alignment and supplementary alignment
    for read in bamfile:
        if read.has_tag("cs") and not read.has_tag(
            "SA"
        ):  # Check if the 'cs' tag is present, not chimeric alignment
            cs_string = read.get_tag("cs")  # Fetch the cs tag

            # Reference position and sequence
            ref_start = read.reference_start
            chrom = read.reference_name
            trx_name = read.query_name

            tmp_list = trx_name.split()

            trx_id = tmp_list[0]

            support_read_num = trx_to_sr_dict.get(trx_id, 0)

            support_trx = f"{trx_id}"

            variants_dict = parse_cs_tag(cs_string, chrom, ref_start, genome_fasta)
            for pos in variants_dict:
                var_type, ref, alt = variants_dict[pos]
                key = f"{chrom}\t{pos}\t{var_type}"
                if key not in position_type_dict:
                    position_type_dict[key] = {
                        "ref": ref,
                        "alt": alt,
                        "support_trx": {support_trx},
                        "support_read_num": support_read_num,
                    }
                else:
                    position_type_dict[key]["support_trx"].add(support_trx)
                    position_type_dict[key]["support_read_num"] += support_read_num
    return position_type_dict


def obtain_depth(bam_file, position_type_dict):
    depth_dict = {}
    for key in position_type_dict:
        chrom, position, var_type = key.split("\t")
        position = int(position) + 1
        depth = depth_calculation(bam_file, chrom, position)
        depth_dict["{}\t{}".format(chrom, position)] = depth
    return depth_dict


def depth_calculation(bam_file, chrom, position, mapq=1):
    # 1-based position
    cmd = (
        f"samtools depth -a -q {mapq} -Q 0 -r {chrom}:{position}-{position} {bam_file}"
    )
    depth_flag, result = run_cmd(cmd, "Calculate Depth.")

    depth = 0
    if depth_flag:
        result_file = BytesIO(result)
        result_string = result_file.getvalue().decode("utf-8")
        for line in result_string.split("\n"):
            if line:
                chrm, pos, _depth = line.rstrip().split()
                depth = int(_depth)
                return depth


def ouput_vcf(position_type_dict, depth_dict, vcf_name):
    sample = os.path.splitext(os.path.basename(vcf_name))[0]
    vcf_header = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##ALT=<ID=INV,Description="Inversion">
##ALT=<ID=BND,Description="Translocation">
##ALT=<ID=INS,Description="Insertion">
##FILTER=<ID=LowQual,Description="PE/SR support below 3 or mapping quality below 20.">
##INFO=<ID=DP,Number=2,Type=Integer,Description="Total depth of junction">
##INFO=<ID=SpliecedSite,Number=2,Type=String,Description="Splieced site">
##INFO=<ID=STRAND,Number=1,Type=String,Description="Junction strand">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the structural variant">
##INFO=<ID=AO,Number=1,Type=Integer,Description="Reads support of the exitron">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">
##INFO=<ID=PSO,Number=1,Type=Integer,Description="Percent spliced-out">
##INFO=<ID=GeneName,Number=1,Type=String,Description="Gene name">
##INFO=<ID=GeneID,Number=1,Type=String,Description="Gene ID">
##INFO=<ID=MAPQ,Number=1,Type=Integer,Description="Median mapping quality of paired-ends">
##INFO=<ID=SR,Number=1,Type=Integer,Description="Split-read support">
##INFO=<ID=SRQ,Number=1,Type=Float,Description="Split-read consensus alignment quality">
##INFO=<ID=CONSENSUS,Number=1,Type=String,Description="Split-read consensus sequence">
##INFO=<ID=CE,Number=1,Type=Float,Description="Consensus sequence entropy">
##INFO=<ID=CT,Number=1,Type=String,Description="Paired-end signature induced connection type">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">
##INFO=<ID=PRECISE,Number=0,Type=Flag,Description="Precise structural variation">
##INFO=<ID=SVMETHOD,Number=1,Type=String,Description="Type of approach used to detect SV">
##INFO=<ID=INSLEN,Number=1,Type=Integer,Description="Predicted length of the insertion">
##INFO=<ID=HOMLEN,Number=1,Type=Integer,Description="Predicted microhomology length using a max. edit distance of 2">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{0}
""".format(
        sample
    )

    with open(vcf_name, "w") as f:
        f.write(vcf_header)
        for key in position_type_dict:
            chrom, position, var_type = key.split("\t")
            tmp_dict = position_type_dict[key]
            ref = tmp_dict["ref"]
            alt = tmp_dict["alt"]
            support_trx = tmp_dict["support_trx"]
            support_read_num = tmp_dict["support_read_num"]
            support_trx_str = ",".join(support_trx)
            dp = depth_dict[f"{chrom}\t{int(position)+1}"]
            f.write(
                f"{chrom}\t{int(position) + 1}\t.\t{ref}\t{alt}\t.\t.\tSVTYPE={var_type};TRANSCRIPTS={support_trx_str};SR={support_read_num};DP={dp}\tGT\t0/1\n"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="input",
        help="input transcript BAM file",
        required=True,
    )
    parser.add_argument(
        "-b",
        "--bam",
        action="store",
        dest="bam",
        help="input FLNC mapped BAM file",
        required=True,
    )
    parser.add_argument(
        "-a",
        "--abundance",
        action="store",
        dest="abundance",
        help="transcript annotation file",
        required=True,
    )
    parser.add_argument(
        "-r",
        "--ref",
        action="store",
        dest="ref",
        help="reference fasta (default: %(default)s)",
        default="/projects/b1171/twp7981/database/genome/hg38.fa",
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output VCF (default: %(default)s)",
        default="output.vcf",
    )
    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_bam = args.input
    flnc_bam = args.bam
    abundance_file = args.abundance
    out_vcf = args.output
    ref_genome = args.ref

    position_type_dict = bam_parser(in_bam, abundance_file, ref_genome)
    depth_dict = obtain_depth(flnc_bam, position_type_dict)
    ouput_vcf(position_type_dict, depth_dict, out_vcf)
