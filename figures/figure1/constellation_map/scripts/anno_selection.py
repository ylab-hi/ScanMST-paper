#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import os
import sys
import shutil
import argparse
import tempfile
import numpy as np
import re
import subprocess
from collections import defaultdict
from collections import namedtuple
from collections import Counter
from loguru import logger




def info_parser(str_data):
    """Parse SR=10;OSR=8;length=3944 string."""
    pairs = str_data.split(";")
    result_dict = {}
    for pair in pairs:
        key, value = pair.split("=")
        result_dict[key] = int(value) if value.isdigit() else value
    return result_dict


def transcripts_annotation_parser(
    in_file, output_dir
) -> dict:
    # group1: assocated_gene_name, group2: overlapping gene name,  group3: isoform category, group4: subcategory
    # node_pat = re.compile(r"\|([-\w]+)\|([-\w]+)\|([\s\w]+)@([\s\w]+)\|\d+]")

    # region
    node_pat = re.compile(r"(chr[XY\d]+:\d+-\d+:[+-])")
    # group1: chrom, group2: start-end, group3: strand
    node_pat = re.compile(r"(chr[XY\d]+):(\d+-\d+):([+-])")
    # junction
    edge_pat = re.compile(r"___([^:]+)___")


    same_loci_defined = {"TDUP|tandem-exon", "TDUP|interspersed-exon", "TDUP|recombinant-exon", "TDUP|other", "TDUP|both-neo-exon", "TDUP|3prime-neo-exon", "TDUP|between_gene", "TDUP|5prime-neo-exon"}

    os.makedirs(output_dir, exist_ok=True)
    same_loci_f = open(os.path.join(output_dir, "same.txt"), "w")
    diff_loci_f = open(os.path.join(output_dir, "diff.txt"), "w")
    with open(in_file) as f:
        header = f.readline()
        same_loci_f.write(header)
        diff_loci_f.write(header)
        for line in f:
            # 4812x1	[chr10:32901389-32958272:-|ITGB1|ITGB1|FSM@alternative_3end|3735]___TRA|between_gene___[chr16:19067662-19080092:+|COQ7|COQ7|FSM@reference_match|2642]	gene_fusion	TSR=3;JSR=3;length=5294;read_ids=m64135_220622_211525/108987601/ccs,m64135_220622_211525/131205858/ccs,m64135_220622_211525/12256799/ccs
            trx_id, annotation, transcript_group, add_info = line.rstrip().split("\t")
            info_dict = info_parser(add_info)
            junction_list = edge_pat.findall(annotation)

            if len(same_loci_defined & set(junction_list)) > 0:
                same_loci_f.write(line)
            else:
                diff_loci_f.write(line)
            #region_list = node_pat.findall(annotation)
            #selected_trx_ids.add(trx_id)

    same_loci_f.close()
    diff_loci_f.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="input",
        help="annotation txt file",
        required=False,
    )

    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output directory for same.txt / diff.txt",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    anno_file = args.input
    output_dir = args.output

    transcripts_annotation_parser(anno_file, output_dir)
