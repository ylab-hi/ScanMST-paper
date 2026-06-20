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
from dataclasses import dataclass
from itertools import product
from typing import Optional
from loguru import logger
import HTSeq


@dataclass
class Region:
    """Class to store the information of genomic region."""

    chrom: str
    start: int
    end: int
    strand: str

    def __repr__(self) -> str:
        """Get a string representation of an Exon."""
        return f"Region({self.chrom}:{self.start}-{self.end}:({self.strand}))"

    def __hash__(self) -> int:
        """Hash an exon."""
        return hash(self.chrom) ^ hash(self.start) ^ hash(self.end) ^ hash(self.strand)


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

    trx_to_segment_id_exons_length_dict = {}
    trx_to_segment_id_order_dict = defaultdict(list)

    gtf_file = HTSeq.GFF_Reader(tmp_file)
    for feature in gtf_file:
        strand = feature.iv.strand
        chrom = feature.iv.chrom
        start = feature.iv.start
        end = feature.iv.end
        if feature.type == "exon":
            gff_line = feature.get_gff_line()
            trx_id = str(feature.attr["transcript_id"])
            gene_id = str(int(feature.attr["gene_id"]))

            exon_length = end - start

            # segment_id starts with 1 not 0
            segment_id = int(feature.attr["segment_id"])
            # logger.warning(f"{segment_id=}")

            if not trx_id in trx_to_segment_id_region_dict:
                trx_to_segment_id_region_dict[trx_id] = {}
                trx_to_segment_id_region_dict[trx_id][segment_id] = Region(
                    chrom, start, end, strand
                )

                trx_to_segment_id_order_dict[trx_id].append(segment_id)

                trx_to_segment_id_exons_length_dict[trx_id] = {
                    segment_id: exon_length
                }
            else:
                if not segment_id in trx_to_segment_id_order_dict[trx_id]:
                    trx_to_segment_id_order_dict[trx_id].append(segment_id)
                    trx_to_segment_id_exons_length_dict[trx_id].update(
                        {segment_id: exon_length}
                    )
                    trx_to_segment_id_region_dict[trx_id][segment_id] = Region(
                        chrom, start, end, strand
                    )
                else:
                    trx_to_segment_id_exons_length_dict[trx_id][
                        segment_id
                    ] += exon_length

                    if (
                        start
                        < trx_to_segment_id_region_dict[trx_id][segment_id].start
                    ):
                        trx_to_segment_id_region_dict[trx_id][
                            segment_id
                        ].start = start

                    if end > trx_to_segment_id_region_dict[trx_id][segment_id].end:
                        trx_to_segment_id_region_dict[trx_id][segment_id].end = end

            # mega_exon => GTF lines (list)
            if not trx_id in trx_to_segment_id_gtf_lines_dict:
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

    return (
        sr_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_length_dict,
        trx_to_segment_id_order_dict,
    )


def preparation_data(
    trx_to_segment_id_order_dict,
    trx_to_segment_id_exons_length_dict,
    trx_to_segment_id_region_dict,
):
    trx_to_segment_list_dict = defaultdict(list)
    for trx_id in trx_to_segment_id_order_dict:
        ordered_mega_exon_list = trx_to_segment_id_order_dict[trx_id]
        for segment_id in ordered_mega_exon_list:
            segment = trx_to_segment_id_region_dict[trx_id][segment_id]
            exons_length = trx_to_segment_id_exons_length_dict[trx_id][segment_id]
            trx_to_segment_list_dict[trx_id].append((segment, exons_length))

    return trx_to_segment_list_dict


def info_parser(str_data):
    """Parse SR=10;OSR=8;length=3944 string."""
    pairs = str_data.split(";")
    result_dict = {}
    for pair in pairs:
        key, value = pair.split("=")
        result_dict[key] = int(value) if value.isdigit() else value
    return result_dict


def transcripts_annotation_parser(
    in_file,
) -> dict:
    # group1: assocated_gene_name, group2: overlapping gene name,  group3: isoform category, group4: subcategory
    # node_pat = re.compile(r"\|([-\w]+)\|([-\w]+)\|([\s\w]+)@([\s\w]+)\|\d+]")

    # region
    node_pat = re.compile(r"(chr[XY\d]+:\d+-\d+:[+-])")
    # group1: chrom, group2: start-end, group3: strand
    node_pat = re.compile(r"(chr[XY\d]+):(\d+-\d+):([+-])")
    # junction
    edge_pat = re.compile(r"___([^:]+)___")

    selected_trx_ids = set()
    with open(in_file) as f:
        f.readline()
        for line in f:
            # 4812x1	[chr10:32901389-32958272:-|ITGB1|ITGB1|FSM@alternative_3end|3735]___TRA|between_gene___[chr16:19067662-19080092:+|COQ7|COQ7|FSM@reference_match|2642]	gene_fusion	TSR=3;JSR=3;length=5294;read_ids=m64135_220622_211525/108987601/ccs,m64135_220622_211525/131205858/ccs,m64135_220622_211525/12256799/ccs
            trx_id, annotation, transcript_group, add_info = line.rstrip().split("\t")
            info_dict = info_parser(add_info)
            junction_list = edge_pat.findall(annotation)
            region_list = node_pat.findall(annotation)
            selected_trx_ids.add(trx_id)

    return selected_trx_ids


def sort_segment_list(segment_list):
    """
    Sorts the segment_list by chromosome, considering chrX and chrY.

    Args:
        segment_list: A list of tuples, where each tuple contains a Region object 
                      and an integer representing the exons_length.

    Returns:
        A sorted list of tuples.
    """
    def chromosome_key(item):
        chrom = item[1][0].chrom
        if chrom == "chrX":
            return (23, item[1][0].start)  # Treat chrX as chromosome 23
        elif chrom == "chrY":
            return (24, item[1][0].start)  # Treat chrY as chromosome 24
        else:
            _chrom = int(chrom.replace("chr",""))
            return (_chrom, item[1][0].start)

    sorted_indices = sorted(enumerate(segment_list), key=lambda x: chromosome_key(x))

    return [(i, segment) for i, segment in sorted_indices]


def calculate_cumulative_sum(sorted_segment_list_with_indices, between_chrom_distance=500):
    """
    Calculates the cumulative sum of the second value in the tuple of previous 
    elements, adding 10 to the sum when the chromosome changes.

    Args:
        sorted_segment_list_with_indices: A list of tuples, where each tuple 
            contains the original index, the sorted segment (Region, exons_length), 
            and the sorted Region object.

    Returns:
        A dictionary where keys are the original indices and values are the 
        calculated cumulative sums.
    """
    cumulative_sum_dict = {}
    previous_chrom = None
    current_sum = 0

    for index, (region, exons_length) in sorted_segment_list_with_indices:
        if previous_chrom is not None and region.chrom != previous_chrom:
            current_sum += between_chrom_distance  # Add between_chrom_distance when chromosome changes
        cumulative_sum_dict[index] = current_sum
        current_sum += exons_length
        previous_chrom = region.chrom

    return cumulative_sum_dict


def output_coordinate_for_selected_trx(
    trx_to_segment_list_dict, selected_trx_ids, between_chrom_distance=500
):
    trx_to_coordinate = defaultdict(list)
    for trx_id in selected_trx_ids:
        # transcriptional direction
        # (Region, exons_length)
        segment_list = trx_to_segment_list_dict[trx_id]
        logger.info(f"y-axis: {segment_list}")

        # x-axis operation
        sorted_segment_list_with_indices = sort_segment_list(segment_list)

        logger.info(f"x-axis: {sorted_segment_list_with_indices}")
        sum_of_previous_segment_xaxis = calculate_cumulative_sum(sorted_segment_list_with_indices, between_chrom_distance)

        # y-axis operation
        sum_of_previous_segment_yaxis = [0] * len(segment_list)
        current_sum = 0
        for idx, item in enumerate(segment_list):
            region, exons_length = item
            sum_of_previous_segment_yaxis[idx] = current_sum
            current_sum += exons_length

        logger.info(f"{sum_of_previous_segment_xaxis=}")
        logger.info(f"{sum_of_previous_segment_yaxis=}")

        ##########################################################
        ####### coordinate calculation (based on y-axis) #########
        for idx, item in enumerate(segment_list):
            region, exons_length = item
            strand = region.strand
            pre_x_sum = sum_of_previous_segment_xaxis[idx]
            pre_y_sum = sum_of_previous_segment_yaxis[idx]
            if strand == "+":
                x1 = pre_x_sum
                y1 = pre_y_sum
                x2 = x1 + exons_length
                y2 = y1 + exons_length
            elif strand == "-":
                x1 = pre_x_sum + exons_length
                y1 = pre_y_sum
                x2 = x1 - exons_length
                y2 = y1 + exons_length
            trx_to_coordinate[trx_id].append((x1, y1))
            trx_to_coordinate[trx_id].append((x2, y2))

    return trx_to_coordinate

def output_coordinate_to_text(trx_to_coordinate, output_file):
    with open(output_file, "w") as f:
        f.write("transcript\tx\ty\n")
        for trx_id in trx_to_coordinate:
            for x, y in trx_to_coordinate[trx_id]:
                f.write(f"{trx_id}\t{x}\t{y}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    # exclude the following four types
    # tandem-exon
    # interspersed-exon
    # recombinant-exon
    # TDUP|other

    parser.add_argument(
        "-g",
        "--gtf",
        action="store",
        dest="gtf",
        help="Annotated GTF file",
        required=True,
    )
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="anno",
        help="annotation txt file",
        required=False,
    )

    parser.add_argument(
        "-b",
        "--boundary",
        action="store",
        dest="boundary",
        help="between chrom distance on X-axis (default: %(default)s)",
        default=500,
        type=int,
    )

    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output coordinate file",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    gtf_file = args.gtf
    anno_file = args.anno
    output_file = args.output
    between_chrom_distance = args.boundary

    (
        sr_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_length_dict,
        trx_to_segment_id_order_dict,
    ) = isoseq_gtf_parser(gtf_file)

    trx_to_segment_list_dict = preparation_data(
        trx_to_segment_id_order_dict,
        trx_to_segment_id_exons_length_dict,
        trx_to_segment_id_region_dict,
    )

    # print(trx_to_segment_list_dict)

    selected_trx_ids = transcripts_annotation_parser(anno_file)
    # print(selected_trx_ids)

    trx_to_coordinate = output_coordinate_for_selected_trx(trx_to_segment_list_dict, selected_trx_ids, between_chrom_distance)

    output_coordinate_to_text(trx_to_coordinate, output_file)
