#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import argparse
import tempfile
import re
from collections import defaultdict
from dataclasses import dataclass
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

    trx_to_exon_region_list = defaultdict(list)
    trx_to_segment_id_dict = {}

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

            exon_region = Region(chrom, start, end, strand)

            trx_to_exon_region_list[trx_id].append(exon_region)

            if trx_id not in trx_to_segment_id_region_dict:
                trx_to_segment_id_region_dict[trx_id] = {}
                trx_to_segment_id_region_dict[trx_id][segment_id] = Region(
                    chrom, start, end, strand
                )

                trx_to_segment_id_order_dict[trx_id].append(segment_id)

                trx_to_segment_id_exons_length_dict[trx_id] = {
                    segment_id: exon_length
                }

                trx_to_segment_id_dict[trx_id] = []
                trx_to_segment_id_dict[trx_id].append(segment_id)
            else:
                trx_to_segment_id_dict[trx_id].append(segment_id)

                if segment_id not in trx_to_segment_id_order_dict[trx_id]:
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

    return (
        sr_dict,
        trx_to_exon_region_list,
        trx_to_segment_id_dict,
        trx_to_segment_id_order_dict,
    )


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


def calculate_previous_interval_sums(intervals):
    """
    Calculates the sum of lengths of previous intervals, considering overlapping intervals.

    Args:
        intervals: A list of tuples, where each tuple represents an interval
                   (start, end).

    Returns:
        A list of integers, where the i-th element represents the sum of lengths
        of previous intervals for the i-th interval.

    # Test cases
    test_cases = [
        [(100, 200), (300, 500), (400, 700), (800, 900)],  # Should output [0, 100, 200, 500]
        [(100, 200), (300, 500), (400, 600), (700, 800)],  # Should output [0, 100, 200, 400]
        [(100, 200), (300, 500), (300, 600), (700, 800)]   # Should output [0, 100, 100, 400]
    ]
    """
    result = []
    prev_end = None
    prev_start = None
    prev_sum = 0

    for start, end in intervals:
        if prev_end is None:
            result.append(0)
        elif start <= prev_end:  # Overlapping intervals
            if prev_start is not None and prev_start < start:
                prev_sum += start - prev_start
            prev_end = max(prev_end, end)
            result.append(prev_sum)
        else:
            prev_sum += prev_end - prev_start
            result.append(prev_sum)
        prev_start = start
        prev_end = end

    return result


def calculate_previous_exon_sums_on_xaxis(sorted_unique_exons):
    """
    Calculates the sum of lengths of previous intervals, considering overlapping intervals.

    # Test cases
    test_cases = [
        [(100, 200), (300, 500), (400, 700), (800, 900)],  # Should output [0, 100, 200, 500]
        [(100, 200), (300, 500), (400, 600), (700, 800)],  # Should output [0, 100, 200, 400]
        [(100, 200), (300, 500), (300, 600), (700, 800)]   # Should output [0, 100, 100, 400]
    ]
    """
    result = {}
    prev_end = None
    prev_start = None
    prev_sum = 0

    for exon in sorted_unique_exons:
        start = exon.start
        end = exon.end
        if prev_end is None:
            result[exon] = 0
        elif start <= prev_end:  # Overlapping intervals
            if prev_start is not None and prev_start < start:
                prev_sum += start - prev_start
            prev_end = max(prev_end, end)
            result[exon] = prev_sum
        else:
            prev_sum += prev_end - prev_start
            result[exon] = prev_sum
        prev_start = start
        prev_end = end

    return result


def output_coordinate_for_selected_trx(
    trx_to_exon_region_list,
    trx_to_segment_id_dict,
    selected_trx_ids,
):
    trx_to_coordinate = defaultdict(list)
    for trx_id in selected_trx_ids:
        # transcriptional direction
        # [Region]
        # there may be duplicated exons in exon_list
        exon_list = trx_to_exon_region_list[trx_id]
        print(f"{exon_list=}")
        print(f"{len(exon_list)=}")
        logger.info(f"y-axis: {exon_list}")

        # x-axis operation
        sorted_unique_exons = sorted(list(set(exon_list)), key=lambda x: x.start)
        # logger.info(f"x-axis: {sorted_unique_exons=}")
        # logger.info(f"x-axis: {len(sorted_unique_exons)=}")
        sum_of_previous_exon_xaxis = calculate_previous_exon_sums_on_xaxis(
            sorted_unique_exons
        )
        logger.info(f"{sum_of_previous_exon_xaxis=}")

        # y-axis operation
        sum_of_previous_exon_yaxis = {}
        current_sum = 0
        for idx, exon in enumerate(exon_list):
            exon_length = exon.end - exon.start
            sum_of_previous_exon_yaxis[idx] = current_sum
            current_sum += exon_length

        logger.info(f"{sum_of_previous_exon_yaxis=}")

        ##########################################################
        ####### coordinate calculation (based on y-axis) #########
        for idx, exon in enumerate(exon_list):
            segment_id = trx_to_segment_id_dict[trx_id][idx]
            strand = exon.strand
            exon_length = exon.end - exon.start
            pre_x_sum = sum_of_previous_exon_xaxis[exon]
            pre_y_sum = sum_of_previous_exon_yaxis[idx]
            if strand == "+":
                x1 = pre_x_sum
                y1 = pre_y_sum
                x2 = x1 + exon_length
                y2 = y1 + exon_length
            elif strand == "-":
                x1 = pre_x_sum + exon_length
                y1 = pre_y_sum
                x2 = x1 - exon_length
                y2 = y1 + exon_length
            trx_to_coordinate[trx_id].append((x1, y1, segment_id))
            trx_to_coordinate[trx_id].append((x2, y2, segment_id))

    return trx_to_coordinate


def output_coordinate_to_text(trx_to_coordinate, output_file):
    remove_duplication = set()
    with open(output_file, "w") as f:
        f.write("transcript\tx\ty\tsegment_id\n")
        for trx_id in trx_to_coordinate:
            for x, y, segment_id in trx_to_coordinate[trx_id]:
                key = f"{trx_id}\t{x}\t{y}\t{segment_id}"
                if not key in remove_duplication:
                    f.write(f"{key}\n")
                    remove_duplication.add(key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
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

    (
        sr_dict,
        trx_to_exon_region_list,
        trx_to_segment_id_dict,
        trx_to_segment_id_order_dict,
    ) = isoseq_gtf_parser(gtf_file)

    selected_trx_ids = transcripts_annotation_parser(anno_file)

    trx_to_coordinate = output_coordinate_for_selected_trx(
        trx_to_exon_region_list,
        trx_to_segment_id_dict,
        selected_trx_ids,
    )

    output_coordinate_to_text(trx_to_coordinate, output_file)
