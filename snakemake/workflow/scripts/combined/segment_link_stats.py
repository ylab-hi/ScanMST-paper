#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import re
import argparse
from collections import defaultdict
import csv

def parse_text(in_txt, out_file):
    link_dict = {
        "I": "ICRL",
        "X": "ICRL",
        "II": "ICTL",
        "III": "ICTL",
        "VIII": "ICTL",
        "IX": "ICTL",
        "VI": "ITPL",
        "V": "ITPL",
        "IV": "ITTL",
        "VII": "ITTL",
    }

    counter = defaultdict(int)
    with open(in_txt, "r") as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            source_region = row["source_region"]
            target_region = row["target_region"]

            source_chrom, source_start, source_end, source_strand = extract_chrom_start_end_strand(source_region)
            target_chrom, target_start, target_end, target_strand = extract_chrom_start_end_strand(target_region)

            if source_chrom is None or target_chrom is None:
                # FIX(prostate): fail instead of silently undercounting
                raise ValueError(f"Invalid region format in row: {row}")

            link_subtype = None

            if source_chrom == target_chrom:
                # ICRL
                if source_strand == target_strand == "+":
                    link_subtype = "I"
                elif source_strand == target_strand == "-":
                    link_subtype = "X"
                # ICTL
                elif source_strand == "-" and target_strand == "+":
                    link_subtype = "II" if target_start <= source_start else "III"
                elif source_strand == "+" and target_strand == "-":
                    link_subtype = "VIII" if target_end <= source_end else "IX"
            else:
                # ITPL
                if source_strand == "+" and target_strand == "+":
                    link_subtype = "VI"
                elif source_strand == "-" and target_strand == "-":
                    link_subtype = "V"
                # ITTL
                elif source_strand == "+" and target_strand == "-":
                    link_subtype = "VII"
                elif source_strand == "-" and target_strand == "+":
                    link_subtype = "IV"
            if link_subtype:
                counter[link_subtype] += 1

    with open(out_file, "w") as f:
        f.write("Link\tsubtype\tnumber\n")
        for link_subtype in link_dict:
            try:
                link = link_dict[link_subtype]
                count = counter[link_subtype]
                f.write(f"{link}\t{link_subtype}\t{count}\n")
            except KeyError:
                print(f"Warning: link_subtype '{link_subtype}' not found in link_dict.")


def extract_chrom_start_end_strand(region_string):
    # FIX(prostate): chrom was \w+ (rows with '.'/'-' in contig names were silently skipped)
    pat = re.compile(r"(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)\((?P<strand>[+-])\)")
    match = pat.match(region_string)
    if match:
        chrom = match.group("chrom")
        start = int(match.group("start"))
        end = int(match.group("end"))
        strand = match.group("strand")
        return chrom, start, end, strand
    else:
        return None, None, None, None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="input",
        help="adjacent segments combined file",
        required=True,
    )

    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output file for segment link statistics",
        default="segment_link.data.txt",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_txt = args.input

    out_file = args.output

    parse_text(in_txt, out_file)
