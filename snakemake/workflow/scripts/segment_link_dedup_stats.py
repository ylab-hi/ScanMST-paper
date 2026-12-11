#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Segment link subtype counts, deduplicated by junction breakpoints."""
import argparse
import csv
import re
import sys
from collections import Counter

LINK_OF = {
    "I": "ICRL", "X": "ICRL",
    "II": "ICTL", "III": "ICTL", "VIII": "ICTL", "IX": "ICTL",
    "VI": "ITPL", "V": "ITPL",
    "IV": "ITTL", "VII": "ITTL",
}

REGION = re.compile(r"(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)\((?P<strand>[+-])\)$")


def parse_region(region):
    m = REGION.match(region)
    if not m:
        raise ValueError(f"Invalid region format: {region!r}")
    return m["chrom"], int(m["start"]), int(m["end"]), m["strand"]


def source_breakpoint(region):
    chrom, start, end, strand = parse_region(region)
    return chrom, (end if strand == "+" else start), strand


def target_breakpoint(region):
    chrom, start, end, strand = parse_region(region)
    return chrom, (start if strand == "+" else end), strand


def link_subtype(src, tgt):
    s_chrom, s_pos, s_strand = src
    t_chrom, t_pos, t_strand = tgt
    if s_chrom == t_chrom:
        if s_strand == t_strand == "+":
            return "I"
        if s_strand == t_strand == "-":
            return "X"
        if s_strand == "-" and t_strand == "+":
            return "II" if t_pos <= s_pos else "III"
        return "VIII" if t_pos <= s_pos else "IX"  # source +, target -
    if s_strand == t_strand == "+":
        return "VI"
    if s_strand == t_strand == "-":
        return "V"
    if s_strand == "+" and t_strand == "-":
        return "VII"
    return "IV"  # source -, target +


def fmt(bp):
    return f"{bp[0]}:{bp[1]}({bp[2]})"


def main(in_txt, out_file):
    rows = 0
    row_counts = Counter()
    pairs = {}  # (src_bp, tgt_bp) -> subtype
    mismatches = Counter()
    with open(in_txt) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows += 1
            src = source_breakpoint(row["source_region"])
            tgt = target_breakpoint(row["target_region"])
            subtype = link_subtype(src, tgt)
            row_counts[subtype] += 1
            if LINK_OF[subtype] != row["link_category"]:
                mismatches[(row["link_category"], LINK_OF[subtype])] += 1
            key = (src, tgt)
            if pairs.setdefault(key, subtype) != subtype:
                raise AssertionError(f"Breakpoint pair {fmt(src)} -> {fmt(tgt)} has two subtypes")

    if mismatches:
        print(f"WARNING: link_category vs derived link mismatches: {dict(mismatches)}", file=sys.stderr)

    dedup_counts = Counter(pairs.values())
    with open(out_file, "w") as f:
        f.write("Link\tsubtype\tnumber\n")
        for subtype, link in LINK_OF.items():
            f.write(f"{link}\t{subtype}\t{dedup_counts[subtype]}\n")

    print(f"rows: {rows}\tunique breakpoint pairs: {len(pairs)}")
    print("Link\tsubtype\trows\tdedup")
    for subtype, link in LINK_OF.items():
        print(f"{link}\t{subtype}\t{row_counts[subtype]}\t{dedup_counts[subtype]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("-i", "--input", required=True, help="combined_adjacentTGs.txt")
    parser.add_argument("-o", "--output", required=True, help="segment_link.dedup.data.txt")
    args = parser.parse_args()
    main(args.input, args.output)
