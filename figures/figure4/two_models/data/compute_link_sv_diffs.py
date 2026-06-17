#!/usr/bin/env python3
"""
Read combined_adjacent_sv_with_sv_details_one_corrected.txt and, for each row,
use breakpoint_source, breakpoint_target and sv_details_one_corrected to compute:

- link_sv_diff1      = breakpoint_source_pos - sv_pos1
- link_sv_diff2      = breakpoint_target_pos - sv_pos2
- abs_link_sv_diff1  = abs(link_sv_diff1)
- abs_link_sv_diff2  = abs(link_sv_diff2)

Write a new file with four additional columns:
link_sv_diff1, link_sv_diff2, abs_link_sv_diff1, abs_link_sv_diff2
"""

import re
import sys


def parse_breakpoint(breakpoint_str):
    """
    Parse breakpoint string like 'chr5:177351451(-)' or 'chr5:115866669(+)'.
    Returns (chromosome, position) or (None, None) on failure.
    """
    match = re.match(r'chr(\w+):(\d+)\([+-]\)', breakpoint_str)
    if match:
        chrom = "chr" + match.group(1)
        pos = int(match.group(2))
        return chrom, pos
    return None, None


def parse_sv_details_one_corrected(sv_str):
    """
    Parse sv_details_one_corrected string like 'chr5:177351219-chr5:115865953'.
    Returns (chr1, pos1, chr2, pos2) or (None, None, None, None) on failure.
    """
    if not sv_str or sv_str.strip() == "":
        return None, None, None, None

    sv_str = sv_str.strip()
    match = re.match(r'chr(\w+):(\d+)-chr(\w+):(\d+)', sv_str)
    if not match:
        return None, None, None, None

    chr1 = "chr" + match.group(1)
    pos1 = int(match.group(2))
    chr2 = "chr" + match.group(3)
    pos2 = int(match.group(4))
    return chr1, pos1, chr2, pos2


def compute_diffs(breakpoint_source, breakpoint_target, sv_str):
    """
    Compute:
      diff1 = breakpoint_source_pos - sv_pos1
      diff2 = breakpoint_target_pos - sv_pos2
      abs_diff1, abs_diff2

    Returns (diff1, diff2, abs_diff1, abs_diff2) or (None, None, None, None) if parsing fails.
    """
    source_chrom, source_pos = parse_breakpoint(breakpoint_source)
    target_chrom, target_pos = parse_breakpoint(breakpoint_target)

    if source_chrom is None or target_chrom is None:
        return None, None, None, None

    sv_chr1, sv_pos1, sv_chr2, sv_pos2 = parse_sv_details_one_corrected(sv_str)
    if sv_chr1 is None:
        return None, None, None, None

    # We assume sv_details_one_corrected is in source-target order, but chromosomes may differ.
    # Still use pos1 for source, pos2 for target as per your previous scripts.

    diff1 = source_pos - sv_pos1
    diff2 = target_pos - sv_pos2
    abs_diff1 = abs(diff1)
    abs_diff2 = abs(diff2)
    return diff1, diff2, abs_diff1, abs_diff2


def main():
    input_file = "combined_adjacent_sv_with_sv_details_one_corrected.txt"
    output_file = "combined_adjacent_sv_with_sv_details_one_corrected_with_diffs.txt"

    # Read header to get indices
    with open(input_file, "r") as f:
        header_line = f.readline().rstrip("\n")
        columns = header_line.split("\t")

    try:
        bp_source_idx = columns.index("breakpoint_source")
        bp_target_idx = columns.index("breakpoint_target")
        sv_corr_idx = columns.index("sv_details_one_corrected")
    except ValueError as e:
        print(f"Error: Column not found - {e}")
        sys.exit(1)

    diffs = []

    # Process rows
    with open(input_file, "r") as f:
        next(f)  # skip header
        for line in f:
            line = line.rstrip("\n")
            if not line:
                diffs.append((None, None, None, None))
                continue

            fields = line.split("\t")
            if len(fields) <= max(bp_source_idx, bp_target_idx, sv_corr_idx):
                diffs.append((None, None, None, None))
                continue

            breakpoint_source = fields[bp_source_idx]
            breakpoint_target = fields[bp_target_idx]
            sv_corr = fields[sv_corr_idx] if fields[sv_corr_idx] != "" else ""

            if sv_corr == "":
                diffs.append((None, None, None, None))
            else:
                d1, d2, ad1, ad2 = compute_diffs(breakpoint_source, breakpoint_target, sv_corr)
                diffs.append((d1, d2, ad1, ad2))

    # Write output with additional columns
    with open(input_file, "r") as f_in, open(output_file, "w") as f_out:
        header_in = f_in.readline().rstrip("\n")
        f_out.write(
            header_in
            + "\tlink_sv_diff1\tlink_sv_diff2\tabs_link_sv_diff1\tabs_link_sv_diff2\n"
        )

        for i, line in enumerate(f_in):
            line = line.rstrip("\n")
            d1, d2, ad1, ad2 = diffs[i] if i < len(diffs) else (None, None, None, None)

            def fmt(x):
                return "" if x is None else str(x)

            f_out.write(
                line
                + "\t"
                + fmt(d1)
                + "\t"
                + fmt(d2)
                + "\t"
                + fmt(ad1)
                + "\t"
                + fmt(ad2)
                + "\n"
            )

    print(f"Wrote file with diffs to: {output_file}")


if __name__ == "__main__":
    main()


