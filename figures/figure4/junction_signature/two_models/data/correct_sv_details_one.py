#!/usr/bin/env python3
"""
Read combined_adjacent_sv_with_sv_details_one.txt and, for each row,
compare sv_details_one to breakpoint_source and breakpoint_target.

If BOTH breakpoint differences are <= 1 bp, correct sv_details_one so
that its coordinates exactly match breakpoint_source and breakpoint_target.

Output a new file with an additional column: sv_details_one_corrected.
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
        chrom = 'chr' + match.group(1)
        pos = int(match.group(2))
        return chrom, pos
    return None, None


def parse_sv_details_one(sv_details_one_str):
    """
    Parse sv_details_one string like 'chr5:177351219-chr5:115865953'.
    Returns (chr1, pos1, chr2, pos2) or (None, None, None, None) on failure.
    """
    if not sv_details_one_str or sv_details_one_str.strip() == "":
        return None, None, None, None

    sv_details_one_str = sv_details_one_str.strip()
    match = re.match(r'chr(\w+):(\d+)-chr(\w+):(\d+)', sv_details_one_str)
    if not match:
        return None, None, None, None

    chr1 = 'chr' + match.group(1)
    pos1 = int(match.group(2))
    chr2 = 'chr' + match.group(3)
    pos2 = int(match.group(4))
    return chr1, pos1, chr2, pos2


def correct_sv_details_one(breakpoint_source, breakpoint_target, sv_details_one_str, max_diff=1):
    """
    If sv_details_one endpoints are within max_diff bp of breakpoint_source
    and breakpoint_target respectively, correct them to exact breakpoint
    coordinates.

    Assumes sv_details_one is ordered as source-target (as produced by
    select_concordant_sv.py): first endpoint ~ source, second ~ target.
    """
    source_chrom, source_pos = parse_breakpoint(breakpoint_source)
    target_chrom, target_pos = parse_breakpoint(breakpoint_target)

    if source_chrom is None or target_chrom is None:
        return sv_details_one_str

    sv_chr1, sv_pos1, sv_chr2, sv_pos2 = parse_sv_details_one(sv_details_one_str)
    if sv_chr1 is None:
        return sv_details_one_str

    # Require chromosome consistency
    if sv_chr1 != source_chrom or sv_chr2 != target_chrom:
        return sv_details_one_str

    diff_source = abs(source_pos - sv_pos1)
    diff_target = abs(target_pos - sv_pos2)

    if diff_source <= max_diff and diff_target <= max_diff:
        # Correct both ends to exact breakpoint positions
        return f"{source_chrom}:{source_pos}-{target_chrom}:{target_pos}"

    return sv_details_one_str


def main():
    input_file = "combined_adjacent_sv_with_sv_details_one.txt"
    output_file = "combined_adjacent_sv_with_sv_details_one_corrected.txt"

    # Read header to get column indices
    with open(input_file, "r") as f:
        header_line = f.readline().rstrip("\n")
        columns = header_line.split("\t")

    try:
        bp_source_idx = columns.index("breakpoint_source")
        bp_target_idx = columns.index("breakpoint_target")
        sv_details_one_idx = columns.index("sv_details_one")
    except ValueError as e:
        print(f"Error: Column not found - {e}")
        sys.exit(1)

    corrected_values = []

    # Process rows
    with open(input_file, "r") as f:
        next(f)  # skip header
        for line in f:
            line = line.rstrip("\n")
            if not line:
                corrected_values.append("")
                continue

            fields = line.split("\t")
            if len(fields) <= max(bp_source_idx, bp_target_idx, sv_details_one_idx):
                corrected_values.append("")
                continue

            breakpoint_source = fields[bp_source_idx]
            breakpoint_target = fields[bp_target_idx]
            sv_details_one_str = fields[sv_details_one_idx] if fields[sv_details_one_idx] != "" else ""

            if sv_details_one_str == "":
                corrected_values.append("")
            else:
                corrected = correct_sv_details_one(
                    breakpoint_source,
                    breakpoint_target,
                    sv_details_one_str,
                    max_diff=1,
                )
                corrected_values.append(corrected if corrected is not None else "")

    # Write output with additional column
    with open(input_file, "r") as f_in, open(output_file, "w") as f_out:
        header_in = f_in.readline().rstrip("\n")
        f_out.write(header_in + "\tsv_details_one_corrected\n")

        for i, line in enumerate(f_in):
            line = line.rstrip("\n")
            value = corrected_values[i] if i < len(corrected_values) else ""
            f_out.write(line + "\t" + value + "\n")

    print(f"Wrote corrected file to: {output_file}")


if __name__ == "__main__":
    main()


