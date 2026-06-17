#!/usr/bin/env python3
"""
Script to add breakpoint_source_overlapping and breakpoint_target_overlapping columns
to the combined_adjacent_sv_with_mechanism.txt file for readthrough mechanism entries.

The script:
1. Reads an annotated GTF file using HTSeq
2. Uses intervaltree to store all exons and introns
3. Iterates through readthrough entries
4. Checks if breakpoints fall within annotated exons, introns, or intergenic regions
"""

import argparse
import re
import csv
from collections import defaultdict
from intervaltree import IntervalTree
import HTSeq


def parse_breakpoint(breakpoint_str):
    """
    Parse breakpoint string like 'chr3:122424697' to extract chromosome and position.
    
    Args:
        breakpoint_str: String in format 'chr:position(strand)'
    
    Returns:
        tuple: (chromosome, position) or (None, None) if parsing fails
    """
    match = re.match(r'chr(\d+|X|Y|M):(\d+)', breakpoint_str)
    if match:
        chrom = f"chr{match.group(1)}"
        pos = int(match.group(2))
        return chrom, pos
    return None, None


def build_exon_and_intron_interval_trees(gtf_file):
    """
    Read GTF file using HTSeq and build interval trees of all exons and introns.
    
    For introns: Groups exons by transcript_id, sorts by position, and finds
    introns between adjacent exons (excluding first and last positions).
    
    Args:
        gtf_file: Path to the GTF file
    
    Returns:
        tuple: (exon_trees, intron_trees) - dictionaries mapping chromosome names to IntervalTree objects
    """
    exon_trees = defaultdict(IntervalTree)
    intron_trees = defaultdict(IntervalTree)
    
    # Store exons grouped by transcript_id for intron calculation
    transcripts = defaultdict(list)  # transcript_id -> list of (chrom, start, end)
    
    print(f"Reading GTF file: {gtf_file}")
    gtf = HTSeq.GFF_Reader(gtf_file)
    
    exon_count = 0
    for feature in gtf:
        if feature.type == "exon":
            chrom = feature.iv.chrom
            start = feature.iv.start  # 0-based start (HTSeq uses 0-based)
            end = feature.iv.end      # 0-based end (exclusive)
            
            # IntervalTree uses [start, end) format with 0-based coordinates
            # HTSeq coordinates are already 0-based, so we can use them directly
            exon_trees[chrom][start:end] = feature
            exon_count += 1
            
            # Extract transcript_id from attributes
            transcript_id = feature.attr.get('transcript_id', None)
            if transcript_id:
                transcripts[transcript_id].append((chrom, start, end))
    
    print(f"Loaded {exon_count} exons across {len(exon_trees)} chromosomes")
    
    # Build intron interval trees
    intron_count = 0
    for transcript_id, exon_list in transcripts.items():
        if len(exon_list) < 2:
            continue  # Need at least 2 exons to have introns
        
        # Group exons by chromosome and sort by position
        chrom_exons = defaultdict(list)
        for chrom, start, end in exon_list:
            chrom_exons[chrom].append((start, end))
        
        # Process each chromosome separately
        for chrom, exons in chrom_exons.items():
            # Sort exons by start position
            exons_sorted = sorted(exons, key=lambda x: (x[0], x[1]))
            
            # Find introns between adjacent exons (excluding first and last)
            # Intron is from end of exon i to start of exon i+1
            for i in range(len(exons_sorted) - 1):
                exon_end = exons_sorted[i][1]  # 0-based end (exclusive) of exon i
                next_exon_start = exons_sorted[i + 1][0]  # 0-based start of exon i+1
                
                # Intron spans from exon_end to next_exon_start
                if next_exon_start > exon_end:
                    intron_start = exon_end  # 0-based start (inclusive)
                    intron_end = next_exon_start  # 0-based end (exclusive)
                    intron_trees[chrom][intron_start:intron_end] = transcript_id
                    intron_count += 1
    
    print(f"Loaded {intron_count} introns across {len(intron_trees)} chromosomes")
    return exon_trees, intron_trees


def check_breakpoint_in_exon(chrom, pos, exon_tree):
    """
    Check if a breakpoint position falls within any exon.
    
    Args:
        chrom: Chromosome name
        pos: 1-based position
        exon_tree: Dictionary of IntervalTree objects keyed by chromosome
    
    Returns:
        bool: True if position is within an exon, False otherwise
    """
    if chrom not in exon_tree:
        return False
    
    # HTSeq uses 0-based coordinates, so convert 1-based pos to 0-based
    # IntervalTree uses [start, end) format
    pos_0based = pos - 1
    
    # Check if position overlaps with any exon interval
    overlapping = exon_tree[chrom][pos_0based]
    return len(overlapping) > 0


def check_breakpoint_in_intron(chrom, pos, intron_tree):
    """
    Check if a breakpoint position falls within any intron.
    
    Args:
        chrom: Chromosome name
        pos: 1-based position
        intron_tree: Dictionary of IntervalTree objects keyed by chromosome
    
    Returns:
        bool: True if position is within an intron, False otherwise
    """
    if chrom not in intron_tree:
        return False
    
    # HTSeq uses 0-based coordinates, so convert 1-based pos to 0-based
    # IntervalTree uses [start, end) format
    pos_0based = pos - 1
    
    # Check if position overlaps with any intron interval
    overlapping = intron_tree[chrom][pos_0based]
    return len(overlapping) > 0


def process_sv_file(input_file, output_file, gtf_file):
    """
    Process the SV file and add breakpoint overlapping columns.
    
    Args:
        input_file: Path to input TSV file
        output_file: Path to output TSV file
        gtf_file: Path to GTF annotation file
    """
    # Build exon and intron interval trees
    exon_trees, intron_trees = build_exon_and_intron_interval_trees(gtf_file)
    
    # Read the input file
    print(f"Reading input file: {input_file}")
    rows = []
    fieldnames = None
    
    with open(input_file, 'r', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        fieldnames = reader.fieldnames
        rows = list(reader)
    
    print(f"Total rows: {len(rows)}")
    
    # Add new columns to fieldnames
    if fieldnames:
        fieldnames = list(fieldnames) + ['breakpoint_source_overlapping', 'breakpoint_target_overlapping']
    
    # Count jump-fuse entries
    jump_fuse_count = sum(1 for row in rows if row.get('mechanism') == 'readthrough')
    print(f"Rows with mechanism='readthrough': {jump_fuse_count}")
    
    processed = 0
    for row in rows:
        # Initialize new columns
        row['breakpoint_source_overlapping'] = ''
        row['breakpoint_target_overlapping'] = ''
        
        # Only process jump-fuse entries
        if row.get('mechanism') == 'readthrough' or row.get("mechanism") == "splicing":
            # Process breakpoint_source
            sv_details_one = row.get('sv_details_one_corrected', '')
            if sv_details_one:
                breakpoint_source, breakpoint_target = sv_details_one.split("-")
                chrom1, pos1 = parse_breakpoint(breakpoint_source)
                if chrom1 and pos1:
                    if check_breakpoint_in_exon(chrom1, pos1, exon_trees):
                        row['breakpoint_source_overlapping'] = 'within_exon'
                    elif check_breakpoint_in_intron(chrom1, pos1, intron_trees):
                        row['breakpoint_source_overlapping'] = 'within_intron'
                    else:
                        row['breakpoint_source_overlapping'] = 'within_intergenic'
                else:
                    row['breakpoint_source_overlapping'] = 'parse_error'
            
                chrom2, pos2 = parse_breakpoint(breakpoint_target)
                if chrom2 and pos2:
                    if check_breakpoint_in_exon(chrom2, pos2, exon_trees):
                        row['breakpoint_target_overlapping'] = 'within_exon'
                    elif check_breakpoint_in_intron(chrom2, pos2, intron_trees):
                        row['breakpoint_target_overlapping'] = 'within_intron'
                    else:
                        row['breakpoint_target_overlapping'] = 'within_intergenic'
                else:
                    row['breakpoint_target_overlapping'] = 'parse_error'
            
                processed += 1
                if processed % 100 == 0:
                    print(f"Processed {processed}/{jump_fuse_count} entries...")
    
    # Write output
    print(f"Writing output to: {output_file}")
    with open(output_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    
    print("Done!")


def main():
    parser = argparse.ArgumentParser(
        description='Add breakpoint overlapping columns to SV file for jump-fuse entries'
    )
    parser.add_argument(
        '--gtf',
        required=True,
        help='Path to annotated GTF file'
    )
    parser.add_argument(
        '--input',
        default='combined_adjacent_sv_with_mechanism.txt',
        help='Input TSV file (default: combined_adjacent_sv_with_mechanism.txt)'
    )
    parser.add_argument(
        '--output',
        default='combined_adjacent_sv_with_mechanism_with_overlapping.txt',
        help='Output TSV file (default: combined_adjacent_sv_with_mechanism_with_overlapping.txt)'
    )
    
    args = parser.parse_args()
    
    process_sv_file(args.input, args.output, args.gtf)


if __name__ == '__main__':
    main()

