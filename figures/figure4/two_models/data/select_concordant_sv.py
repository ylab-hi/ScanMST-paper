#!/usr/bin/env python3
"""
Select the most concordant SV pair from sv_details based on breakpoint_source and breakpoint_target.
Output the selected pair in sv_details_one column, ordered to match breakpoint_source-breakpoint_target.
"""

import re
import sys

def parse_breakpoint(breakpoint_str):
    """
    Parse breakpoint string like 'chr5:177351451(-)' or 'chr5:115866669(+)'
    Returns (chromosome, position)
    """
    match = re.match(r'chr(\d+|X|Y|M):(\d+)\([+-]\)', breakpoint_str)
    if match:
        chrom = 'chr' + match.group(1)
        pos = int(match.group(2))
        return chrom, pos
    return None, None

def parse_sv_details(sv_details_str):
    """
    Parse sv_details string like 'chr5:115865953-chr5:177351219,chr5:115865952-chr5:177351218'
    Returns list of tuples: [(chr1, pos1, chr2, pos2), ...]
    """
    pairs = []
    if not sv_details_str or sv_details_str.strip() == '':
        return pairs
    
    # Split by comma to get individual pairs
    pair_strings = sv_details_str.split(',')
    
    for pair_str in pair_strings:
        pair_str = pair_str.strip()
        # Match pattern like 'chr5:115865953-chr5:177351219'
        match = re.match(r'chr(\d+|X|Y|M):(\d+)-chr(\d+|X|Y|M):(\d+)', pair_str)
        if match:
            chr1 = 'chr' + match.group(1)
            pos1 = int(match.group(2))
            chr2 = 'chr' + match.group(3)
            pos2 = int(match.group(4))
            pairs.append((chr1, pos1, chr2, pos2))
    
    return pairs

def find_concordant_sv_pair(breakpoint_source, breakpoint_target, sv_details):
    """
    Find the most concordant SV pair from sv_details based on breakpoint_source and breakpoint_target.
    
    For each pair in sv_details:
    - Calculate sum1 = abs(break_source - sv_pos1) + abs(break_target - sv_pos2)
    - Calculate sum2 = abs(break_source - sv_pos2) + abs(break_target - sv_pos1)
    - Keep the pair with minimum sum
    
    Returns the selected pair reordered to match breakpoint_source-breakpoint_target chromosome order.
    Format: 'chr1:pos1-chr2:pos2'
    """
    source_chrom, source_pos = parse_breakpoint(breakpoint_source)
    target_chrom, target_pos = parse_breakpoint(breakpoint_target)
    
    if source_chrom is None or target_chrom is None:
        return None
    
    sv_pairs = parse_sv_details(sv_details)
    
    if not sv_pairs:
        return None
    
    min_sum = None
    best_pair = None
    best_order = None  # 'normal' or 'reversed' to track which order had minimum sum
    
    for sv_chr1, sv_pos1, sv_chr2, sv_pos2 in sv_pairs:
        # Calculate sum for normal order: source matches sv_chr1, target matches sv_chr2
        sum1 = abs(source_pos - sv_pos1) + abs(target_pos - sv_pos2)
        
        # Calculate sum for reversed order: source matches sv_chr2, target matches sv_chr1
        sum2 = abs(source_pos - sv_pos2) + abs(target_pos - sv_pos1)
        
        # Find the minimum sum for this pair
        if sum1 <= sum2:
            current_min_sum = sum1
            current_order = 'normal'
            current_pair = (sv_chr1, sv_pos1, sv_chr2, sv_pos2)
        else:
            current_min_sum = sum2
            current_order = 'reversed'
            current_pair = (sv_chr1, sv_pos1, sv_chr2, sv_pos2)
        
        # Update best pair if this is better
        if min_sum is None or current_min_sum < min_sum:
            min_sum = current_min_sum
            best_pair = current_pair
            best_order = current_order
    
    if best_pair is None:
        return None
    
    sv_chr1, sv_pos1, sv_chr2, sv_pos2 = best_pair
    
    # Reorder to match breakpoint_source-breakpoint_target chromosome order
    # Output should always be: source_chrom:pos - target_chrom:pos
    # Use best_order to determine which position corresponds to source and which to target
    
    if best_order == 'normal':
        # sum1 was smaller: source matched sv_pos1, target matched sv_pos2
        # So sv_pos1 corresponds to source, sv_pos2 corresponds to target
        source_pos = sv_pos1
        target_pos = sv_pos2
    else:
        # sum2 was smaller: source matched sv_pos2, target matched sv_pos1
        # So sv_pos2 corresponds to source, sv_pos1 corresponds to target
        source_pos = sv_pos2
        target_pos = sv_pos1
    
    # Verify chromosome matches (if chromosomes differ, we need to check)
    if sv_chr1 != sv_chr2:
        # Different chromosomes - verify which chromosome matches source and which matches target
        if sv_chr1 == source_chrom and sv_chr2 == target_chrom:
            # sv_chr1 matches source, sv_chr2 matches target
            if best_order == 'normal':
                # Already correct: sv_pos1 (source) - sv_pos2 (target)
                return f'{sv_chr1}:{sv_pos1}-{sv_chr2}:{sv_pos2}'
            else:
                # Need to swap: sv_pos2 (source) - sv_pos1 (target)
                return f'{sv_chr2}:{sv_pos2}-{sv_chr1}:{sv_pos1}'
        elif sv_chr1 == target_chrom and sv_chr2 == source_chrom:
            # sv_chr1 matches target, sv_chr2 matches source - need to swap
            if best_order == 'normal':
                # sv_pos1 (target) - sv_pos2 (source), need to swap
                return f'{sv_chr2}:{sv_pos2}-{sv_chr1}:{sv_pos1}'
            else:
                # sv_pos2 (source) - sv_pos1 (target), already correct
                return f'{sv_chr2}:{sv_pos2}-{sv_chr1}:{sv_pos1}'
    
    # Same chromosome case - use the order determined by best_order
    # Output in source_chrom:source_pos - target_chrom:target_pos format
    return f'{source_chrom}:{source_pos}-{target_chrom}:{target_pos}'

def main():
    input_file = 'combined_adjacent_sv.txt'
    output_file = 'combined_adjacent_sv_with_sv_details_one.txt'
    
    # Read header
    with open(input_file, 'r') as f:
        header = f.readline().strip()
        columns = header.split('\t')
    
    # Find column indices
    try:
        breakpoint_source_idx = columns.index('breakpoint_source')
        breakpoint_target_idx = columns.index('breakpoint_target')
        sv_details_idx = columns.index('sv_details')
    except ValueError as e:
        print(f"Error: Column not found - {e}")
        sys.exit(1)
    
    # Process file
    results = []
    with open(input_file, 'r') as f:
        # Skip header
        next(f)
        
        for line_num, line in enumerate(f, start=2):
            fields = line.strip().split('\t')
            
            if len(fields) <= max(breakpoint_source_idx, breakpoint_target_idx, sv_details_idx):
                # Skip incomplete lines
                results.append(None)
                continue
            
            breakpoint_source = fields[breakpoint_source_idx]
            breakpoint_target = fields[breakpoint_target_idx]
            sv_details = fields[sv_details_idx]
            
            # Calculate concordant SV pair for all records (not just sv_support==yes)
            sv_details_one = find_concordant_sv_pair(breakpoint_source, breakpoint_target, sv_details)
            results.append(sv_details_one)
    
    # Write output
    with open(input_file, 'r') as f_in, open(output_file, 'w') as f_out:
        # Write header with new column
        header_line = f_in.readline().strip()
        f_out.write(header_line + '\tsv_details_one\n')
        
        # Write data lines
        for i, line in enumerate(f_in):
            line = line.rstrip('\n')
            sv_details_one_value = results[i] if i < len(results) else None
            
            if sv_details_one_value is not None:
                f_out.write(line + f'\t{sv_details_one_value}\n')
            else:
                f_out.write(line + '\t\n')
    
    # Print summary statistics
    valid_results = [r for r in results if r is not None]
    if valid_results:
        print(f"Processed {len(results)} records")
        print(f"Found {len(valid_results)} records with valid sv_details_one")
        print(f"\nOutput written to: {output_file}")
    else:
        print("No valid sv_details_one calculated.")

if __name__ == '__main__':
    main()

