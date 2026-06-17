#!/usr/bin/env python3
"""
Add mechanism column to SV data based on abs_link_sv_diff1 and abs_link_sv_diff2 values.
- readthrough: if both abs_link_sv_diff1 <= 5 and abs_link_sv_diff2 <= 5
- splicing: otherwise (when both values are present)
- blank: if either value is missing
"""

import csv
from pathlib import Path


def classify_mechanism(abs_link_sv_diff1, abs_link_sv_diff2):
    """
    Classify mechanism based on abs_link_sv_diff1 and abs_link_sv_diff2 values.
    
    Args:
        abs_link_sv_diff1: Value of abs_link_sv_diff1 (string)
        abs_link_sv_diff2: Value of abs_link_sv_diff2 (string)
    
    Returns:
        'readthrough' if both values <= 5, 'splicing' if both present and not readthrough,
        '' if either value is missing
    """
    # Check if both values are present
    if abs_link_sv_diff1 == '' or abs_link_sv_diff2 == '':
        return ''
    
    try:
        v1 = float(abs_link_sv_diff1)
        v2 = float(abs_link_sv_diff2)
    except ValueError:
        return ''
    
    # Classify based on threshold
    if v1 <= 5 and v2 <= 5:
        return 'readthrough'
    else:
        return 'splicing'


def add_mechanism_column(input_file, output_file):
    """
    Add mechanism column to TSV file.
    
    Args:
        input_file: Path to input TSV file
        output_file: Path to output TSV file
    """
    input_path = Path(input_file)
    output_path = Path(output_file)
    
    with input_path.open('r', newline='') as fin, output_path.open('w', newline='') as fout:
        reader = csv.DictReader(fin, delimiter='\t')
        fieldnames = reader.fieldnames + ['mechanism']
        writer = csv.DictWriter(fout, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        
        for row in reader:
            abs_link_sv_diff1 = row.get('abs_link_sv_diff1', '')
            abs_link_sv_diff2 = row.get('abs_link_sv_diff2', '')
            mechanism = classify_mechanism(abs_link_sv_diff1, abs_link_sv_diff2)
            row['mechanism'] = mechanism
            writer.writerow(row)
    
    print(f"Successfully added mechanism column to {output_file}")


if __name__ == '__main__':
    # Default input and output file paths
    input_file = 'combined_adjacent_sv_with_sv_details_one_corrected_with_diffs.txt'
    output_file = 'combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt'
    
    add_mechanism_column(input_file, output_file)


