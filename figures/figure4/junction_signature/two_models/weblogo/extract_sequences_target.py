#!/usr/bin/env python3
"""
Extract reference sequences for jump-fuse entries from breakpoint_source.
Uses pyfaidx to access hg38.fa reference genome.

Usage:
    python extract_sequences.py [hg38.fa_path]
    
If no path is provided, the script will try to find hg38.fa in common locations
or use the HG38_FA environment variable.
"""

import csv
import re
from pyfaidx import Fasta
import sys
import argparse
from pathlib import Path


def parse_breakpoint(breakpoint_str):
    """
    Parse breakpoint_source string like 'chr5:115870128(+)' or 'chr3:122424697(-)'
    Returns: (chromosome, position, strand)
    """
    match = re.match(r"chr(\d+|X|Y|M):(\d+)\(([+-])\)", breakpoint_str)
    if not match:
        raise ValueError(f"Could not parse breakpoint: {breakpoint_str}")

    chr_num = match.group(1)
    pos = int(match.group(2))
    strand = match.group(3)

    chromosome = f"chr{chr_num}"
    return chromosome, pos, strand


def get_reverse_complement(seq):
    """Get reverse complement of a DNA sequence."""
    complement = {
        "A": "T",
        "T": "A",
        "G": "C",
        "C": "G",
        "a": "t",
        "t": "a",
        "g": "c",
        "c": "g",
        "N": "N",
        "n": "n",
    }
    return "".join(complement.get(base, base) for base in reversed(seq))


def extract_sequence(fasta, chromosome, position, strand, left_bp=12, right_bp=3):
    """
    Extract sequence around breakpoint.

    For positive strand (+): left 3 bp + right 12 bp
    For negative strand (-): left 12 bp + right 3 bp, then reverse complement
    """
    # Convert to 0-based coordinates for pyfaidx
    start_0based = position

    if strand == "+":
        # Positive strand: left 3 bp + right 12 bp
        seq_start = start_0based - left_bp
        seq_end = start_0based + right_bp
        seq = str(fasta[chromosome][seq_start:seq_end])
    else:  # strand == '-'
        # Negative strand: left 12 bp + right 3 bp
        seq_start = start_0based - right_bp
        seq_end = start_0based + left_bp
        seq = str(fasta[chromosome][seq_start:seq_end])
        # Reverse complement for negative strand
        seq = get_reverse_complement(seq)

    return seq


def main():
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i", "--input", action="store", dest="input", help="", required=True
    )
    parser.add_argument(
        "-t",
        "--type",
        action="store",
        dest="type",
        help="output type (default: %(default)s)",
        choices=["readthrough", "splicing"],
        default="splicing",
    )
    parser.add_argument(
        "-r",
        "--ref",
        action="store",
        dest="ref",
        help="ref genome %(default)s",
        default="/projects/b1171/twp7981/database/genome/hg38.fa",
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="(default: %(default)s)",
        default="output.gtf",
    )
    parser.add_argument(
        "-c",
        "--category",
        action="store",
        dest="category",
        help="filter by tg_pair_category value (default: all categories)",
        default=None,
    )
    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    # Reference genome path
    ref_genome_path = None

    if args.ref:
        # Use provided path
        ref_genome_path = Path(args.ref)
        fasta = Fasta(str(ref_genome_path), sequence_always_upper=True)
        if not ref_genome_path.exists():
            print(f"Error: Reference genome file not found: {ref_genome_path}")
            sys.exit(1)
    else:
        if ref_genome_path is None:
            print("Error: hg38.fa not found. Please specify the path:")
            print(
                "  1. Provide as command line argument: python extract_sequences.py /path/to/hg38.fa"
            )
            print("  2. Set HG38_FA environment variable")
            print("  3. Or place hg38.fa in one of these locations:")
            for path in possible_paths:
                print(f"     - {path}")
            sys.exit(1)
    print(f"Using reference genome: {ref_genome_path}")

    # Read the input file
    input_file = args.input
    output_file = args.output
    print(f"Reading input file: {input_file}")

    print("Extracting sequences...")
    # Read CSV file and filter for jump-fuse mechanism
    jump_fuse_rows = []
    total_rows = 0

    sequences = []
    with open(input_file, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:
            gene_id = row["gene_id"]
            source_tg_id = row["source_tg_id"]
            target_tg_id = row["target_tg_id"]
            name = f"{gene_id}_{source_tg_id}_{target_tg_id}"
            if row["mechanism"] == args.type and (args.category is None or row["tg_pair_category"] == args.category):
                breakpoint_source = row["breakpoint_target"]
                try:
                    chromosome, position, strand = parse_breakpoint(breakpoint_source)
                    sequence = extract_sequence(fasta, chromosome, position, strand)

                    # Create FASTA header
                    header = f"{name}"
                    sequences.append((header, sequence))

                except Exception as e:
                    error_msg = f"Error processing {breakpoint_source}: {e}"
                    errors.append(error_msg)
                    print(error_msg, file=sys.stderr)

    # Write FASTA file
    print(f"Writing {len(sequences)} sequences to {output_file}...")
    with open(output_file, "w") as f:
        for header, sequence in sequences:
            f.write(f">{header}\n")
            f.write(f"{sequence}\n")

    print(f"Done! Output written to: {output_file}")


if __name__ == "__main__":
    main()
