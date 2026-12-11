#!/usr/bin/env python
# -*- coding: utf-8 -*-
import HTSeq
from intervaltree import IntervalTree
import pandas as pd
from collections import defaultdict
import csv
import argparse
from loguru import logger


# Parse input coordinates
def parse_coordinates(coord_string):
    """Parse the input coordinate string into chromosome, strand and exons."""
    parts = coord_string.split(";")

    # Parse each component
    coord_dict = {}
    for part in parts:
        key, value = part.split(":")
        coord_dict[key] = value

    # Parse chromosome
    chrom = coord_dict.get("chrom", "").strip()

    # Parse strand
    strand = coord_dict.get("strand", "").strip()

    # Parse exons
    exons_str = coord_dict.get("exons", "").strip()
    exons = []
    if exons_str:
        for exon in exons_str.split(","):
            start, end = map(int, exon.split("-"))
            exon_interval = HTSeq.GenomicInterval(chrom, start, end, strand)
            exons.append(exon_interval)

    # FIX(prostate): always ascending genomic order (reference exons are sorted the same way)
    exons.sort(key=lambda iv: iv.start)
    return exons


def build_gene_transcript_exon_map(gtf_file):
    """Build a dictionary mapping from gene_id to transcript_ids and exons."""
    # Create HTSeq genomic array for the GTF file
    gtf = HTSeq.GFF_Reader(gtf_file)

    gene_to_transcripts = {}
    transcript_to_exons = {}

    for feature in gtf:
        if feature.type == "exon":
            gene_id = feature.attr.get("gene_id", "")
            transcript_id = feature.attr.get("transcript_id", "")

            if gene_id != "" and transcript_id != "":
                # Skip if missing essential attributes
                if not gene_id or not transcript_id:
                    continue

                # Create interval for this exon
                exon_interval = feature.iv

                # Add transcript to gene map
                if gene_id not in gene_to_transcripts:
                    gene_to_transcripts[gene_id] = set()
                gene_to_transcripts[gene_id].add(transcript_id)

                # Add exon to transcript map
                if transcript_id not in transcript_to_exons:
                    transcript_to_exons[transcript_id] = []
                transcript_to_exons[transcript_id].append(exon_interval)

    # FIX(prostate): RefSeq lists minus-strand exons in descending order; the segment
    # exons (parse_coordinates) are ascending.  Compare both in ascending genomic order,
    # otherwise mutually-exclusive exons can never be detected on the minus strand.
    for transcript_id in transcript_to_exons:
        transcript_to_exons[transcript_id].sort(key=lambda iv: iv.start)

    return gene_to_transcripts, transcript_to_exons


def create_gene_interval_tree_dict(gtf_file):
    """Constructs a two-layered dictionary from a GTF file for efficient gene overlap queries."""

    gtf = HTSeq.GFF_Reader(gtf_file)
    gene_dict = defaultdict(lambda: defaultdict(IntervalTree))
    gene_loc = {}  # FIX(prostate): gene_id -> (chrom, strand, start, end), for fusion adjacency
    gene_biotype = {}

    for feature in gtf:
        if feature.type == "gene":
            chrom = feature.iv.chrom
            strand = feature.iv.strand
            gene_id = feature.attr.get("gene_id", "")
            # transcript_id = feature.attr.get("transcript_id", "")
            if gene_id != "":
                gene_dict[strand][chrom][feature.iv.start : feature.iv.end] = gene_id
                gene_loc[gene_id] = (chrom, strand, feature.iv.start, feature.iv.end)
                gene_biotype[gene_id] = feature.attr.get("gene_biotype", "")

    return gene_dict, gene_loc, gene_biotype


# Only these biotypes count as genes "between" two fused genes; pseudogenes, snoRNAs,
# immune gene segments etc. lying in between do not break a readthrough.
BLOCKING_BIOTYPES = {"protein_coding", "lncRNA"}


READTHROUGH_MAX_GAP = 150000  # set from --readthrough-max-gap


def fusion_type(associated_gene, gene_dict, gene_loc, gene_biotype):
    """Classify a fusion as readthrough (adjacent genes, same strand, small gap) or non_adjacent."""
    genes = split_fused_genes(associated_gene, gene_loc)
    if len(genes) < 2 or any(g not in gene_loc for g in genes):
        logger.warning(f"fusion genes not resolvable in reference: {associated_gene}")
        return "non_adjacent fusion"
    locs = [gene_loc[g] for g in genes]
    if len({(c, s) for c, s, _, _ in locs}) != 1:
        return "non_adjacent fusion"
    chrom, strand = locs[0][0], locs[0][1]
    locs = sorted(locs, key=lambda x: x[2])
    for (_, _, s1, e1), (_, _, s2, e2) in zip(locs, locs[1:]):
        lo, hi = min(e1, e2), max(s1, s2)
        if lo >= hi:  # overlapping genes are adjacent
            continue
        if hi - lo > READTHROUGH_MAX_GAP:
            return "non_adjacent fusion"
        between = {
            iv.data
            for iv in gene_dict[strand][chrom].overlap(lo, hi)
            if iv.begin >= lo and iv.end <= hi and iv.data not in genes
            and gene_biotype.get(iv.data, "") in BLOCKING_BIOTYPES
        }
        if between:
            return "non_adjacent fusion"
    return "readthrough fusion"


def split_fused_genes(name, gene_loc):
    """Split 'A_B' into reference gene ids, preferring the longest valid prefix."""
    parts = name.split("_")
    out, i = [], 0
    while i < len(parts):
        for j in range(len(parts), i, -1):
            cand = "_".join(parts[i:j])
            if cand in gene_loc or j == i + 1:
                out.append(cand)
                i = j
                break
    return out


def find_overlapping_genes(exon_interval, gene_dict):
    """Find genes that overlap with the given exons using the pre-constructed dictionary."""
    chrom = exon_interval[0].chrom
    strand = exon_interval[0].strand
    overlapping_genes = set()

    if strand in gene_dict and chrom in gene_dict[strand]:
        gene_interval_tree = gene_dict[strand][chrom]
        for iv in exon_interval:
            exon_start = iv.start
            exon_end = iv.end
            for interval in gene_interval_tree.overlap(exon_start, exon_end):
                overlapping_genes.add(interval.data)
    return overlapping_genes


def create_genomic_interval(chrom, start, end, strand):
    """Create a GenomicInterval object from HTSeq."""
    return HTSeq.GenomicInterval(chrom, start, end, strand)


def check_mutually_exclusive_exons(transcript1, transcript2):
    """Check if two transcripts contain mutually exclusive exons."""
    result = {
        "has_mutually_exclusive_exons": False,
        "mutually_exclusive_pairs": [],
        "positions": [],
    }

    # Check criterion 1: same number of exons
    if len(transcript1) != len(transcript2):
        return result

    # Find common exons and potential mutually exclusive exons
    common_exons = []
    diff_positions = []

    for i in range(len(transcript1)):
        exon1 = transcript1[i]
        exon2 = transcript2[i]

        if exons_are_identical(exon1, exon2):
            common_exons.append(i)
        else:
            diff_positions.append(i)

    # If no differences, they're not mutually exclusive
    if not diff_positions:
        return result

    # Check for contiguous blocks of different exons
    diff_blocks = []
    current_block = [diff_positions[0]]

    for i in range(1, len(diff_positions)):
        if diff_positions[i] == diff_positions[i - 1] + 1:
            current_block.append(diff_positions[i])
        else:
            diff_blocks.append(current_block)
            current_block = [diff_positions[i]]

    diff_blocks.append(current_block)

    # Check each block for mutual exclusivity
    for block in diff_blocks:
        # Check if the block is flanked by common exons
        start_pos = block[0]
        end_pos = block[-1]

        # Check if the block is flanked by identical exons
        has_upstream_match = start_pos > 0 and start_pos - 1 in common_exons
        has_downstream_match = (
            end_pos < len(transcript1) - 1 and end_pos + 1 in common_exons
        )

        # Both upstream and downstream flanking exons must be present for mutually exclusive exons
        if not (has_upstream_match and has_downstream_match):
            continue

        # Check for criterion 3: No overlap between mutually exclusive exons
        mutually_exclusive = True
        for pos in block:
            exon1 = transcript1[pos]
            exon2 = transcript2[pos]

            if exons_overlap(exon1, exon2):
                mutually_exclusive = False
                break

        if mutually_exclusive:
            # Add the mutually exclusive exons to the result
            exons1 = [transcript1[pos] for pos in block]
            exons2 = [transcript2[pos] for pos in block]
            result["mutually_exclusive_pairs"].append((exons1, exons2))
            result["positions"].append(block)
            result["has_mutually_exclusive_exons"] = True

    return result


def exons_are_identical(exon1, exon2):
    """Check if two exons are identical."""
    return (
        exon1.chrom == exon2.chrom
        and exon1.start == exon2.start
        and exon1.end == exon2.end
        and exon1.strand == exon2.strand
    )


def exons_overlap(exon1, exon2):
    """Check if two exons overlap."""
    # Different chromosomes or strands cannot overlap
    if exon1.chrom != exon2.chrom or exon1.strand != exon2.strand:
        return False

    # Check for overlap
    return max(exon1.start, exon2.start) < min(exon1.end, exon2.end)


def check_mutually_exclusive_exons_for_gene(
    input_interval, overlapping_genes, gene_to_transcripts, transcript_to_exons
):
    for gene in overlapping_genes:
        if gene in gene_to_transcripts:
            for transcript in gene_to_transcripts[gene]:
                if transcript in transcript_to_exons:
                    ref_interval = transcript_to_exons[transcript]
                    logger.trace(f"{ref_interval=}, {input_interval=}")
                    result = check_mutually_exclusive_exons(
                        ref_interval, input_interval
                    )
                    logger.trace(f"{result=}")  # FIX(prostate): was warning (log flood)
                    if result["has_mutually_exclusive_exons"]:
                        return True
    return False


def segment_group_assignment_for_FSM(subcategory, segment_length, ref_length):

    supergroup = "Canonical segment"

    if subcategory == "mono-exon":
        if segment_length <= ref_length:
            group = "internal_fragment"
        else:
            group = "end-extended_transcript"
    # currently all the reference_match are alternative_5end
    elif subcategory == "reference_match":
        if segment_length <= ref_length:
            group = "3prime_fragment"
        else:
            group = "end-extended_transcript"
    elif subcategory == "alternative_3end":
        if segment_length <= ref_length:
            group = "5prime_fragment"
        else:
            group = "end-extended_transcript"
    elif subcategory == "alternative_5end":
        if segment_length <= ref_length:
            group = "3prime_fragment"
        else:
            group = "end-extended_transcript"
    elif subcategory == "alternative_3end5end":
        if segment_length <= ref_length:
            group = "internal_fragment"
        else:
            group = "end-extended_transcript"

    return group, supergroup


def segment_group_assignment(category, subcategory):
    """ """
    group = supergroup = None  # FIX(prostate): fail loudly on unhandled pairs (was UnboundLocalError)
    # Rule 1: ISM with intron_retention
    if category == "incomplete-splice_match" and subcategory == "intron_retention":
        group = "intron_retention"
        supergroup = "Splice-variant segment"

    # Rule 2: ISM with mono-exon
    if category == "incomplete-splice_match" and subcategory == "mono-exon":
        group = "internal_fragment"
        supergroup = "Canonical segment"

    # Rule 3: fusion
    if category in ["fusion"]:
        group = "fusion"
        supergroup = "Gene-fusion segment"

    if category in ["genic"]:
        group = "intron_retention"
        supergroup = "Splice-variant segment"

    # Rule 4: FSM
    # if category == "full-splice_match":
    #    group = "full_fragment"
    #    supergroup = "Canonical segment"

    # Rule 5: ISM with 3prime_fragment
    if category == "incomplete-splice_match" and subcategory == "3prime_fragment":
        group = "3prime_fragment"
        supergroup = "Canonical segment"

    # Rule 6: ISM with 5prime_fragment
    if category == "incomplete-splice_match" and subcategory == "5prime_fragment":
        group = "5prime_fragment"
        supergroup = "Canonical segment"

    # Rule 7: ISM with internal_fragment
    if category == "incomplete-splice_match" and subcategory == "internal_fragment":
        group = "internal_fragment"
        supergroup = "Canonical segment"

    # Rule 8: intergenic
    if category == "intergenic":
        group = "intergenic"
        supergroup = "Neo-segment"

    # Rule 9: antisense
    if category == "antisense":
        group = "antisense"
        supergroup = "Neo-segment"

    if category == "genic_intron":
        group = "intronic"
        supergroup = "Neo-segment"

    """
    if (
        category == "novel_not_in_catalog"
        and subcategory == "at_least_one_novel_splicesite"
    ):
        group = "alternative_splice_site"
        supergroup = "Splice-variant segment"
    """

    if category == "novel_not_in_catalog" and subcategory == "intron_retention":
        group = "intron_retention"
        supergroup = "Splice-variant segment"

    if (
        category == "novel_in_catalog"
        and subcategory == "combination_of_known_junctions"
    ):
        group = "alternative_splice_site"
        supergroup = "Splice-variant segment"

    if (
        category == "novel_in_catalog"
        and subcategory == "combination_of_known_splicesites"
    ):
        group = "exon_skipping"
        supergroup = "Splice-variant segment"

    if category == "novel_in_catalog" and subcategory == "intron_retention":
        group = "intron_retention"
        supergroup = "Splice-variant segment"

    if (
        category == "novel_in_catalog"
        and subcategory == "mono-exon_by_intron_retention"
    ):
        group = "intron_retention"
        supergroup = "Splice-variant segment"

    if group is None:
        raise ValueError(
            f"segment_group_assignment: unhandled category/subcategory pair: {category}/{subcategory}"
        )
    return group, supergroup


def main(in_file, out_file, ref_gtf):

    gene_dict, gene_loc, gene_biotype = create_gene_interval_tree_dict(ref_gtf)
    gene_to_transcripts, transcript_to_exons = build_gene_transcript_exon_map(ref_gtf)

    new_columns = ["group", "supergroup"]
    with open(in_file, "r") as in_f, open(out_file, "w") as out_f:
        reader = csv.DictReader(in_f, delimiter="\t")
        fieldnames = reader.fieldnames + new_columns
        writer = csv.DictWriter(out_f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in reader:
            unique_id = row["unique_id"]
            category = row["category"]
            subcategory = row["subcategory"]
            segment_length = row["segment_length"]
            ref_length = row["ref_length"]
            associated_gene = row["associated_gene"]

            if (
                category == "novel_not_in_catalog"
                and subcategory == "at_least_one_novel_splicesite"
            ):
                group = "alternative_splice_site"
                supergroup = "Splice-variant segment"

                input_interval = parse_coordinates(unique_id)
                # logger.info(f"{input_interval=}")
                overlapping_genes = find_overlapping_genes(input_interval, gene_dict)
                # logger.info(f"{overlapping_genes=}")
                if len(overlapping_genes) > 0:
                    mutual_exclusivity = check_mutually_exclusive_exons_for_gene(
                        input_interval,
                        overlapping_genes,
                        gene_to_transcripts,
                        transcript_to_exons,
                    )
                    if mutual_exclusivity:
                        group = "mutually_exclusive_exons"

            elif category == "full-splice_match":
                # group, supergroup = segment_group_assignment_for_FSM(
                #    subcategory, segment_length, ref_length
                # )
                supergroup = "Canonical segment"
                group = "alternative_end_transcript"

            else:
                group, supergroup = segment_group_assignment(category, subcategory)
                if supergroup == "Gene-fusion segment":
                    # FIX(prostate): adjacency from the reference GTF instead of a hard-coded list
                    group = fusion_type(associated_gene, gene_dict, gene_loc, gene_biotype)

            row["group"] = group
            row["supergroup"] = supergroup
            writer.writerow(row)


# Example usage
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i", "--input", action="store", dest="input", help="", required=True
    )
    parser.add_argument(
        "-r",
        "--ref",
        action="store",
        dest="ref",
        help="reference GTF",
        required=True,  # FIX(prostate): was a relative path to the old reference
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="(default: %(default)s)",
        default="output.txt",
    )
    parser.add_argument(
        "--readthrough-max-gap",
        type=int,
        default=150000,
        help="max gap (bp) between fused genes for a readthrough fusion (default: %(default)s)",
    )
    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()
    READTHROUGH_MAX_GAP = args.readthrough_max_gap

    in_file = args.input
    out_file = args.output
    ref_gtf = args.ref

    main(in_file, out_file, ref_gtf)
