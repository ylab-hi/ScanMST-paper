#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import re
import os
import argparse
import tempfile
from dataclasses import dataclass
from pathlib import Path
from pyfaidx import Fasta
import csv
from loguru import logger
import subprocess
import random
import math
import numpy as np


def real_path(output_prefix) -> str:
    """Obtain real path according to the output_prefix."""
    if output_prefix.startswith("~"):
        real_path = os.path.join(
            os.path.expanduser("~"), output_prefix.replace("~/", "")
        )
    else:
        real_path = os.path.abspath(output_prefix)
    return real_path


def info_parser(str_data):
    """Parse SR=10;OSR=8;length=3944 string."""
    pairs = str_data.split(";")
    result_dict = {}
    for pair in pairs:
        key, value = pair.split("=")
        result_dict[key] = int(value) if value.isdigit() else value
    return result_dict


def obtain_polya_surounding_seq(in_file, genome_seq):
    trx_id_to_original_seq = {}

    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    node_pat = re.compile(
        r"\[([^|]+)\|([-+\w:]+)\|([-\w]+)\|([-,\w]+)\|([\s\w]+)@([-\s\w]+)\|\d+]"
    )

    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    with open(in_file, "r") as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            trx_id = row["transcript_id"]
            gene_id = row["gene_id"]
            annotation = row["annotation"]
            TG_list = node_pat.findall(annotation)
            last_TG = TG_list[-1]
            tg_id, chrom_position, annotated_gene, overlapped_gene, _, _ = last_TG
            # the last TG is neo-segment
            if annotated_gene == "NA" and not "both-neo-exon" in annotation:
                # logger.info(f"{tg_id}\t{chrom_position}\n")
                position_dict = parse_locus_string_regex(chrom_position)
                chrom = position_dict["chrom"]
                strand = position_dict["strand"]
                if strand == "+":
                    polya_pos = position_dict["end"]
                else:
                    polya_pos = position_dict["start"]
                original_seq = fetch_seq_from_ref(chrom, polya_pos, strand, genome_seq)
                trx_id_to_original_seq[trx_id] = original_seq
    return trx_id_to_original_seq


def parse_locus_string_regex(locus_string):
    """
    Parses a locus string in the format 'chrom:start-end:strand' using regex
    and returns the chromosome, start, end, and strand as a dictionary.

    Args:
      locus_string: The locus string to parse (e.g., 'chr10:32901389-32958272:-').

    Returns:
      A dictionary with keys 'chrom', 'start', 'end', and 'strand'.
      Returns None if the input string does not match the expected format.
    """
    pattern = r"(\w+):(\d+)-(\d+):([+-]?)"
    match = re.match(pattern, locus_string)

    if match:
        chrom = match.group(1)
        start = int(match.group(2))
        end = int(match.group(3))
        strand = (
            match.group(4) if match.group(4) else None
        )  # Handle cases without explicit strand

        return {"chrom": chrom, "start": start, "end": end, "strand": strand}
    else:
        return None


def fetch_seq_from_ref(chrom, position, strand, genome_seq, window=120):

    if strand == "+":
        seq = genome_seq[chrom][position - window : position + window].seq
    else:
        seq = genome_seq[chrom][
            position - window : position + window
        ].reverse.complement.seq

    return seq


def predict_polya_features(sequences, output_file="test.txt"):
    """
    Predicts PolyaID and PolyaStrength for a list of sequences using
    the PolyaID_PolyaStrength_prediction.py script, using tempfile
    for the input sequences.

    Args:
        sequences: A list of DNA sequences (strings).
        output_file: The name of the output file to write the predictions to.
                     Defaults to "test.txt".

    Returns:
        bool: True if the subprocess executed successfully, False otherwise.
    """
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=".txt"
        ) as tmp_file:
            input_file = tmp_file.name
            for seq in sequences:
                tmp_file.write(f"{seq}\n")

        command = [
            "PolyaID_PolyaStrength_prediction.py",
            "from_file",
            "-i",
            input_file,
            "-f",
            "sequences",
            "-o",
            output_file,
        ]

        process = subprocess.run(command, capture_output=True, text=True, check=True)

        print(f"Polya prediction successful. Results written to: {output_file}")
        if process.stdout:
            print("Standard Output:")
            print(process.stdout)
        if process.stderr:
            print("Standard Error:")
            print(process.stderr)
        return True

    except subprocess.CalledProcessError as e:
        print(f"Error running Polya prediction script:")
        print(f"Command: {e.cmd}")
        print(f"Return Code: {e.returncode}")
        print(f"Standard Output:\n{e.stdout}")
        print(f"Standard Error:\n{e.stderr}")
        return False
    except FileNotFoundError:
        print(f"Error: The script 'PolyaID_PolyaStrength_prediction.py' was not found.")
        return False
    except Exception as e:
        print(f"An unexpected error occurred: {e}")
        return False
    finally:
        # Clean up the temporary input file created by tempfile
        if os.path.exists(input_file):
            os.remove(input_file)


def parse_polya_features(in_file="test.txt"):
    polyaID_classification_list = []
    polyaStrength_score_list = []
    with open(in_file, "r") as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            polyaID_classification = float(row["polyaID_classification"])
            polyaStrength_score = float(row["polyaStrength_score"])
            polyaID_classification_list.append(polyaID_classification)
            polyaStrength_score_list.append(polyaStrength_score)

    file_path = Path(in_file)
    try:
        file_path.unlink(missing_ok=True)
        print(f"File '{file_path}' deleted successfully.")
    except FileNotFoundError:
        print(f"Error: File '{file_path}' not found.")
    except PermissionError:
        print(f"Error: Permission denied to delete '{file_path}'.")
    except OSError as e:
        print(f"Error deleting '{file_path}': {e}")

    return {
        "polyaID": polyaID_classification_list,
        "polyaStrength": polyaStrength_score_list,
    }


def find_rna_motifs(sequence):
    """
    Finds the positions of specified RNA motifs in a 240 nt sequence,
    storing positions in a dictionary of sets to automatically handle duplicates.

    Args:
        sequence: A 240 nt RNA sequence string (case-insensitive, 'T' will be treated as 'U').

    Returns:
        A dictionary containing sets of 0-based starting positions for each motif:
        {
            'AAUAAA': {positions},
            'U_rich': {positions},
            'G_rich': {positions},
            'GU_CU_rich': {positions},
            'UGUA': {positions}
        }
    """
    if len(sequence) != 240:
        print(sequence)
        raise ValueError("Input sequence must be 240 nt long.")

    rna_sequence = sequence.upper().replace("T", "U")
    motifs = {
        "AAUAAA": set(),
        "U_rich": set(),
        "G_rich": set(),
        "GU_CU_rich": set(),
        "UGUA": set(),
    }
    hexamer_length = 6

    # Find AAUAAA motif
    for i in range(len(rna_sequence) - 5):
        if rna_sequence[i : i + 6] == "AAUAAA":
            motifs["AAUAAA"].add(i)

    # Find U-rich elements
    reported_u_rich = set()
    for i in range(len(rna_sequence) - 5):
        hexamer = rna_sequence[i : i + 6]
        if hexamer.startswith("U") and hexamer.count("U") >= 5:
            start = i
            if start not in reported_u_rich:
                motifs["U_rich"].add(start)
                for j in range(start, min(len(rna_sequence), start + hexamer_length)):
                    reported_u_rich.add(j)

    # Find G-rich elements
    reported_g_rich = set()
    for i in range(len(rna_sequence) - 5):
        hexamer = rna_sequence[i : i + 6]
        if hexamer.startswith("G") and hexamer.count("G") >= 5:
            start = i
            if start not in reported_u_rich:
                motifs["G_rich"].add(start)
                for j in range(start, min(len(rna_sequence), start + hexamer_length)):
                    reported_g_rich.add(j)

    # Find GU/CU-rich hexamers
    gu_cu_patterns = ["GUGU", "UGUG", "GUCU", "UGUC", "CUGU", "UCUG"]
    reported_gu_cu = set()
    for i in range(len(rna_sequence) - 3):
        tetramer = rna_sequence[i : i + 4]
        if tetramer in gu_cu_patterns:
            start = max(0, i - 2)
            if start not in reported_gu_cu:
                motifs["GU_CU_rich"].add(start)
                for j in range(start, min(len(rna_sequence), start + hexamer_length)):
                    reported_gu_cu.add(j)

    # Find UGUA motif (hexamers containing UGUA)
    reported_ugua = set()
    for i in range(len(rna_sequence) - 3):
        if rna_sequence[i : i + 4] == "UGUA":
            start = max(0, i - 2)
            if start not in reported_ugua:
                motifs["UGUA"].add(start)
                for j in range(start, min(len(rna_sequence), start + hexamer_length)):
                    reported_ugua.add(j)

    return motifs


def randomize_motif_occurrences(sequence, motif_positions, num_randomizations=100):
    """
    Finds motif occurrences and generates randomized sequences for each occurrence.

    Args:
        sequence: The original RNA sequence string.
        motif_positions: A dictionary where keys are motif names and values are
                         sets of 0-based starting positions.
        num_randomizations: The number of randomized sequences to generate per occurrence.

    """
    randomized_results = {}
    nucleotides = ["A", "T", "C", "G"]
    motif_length = 6  # Assuming all target motifs are treated as hexamers

    for motif, positions in motif_positions.items():
        randomized_results[motif] = []
        sorted_positions = sorted(list(positions))
        for start_pos in sorted_positions:
            randomized_sequences_for_occurrence = []

            original_segment_before = sequence[:start_pos]
            original_segment_after = sequence[start_pos + motif_length :]

            for _ in range(num_randomizations):
                temp_sequence_list = list(sequence)
                for i in range(start_pos, start_pos + motif_length):
                    temp_sequence_list[i] = random.choice(nucleotides)
                # only randomized hexamer not the whole sequence
                randomized_sequence = "".join(temp_sequence_list)

                randomized_sequences_for_occurrence.append(randomized_sequence)

            randomized_results[motif].append(
                {
                    "position": start_pos,
                    "randomized_sequences": randomized_sequences_for_occurrence,
                }
            )

    return randomized_results


def check_all_motifs_zero(motifs):
    """
    Checks if all sets in the input dictionary of motifs are empty.

    Args:
        motifs: A dictionary where keys are motif names and values are sets
                representing the occurrences of those motifs.

    Returns:
        True if all sets in the dictionary are empty, False otherwise.
    """
    return all(len(motif_set) == 0 for motif_set in motifs.values())


def importance_score_calculation(trx_id_to_original_seq, num_randomizations=100):

    importance_score = {}
    for trx_id, original_seq in trx_id_to_original_seq.items():
        importance_score[trx_id] = {}
        logger.info(f"{trx_id=}")

        rand_id = random.getrandbits(42)
        motif_positions = find_rna_motifs(original_seq)
        if not check_all_motifs_zero(motif_positions):
            randomized_results = randomize_motif_occurrences(
                original_seq, motif_positions, num_randomizations
            )

            predict_polya_features(
                [original_seq], output_file=f"{rand_id}.original.txt"
            )
            original_score_dict = parse_polya_features(
                in_file=f"{rand_id}.original.txt"
            )
            polyaID = original_score_dict["polyaID"][0]
            polyaStrength = original_score_dict["polyaStrength"][0]

            for motif, randomized_info in randomized_results.items():
                importance_score[trx_id][motif] = []
                for _item in randomized_info:
                    start_pos = _item["position"]
                    randomized_sequences = _item["randomized_sequences"]
                    predict_polya_features(
                        randomized_sequences,
                        output_file=f"{rand_id}.{motif}.{start_pos}.random.txt",
                    )
                    randomized_score_dict = parse_polya_features(
                        in_file=f"{rand_id}.{motif}.{start_pos}.random.txt"
                    )
                    polyaID_list = randomized_score_dict["polyaID"]
                    polyaStrength_list = randomized_score_dict["polyaStrength"]

                    polyaID_score = np.median(
                        [
                            math.log(polyaID / random_polyaID)
                            for random_polyaID in polyaID_list
                        ]
                    )

                    polyaStrength_score = np.median(
                        [
                            polyaStrength - random_polyaStrength
                            for random_polyaStrength in polyaStrength_list
                        ]
                    )
                    importance_score[trx_id][motif].append(
                        {
                            "position": start_pos,
                            "polyaID": polyaID_score,
                            "polyaStrength": polyaStrength_score,
                        }
                    )
    return importance_score


def aggregate_scores_by_motif_position_to_file(
    importance_score, output_filename="aggregated_scores.csv", window=120
):
    """
    Aggregates 'polyaID' and 'polyaStrength' by motif and position
    across all transaction IDs and writes the output to a CSV file.

    Args:
        importance_score_output: The dictionary output from the
                                   importance_score_calculation function.
        output_filename: The name of the CSV file to write the aggregated data to.
                         Defaults to "aggregated_scores.csv".
    """
    aggregated_scores = {}
    for trx_id, motif_data in importance_score.items():
        for motif, position_data_list in motif_data.items():
            if motif not in aggregated_scores:
                aggregated_scores[motif] = {}
            for item in position_data_list:
                position = item["position"]
                polyaID = item["polyaID"]
                polyaStrength = item["polyaStrength"]

                if position not in aggregated_scores[motif]:
                    aggregated_scores[motif][position] = {
                        "sum_polyaID": 0,
                        "sum_polyaStrength": 0,
                    }
                aggregated_scores[motif][position]["sum_polyaID"] += polyaID
                aggregated_scores[motif][position]["sum_polyaStrength"] += polyaStrength

    with open(output_filename, "w", newline="") as csvfile:
        writer = csv.writer(csvfile, delimiter="\t")
        writer.writerow(
            ["motif", "position", "sum_polyaID", "sum_polyaStrength"]
        )  # Write header row

        for motif, position_data in aggregated_scores.items():
            for position, scores in position_data.items():
                writer.writerow(
                    [
                        motif,
                        position - window,
                        f"{scores['sum_polyaID']:.4f}",
                        f"{scores['sum_polyaStrength']:.4f}",
                    ]
                )

    print(f"Aggregated importance score written to '{output_filename}'")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="input",
        help="Input annotated text file",
        required=True,
    )

    parser.add_argument(
        "--fasta",
        action="store",
        dest="fasta",
        help="reference FASTA file",
        default="/projects/b1171/twp7981/database/genome/hg38.fa",
    )

    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output file.",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_file = args.input
    fasta = args.fasta
    out_file = args.output

    genome_seq = Fasta(fasta, sequence_always_upper=True)

    trx_id_to_original_seq = obtain_polya_surounding_seq(in_file, genome_seq)

    importance_score = importance_score_calculation(
        trx_id_to_original_seq, num_randomizations=100
    )
    print(importance_score)

    aggregate_scores_by_motif_position_to_file(importance_score, out_file)
