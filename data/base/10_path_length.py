#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import re
import os
import argparse
import csv
import pandas as pd
from collections import defaultdict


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


def obtain_path_length(in_file, out_file):
    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    node_pat = re.compile(
        r"\[([^|]+)\|([-+\w:]+)\|([-\w]+)\|([-,\w]+)\|([\s\w]+)@([-\s\w]+)\|\d+]"
    )

    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    try:
        data = []
        with open(in_file, "r") as csvfile:
            reader = csv.DictReader(csvfile, delimiter="\t")
            for row in reader:
                trx_id = row["transcript_id"]
                gene_id = row["gene_id"]
                annotation = row["annotation"]
                TG_list = node_pat.findall(annotation)
                edge_list = edge_pat.findall(annotation)
                path_length = len(edge_list)

                data.append(
                    {
                        "trx_id": trx_id,
                        "path_length": path_length,
                    }
                )

        output_df = pd.DataFrame(data)
        output_df.to_csv(out_file, sep="\t", index=False)

    except FileNotFoundError:
        print(f"Error: Input file '{in_file}' not found.")
    except ValueError as e:
        print(f"Error: {e}")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Path length Calculation")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="input",
        help="Input annotated text file",
        required=True,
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
    out_file = args.output

    obtain_path_length(in_file, out_file)
