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
    # FIX(prostate): robust node regex; 7th group = trailing number.
    node_pat = re.compile(
        r"\[([^|\]]+)\|([^|\]]+)\|([^|\]]*)\|([^|\]]*)\|([^@|\]]+)@([^|\]]+)\|(\d+)\]"
    )

    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    # FIX(prostate): removed the try/except that printed the error and exited 0
    # without writing the output.
    if True:
        data = []
        with open(in_file, "r") as csvfile:
            reader = csv.DictReader(csvfile, delimiter="\t")
            for row in reader:
                trx_id = row["transcript_id"]
                gene_id = row["gene_id"]
                annotation = row["annotation"]
                TG_list = node_pat.findall(annotation)
                # FIX(prostate): every '[...]' node must be parsed.
                if len(TG_list) != annotation.count("["):
                    raise ValueError(
                        f"{trx_id}: parsed {len(TG_list)} nodes but annotation has "
                        f"{annotation.count('[')}: {annotation[:300]}"
                    )
                edge_list = edge_pat.findall(annotation)
                path_length = len(edge_list)

                data.append(
                    {
                        "trx_id": trx_id,
                        "path_length": path_length,
                    }
                )

        # FIX(prostate): keep the header when there are no rows.
        output_df = pd.DataFrame(data, columns=["trx_id", "path_length"])
        output_df.to_csv(out_file, sep="\t", index=False)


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
        required=True,
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_file = args.input
    out_file = args.output

    obtain_path_length(in_file, out_file)
