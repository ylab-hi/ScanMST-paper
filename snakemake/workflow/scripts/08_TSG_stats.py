#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import re
import os
import argparse
import csv
import pandas as pd
from collections import defaultdict
import json
from loguru import logger
from pathlib import Path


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


def obtain_TSG_stats(in_file):

    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    # FIX(prostate): robust node regex; 7th group = trailing number.
    node_pat = re.compile(
        r"\[([^|\]]+)\|([^|\]]+)\|([^|\]]*)\|([^|\]]*)\|([^@|\]]+)@([^|\]]+)\|(\d+)\]"
    )

    # link type, hop type
    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    gene_id_to_path_number = defaultdict(int)
    gene_id_to_nodes = defaultdict(set)

    # FIX(prostate): removed the try/except that printed the error and returned
    # None (main() then crashed with an unrelated TypeError).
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
                for tg in TG_list:
                    tg_id = tg[0]
                    gene_id_to_nodes[gene_id].add(tg_id)

                edge_list = edge_pat.findall(annotation)
                gene_id_to_path_number[gene_id] += 1
                path_length = len(edge_list)

        for gene_id in gene_id_to_path_number:
            node_num = len(gene_id_to_nodes[gene_id])
            path_number = gene_id_to_path_number[gene_id]
            data.append(
                {
                    "gene_id": gene_id,
                    "node_num": node_num,
                    "path_number": path_number,
                }
            )

        # output_df = pd.DataFrame(data)
        # output_df.to_csv(out_file, sep="\t", index=False)
        return data


def json_parser(json_file):

    # FIX(prostate): gene_id via regex (sample names may contain '_').
    m = re.search(r"(TSG\d+)", Path(json_file).stem)
    if not m:
        raise ValueError(f"Cannot parse TSG id from {json_file}")
    gene_id = m.group(1)

    with open(json_file, "r") as f:
        graph_data = json.load(f)

    # Extract nodes and edges
    nodes = graph_data["elements"]["nodes"]
    edges = graph_data["elements"]["edges"]

    logger.info(f"Total edges: {len(edges)}")
    graph_size = len(edges)

    return gene_id, graph_size


def process_json_folder(folder_path) -> dict:
    graph_size_dict = {}
    folder = Path(folder_path)

    # FIX(prostate): raise instead of returning None.
    if not folder.is_dir():
        raise NotADirectoryError(f"{folder_path} is not a valid directory.")

    for file_path in sorted(folder.glob("*.json")):
        gene_id, graph_size = json_parser(str(file_path))
        graph_size_dict[gene_id] = graph_size
    return graph_size_dict


def main(in_anno_file, folder_path, out_file):
    data = []
    data_list = obtain_TSG_stats(in_anno_file)
    graph_size_dict = process_json_folder(folder_path)
    for data_dict in data_list:
        gene_id = data_dict["gene_id"]
        # FIX(prostate): a TSG without a filtered graph used to be dropped
        # silently; step 04 guarantees one per annotated TSG.
        if gene_id not in graph_size_dict:
            raise KeyError(f"No filtered graph JSON for {gene_id} in {folder_path}")
        graph_size = graph_size_dict[gene_id]
        data_dict.update({"graph_size": graph_size})
        data.append(data_dict)

    # FIX(prostate): keep the header when there are no rows.
    output_df = pd.DataFrame(
        data, columns=["gene_id", "node_num", "path_number", "graph_size"]
    )
    output_df.to_csv(out_file, sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Obtain TSG stats (graph size).")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="input",
        help="Input annotated text file",
        required=True,
    )
    parser.add_argument(
        "-j",
        "--json",
        action="store",
        dest="json_folder",
        help="folder of JSON files",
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

    in_anno_file = args.input
    folder_path = args.json_folder
    out_file = args.output

    main(in_anno_file, folder_path, out_file)
