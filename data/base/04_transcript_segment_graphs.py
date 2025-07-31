#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import argparse
import tempfile
import re
from collections import defaultdict
import HTSeq
from pathlib import Path
import json
from loguru import logger
import csv
import os


def info_parser(str_data):
    """Parse SR=10;OSR=8;length=3944 string."""
    pairs = str_data.split(";")
    result_dict = {}
    for pair in pairs:
        key, value = pair.split("=")
        result_dict[key] = int(value) if value.isdigit() else value
    return result_dict


def transcripts_annotation_parser_hop_counter(
    in_file,
):

    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    node_pat = re.compile(
        r"\[([^|]+)\|([-+\w:]+)\|([-\w]+)\|([-,\w]+)\|([\s\w]+)@([-\s\w]+)\|\d+]"
    )
    # link type, hop type
    edge_pat = re.compile(r"___(\D+)\|([^:]+)___")

    gene_id_to_tg_pair_to_link_dict = {}

    with open(in_file) as in_f:
        reader = csv.DictReader(in_f, delimiter="\t")
        # transcript_id»■■gene_id»annotation»■transcript_group»■■■info
        for row in reader:
            trx_id = row["transcript_id"]
            gene_id = row["gene_id"]
            annotation = row["annotation"]
            add_info = row["info"]

            info_dict = info_parser(add_info)
            _link_list = edge_pat.findall(annotation)

            _tg_list = node_pat.findall(annotation)

            # Transcript segment ID list
            tg_list = [x[0] for x in _tg_list]
            # Link info list
            link_list = [f"{x[0]}|{x[1]}" for x in _link_list]
            # hop_num = len(hop_list)

            # transcript segment pair => link type
            # {'363-367': 'ICTL|3prime-neo-exon', '367-368': 'ICRL|both-neo-exon'}
            tg_pair_dict = create_node_edge_dict(tg_list, link_list)
            if gene_id not in gene_id_to_tg_pair_to_link_dict:
                gene_id_to_tg_pair_to_link_dict[gene_id] = tg_pair_dict
            else:
                gene_id_to_tg_pair_to_link_dict[gene_id].update(tg_pair_dict)

    return gene_id_to_tg_pair_to_link_dict


def extract_id_and_id_pairs(tg_pair_dict):
    """Extract TGs and TG pairs."""
    selected_tg_ids = set()
    selected_tg_id_pairs = set()
    for tg_pair in tg_pair_dict:
        tg_id1, tg_id2 = tg_pair.split("-")
        selected_tg_ids.add(tg_id1)
        selected_tg_ids.add(tg_id2)
        selected_tg_id_pairs.add(tg_pair)

    return selected_tg_ids, selected_tg_id_pairs


def create_node_edge_dict(node_list, edge_list):
    """
    Creates a dictionary with node pairs as keys and edges as values.

    Args:
        node_list: A list of nodes.
        edge_list: A list of edges.

    Returns:
        A dictionary with node pairs as keys and edges as values.
    """
    if len(node_list) - 1 != len(edge_list):
        raise ValueError(
            "The number of edges must be one less than the number of nodes."
        )

    result_dict = {}
    for i in range(len(node_list) - 1):
        key = f"{node_list[i]}-{node_list[i + 1]}"
        result_dict[key] = edge_list[i]

    return result_dict


def selection_work(input_folder, output_folder, gene_id_to_tg_pair_to_link_dict):

    input_folder_path = Path(input_folder)

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
    # ex, LNCaP_1236_cy.json
    for json_file in input_folder_path.glob("*.json"):
        with open(json_file, "r") as f:
            input_data = json.load(f)

        cell_line, cluster_id, _cy = json_file.stem.split("_")

        logger.warning(f"{cluster_id=}, {cell_line=}")
        if cluster_id in gene_id_to_tg_pair_to_link_dict:
            selected_tg_ids, selected_tg_id_pairs = extract_id_and_id_pairs(
                gene_id_to_tg_pair_to_link_dict[cluster_id]
            )
            logger.info(f"{selected_tg_ids=}, {selected_tg_id_pairs=}")
            filtered_data = filter_network_by_trace_ids(
                input_data, selected_tg_ids, selected_tg_id_pairs
            )
            # logger.warning(f"{filtered_data=}")
            with open(f"{output_folder}/{cell_line}_{cluster_id}.json", "w") as out_f:
                json.dump(filtered_data, out_f, indent=2)


def filter_network_by_trace_ids(original_data, selected_tg_ids, selected_tg_id_pairs):
    """Filter JSON file by TG ids and TG id pairs."""

    # barcode version resulting JSON is a little bit different.
    # No 'node_id', 'id' is used. # TYW
    ########################################################################
    # node_id is tg_id
    # Filter nodes
    filtered_nodes = [
        node
        for node in original_data["elements"]["nodes"]
        if node["data"]["node_id"] in selected_tg_ids
    ]

    # mapping node id (as edge id in JSON) to TG_id
    node_mapping = {
        node["data"]["id"]: node["data"]["node_id"]
        for node in original_data["elements"]["nodes"]
    }

    # "id": "chr5_150357689_150388172_H_537",
    # Filter edges
    filtered_edges = []
    for edge in original_data["elements"]["edges"]:
        # id
        source_id = edge["data"]["source"]
        target_id = edge["data"]["target"]
        source_tg_id = node_mapping.get(source_id, None)
        target_tg_id = node_mapping.get(target_id, None)
        # logger.info(f"{source_tg_id=}, {target_tg_id=}")
        if (
            source_tg_id
            and target_tg_id
            and f"{source_tg_id}-{target_tg_id}" in selected_tg_id_pairs
        ):
            filtered_edges.append(edge)

    # Create new filtered dataset
    filtered_data = {
        "data": [],
        "directed": True,
        "multigraph": True,
        "elements": {"nodes": filtered_nodes, "edges": filtered_edges},
    }

    return filtered_data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Extract TSG graph by segments in annotation file"
    )

    parser.add_argument(
        "-i", "--input", action="store", dest="input", help="Input folder of JSON files"
    )
    parser.add_argument(
        "-a",
        "--anno",
        action="store",
        dest="anno",
        help="Input annotation file",
        required=True,
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output folder",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_anno = args.anno
    input_folder = args.input
    output_folder = args.output

    gene_id_to_tg_pair_to_link_dict = transcripts_annotation_parser_hop_counter(in_anno)
    print(gene_id_to_tg_pair_to_link_dict)

    selection_work(input_folder, output_folder, gene_id_to_tg_pair_to_link_dict)
