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
    # FIX(prostate): robust node regex (gene symbols with '.', '/', etc. no
    # longer make a node silently fail to match); 7th group = trailing number.
    node_pat = re.compile(
        r"\[([^|\]]+)\|([^|\]]+)\|([^|\]]*)\|([^|\]]*)\|([^@|\]]+)@([^|\]]+)\|(\d+)\]"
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
            # FIX(prostate): removed unused info_parser() call (it crashed on
            # 'NA' info or values containing '=').
            _link_list = edge_pat.findall(annotation)

            _tg_list = node_pat.findall(annotation)
            # FIX(prostate): every '[...]' node must be parsed.
            if len(_tg_list) != annotation.count("["):
                raise ValueError(
                    f"{trx_id}: parsed {len(_tg_list)} nodes but annotation has "
                    f"{annotation.count('[')}: {annotation[:300]}"
                )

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
    """Creates a dictionary with node pairs as keys and edges as values."""
    if len(node_list) - 1 != len(edge_list):
        raise ValueError(
            "The number of edges must be one less than the number of nodes."
        )

    result_dict = {}
    for i in range(len(node_list) - 1):
        key = f"{node_list[i]}-{node_list[i + 1]}"
        result_dict[key] = edge_list[i]

    return result_dict


# FIX(prostate): parse '<sample>_<TSG id>[_cy].json' with a regex instead of
# split("_") unpacking (sample names containing '_' broke it).
JSON_NAME_PAT = re.compile(r"^(?P<sample>.+)_(?P<gene_id>TSG\d+)(?:_cy)?$")


def parse_json_name(json_file):
    m = JSON_NAME_PAT.match(Path(json_file).stem)
    if not m:
        raise ValueError(f"Unexpected graph JSON file name: {json_file}")
    return m.group("sample"), m.group("gene_id")


def selection_work(input_folder, output_folder, gene_id_to_tg_pair_to_link_dict):

    input_folder_path = Path(input_folder)
    # FIX(prostate): fail loudly on a missing/empty graph folder instead of
    # silently producing an empty output folder.
    if not input_folder_path.is_dir():
        raise FileNotFoundError(f"Graph folder not found: {input_folder}")
    json_files = sorted(input_folder_path.glob("*_cy.json"))
    if not json_files:
        raise FileNotFoundError(f"No *_cy.json files in {input_folder}")

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    # FIX(prostate): every annotated TSG must have a graph JSON.
    found_gene_ids = {parse_json_name(f)[1] for f in json_files}
    missing = sorted(set(gene_id_to_tg_pair_to_link_dict) - found_gene_ids)
    if missing:
        raise ValueError(
            f"{len(missing)} annotated TSG(s) have no graph JSON in "
            f"{input_folder}: {missing[:10]}"
        )

    # ex, LNCaP_TSG0000000001_cy.json
    for json_file in json_files:
        cell_line, cluster_id = parse_json_name(json_file)
        if cluster_id not in gene_id_to_tg_pair_to_link_dict:
            continue
        with open(json_file, "r") as f:
            input_data = json.load(f)

        selected_tg_ids, selected_tg_id_pairs = extract_id_and_id_pairs(
            gene_id_to_tg_pair_to_link_dict[cluster_id]
        )
        filtered_data = filter_network_by_trace_ids(
            input_data, selected_tg_ids, selected_tg_id_pairs
        )

        # FIX(prostate): every annotated segment and segment pair must be in
        # the graph (stale/renumbered graphs used to give silent empty JSONs).
        kept_nodes = {n["data"]["id"] for n in filtered_data["elements"]["nodes"]}
        kept_pairs = {
            f"{e['data']['source']}-{e['data']['target']}"
            for e in filtered_data["elements"]["edges"]
        }
        miss_nodes = selected_tg_ids - kept_nodes
        miss_pairs = selected_tg_id_pairs - kept_pairs
        if miss_nodes or miss_pairs:
            raise ValueError(
                f"{json_file}: annotation segments/pairs missing from graph: "
                f"nodes={sorted(miss_nodes)[:10]} pairs={sorted(miss_pairs)[:10]}"
            )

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
        if node["data"]["id"] in selected_tg_ids
    ]

    # mapping node id (as edge id in JSON) to TG_id
    node_mapping = {
        node["data"]["id"]: node["data"]["id"]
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
        "-i", "--input", action="store", dest="input", help="Input folder of JSON files",
        required=True,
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
        required=True,
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_anno = args.anno
    input_folder = args.input
    output_folder = args.output

    gene_id_to_tg_pair_to_link_dict = transcripts_annotation_parser_hop_counter(in_anno)
    # FIX(prostate): no longer print the whole dict (huge logs).
    logger.info(f"{len(gene_id_to_tg_pair_to_link_dict)} TSGs in {in_anno}")

    selection_work(input_folder, output_folder, gene_id_to_tg_pair_to_link_dict)
