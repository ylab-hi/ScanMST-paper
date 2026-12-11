#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import argparse
from loguru import logger
import json
import networkx as nx
import re
import csv
import pandas as pd
from collections import defaultdict


def tsg_classifer(in_json_file, weight_threshold=1):
    with open(in_json_file, "r") as f:
        graph_data = json.load(f)

    # Extract nodes and edges
    nodes = graph_data["elements"]["nodes"]
    edges = graph_data["elements"]["edges"]

    logger.info(f"Total edges: {len(edges)}")

    # Create directed and undirected graphs using NetworkX
    G = nx.DiGraph()

    # Add edges with attributes
    for edge in edges:
        source = edge["data"]["source"]
        target = edge["data"]["target"]
        weight = edge["data"]["weight"]
        if weight >= weight_threshold:
            G.add_edge(source, target, **edge["data"])

    # Add nodes with attributes
    for node in nodes:
        node_id = node["data"]["id"]
        if G.has_node(node_id):
            G.add_node(node_id, **node["data"])

    # First find the largest weakly connected component
    largest_cc = max(nx.weakly_connected_components(G), key=len)

    # Create a new directed graph from the largest component
    largest_cc_graph = G.subgraph(largest_cc).copy()


def analyze_cluster_classification(in_file, target_gene_id=None):
    """Analyze gene data to find one-to-many and many-to-one relationships between source and sink nodes."""
    # Regex patterns to extract nodes and edges
    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    # FIX(prostate): robust node regex; 7th group = trailing number.
    node_pat = re.compile(
        r"\[([^|\]]+)\|([^|\]]+)\|([^|\]]*)\|([^|\]]*)\|([^@|\]]+)@([^|\]]+)\|(\d+)\]"
    )

    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    # Data structures to store relationships
    source_to_sinks = defaultdict(lambda: defaultdict(set))
    sink_to_sources = defaultdict(lambda: defaultdict(set))
    source_sink_data = defaultdict(lambda: defaultdict(list))
    gene_data = defaultdict(list)

    # Temporary storage to check path lengths before final assignment
    gene_path_lengths = defaultdict(list)
    gene_source_sink_info = defaultdict(list)

    with open(in_file, "r") as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            trx_id = row["transcript_id"]
            gene_id = row["gene_id"]

            # Skip if not our target gene (if specified)
            if target_gene_id and gene_id != target_gene_id:
                continue

            annotation = row["annotation"]
            TG_list = node_pat.findall(annotation)
            # FIX(prostate): every '[...]' node must be parsed (a miss silently
            # changed source/sink ids).
            if len(TG_list) != annotation.count("["):
                raise ValueError(
                    f"{trx_id}: parsed {len(TG_list)} nodes but annotation has "
                    f"{annotation.count('[')}: {annotation[:300]}"
                )
            edge_list = edge_pat.findall(annotation)
            path_length = len(edge_list)

            tg_ids = [i[0] for i in TG_list]
            source_id = tg_ids[0]
            sink_id = tg_ids[-1]

            # Store path length for this gene_id
            gene_path_lengths[gene_id].append(path_length)

            # Store source-sink info temporarily
            gene_source_sink_info[gene_id].append(
                {
                    "trx_id": trx_id,
                    "source_id": source_id,
                    "sink_id": sink_id,
                    "path_length": path_length,
                }
            )

            # Store the entry data
            gene_data[gene_id].append(
                {
                    "trx_id": trx_id,
                    "source_id": source_id,
                    "sink_id": sink_id,
                    "path_length": path_length,
                    "nodes": TG_list,
                }
            )

    # Now process the collected data based on path_length criteria
    for gene_id, info_list in gene_source_sink_info.items():
        # Check if all path lengths for this gene are 1
        all_path_length_one = all(item["path_length"] == 1 for item in info_list)

        for item in info_list:
            source_id = item["source_id"]
            sink_id = item["sink_id"]
            pair_key = f"{source_id}_{sink_id}"

            if all_path_length_one:
                # If all path lengths are 1, store in source_to_sinks and sink_to_sources
                source_to_sinks[gene_id][source_id].add(sink_id)
                sink_to_sources[gene_id][sink_id].add(source_id)
            else:
                # Otherwise, store in source_sink_data
                source_sink_data[gene_id][pair_key].append(
                    {
                        "trx_id": item["trx_id"],
                        "path_length": item["path_length"],
                    }
                )

    # Find relationship types for each gene_id in source_to_sinks
    gene_relationship_types = {}
    for gene_id in source_to_sinks:
        # Count unique sources and sinks for this gene
        unique_sources = set()
        for source_id in source_to_sinks[gene_id]:
            unique_sources.add(source_id)

        unique_sinks = set()
        for source_id, sinks in source_to_sinks[gene_id].items():
            unique_sinks.update(sinks)

        # Determine relationship type
        if len(unique_sources) == 1 and len(unique_sinks) > 1:
            gene_relationship_types[gene_id] = "fan-out"
        elif len(unique_sources) > 1 and len(unique_sinks) == 1:
            gene_relationship_types[gene_id] = "fan-in"
        elif len(unique_sources) > 1 and len(unique_sinks) > 1:
            gene_relationship_types[gene_id] = "bipartite"
        else:
            gene_relationship_types[gene_id] = "simple"  # one-to-one

    ############################################################################
    for gene_id, pairs_dict in source_sink_data.items():
        has_hetero = False
        has_homo = False
        all_unique = True

        for pair_key, entries in pairs_dict.items():
            # Get all path lengths for this pair
            path_lengths = [entry["path_length"] for entry in entries]

            # Check if there are multiple different path lengths (hetero)
            if len(set(path_lengths)) > 1:
                has_hetero = True
                all_unique = False

            # Check if there are multiple entries with the same path length (homo)
            path_length_counts = defaultdict(int)
            for length in path_lengths:
                path_length_counts[length] += 1

            if any(count > 1 for count in path_length_counts.values()):
                has_homo = True
                all_unique = False

        # Determine the relationship type
        if has_hetero:
            gene_relationship_types[gene_id] = "hetero"
        elif has_homo:
            gene_relationship_types[gene_id] = "homo"
        elif all_unique:
            gene_relationship_types[gene_id] = "unique"
        else:
            # This should not happen given the logic, but added as a safeguard
            gene_relationship_types[gene_id] = "unknown"

    return gene_relationship_types


def output_file(gene_relationship_types, out_file):
    relationship_data = [
        {"gene_id": gene_id, "type": rel_type}
        for gene_id, rel_type in gene_relationship_types.items()
    ]

    # FIX(prostate): keep the header when there are no rows.
    df = pd.DataFrame(relationship_data, columns=["gene_id", "type"])
    df.to_csv(out_file, index=False, sep="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="TSG classification based on paths")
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

    gene_id_category = analyze_cluster_classification(in_file)

    output_file(gene_id_category, out_file)
