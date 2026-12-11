#!/usr/bin/env python3
"""Per gene: number of TSGs and MSTs (transcripts) the gene takes part in."""
import argparse
import re
import sys
from collections import defaultdict

NODE_PAT = re.compile(r"\[([^|\]]+)\|([^|\]]+)\|([^|\]]*)\|([^|\]]*)\|([^@|\]]+)@([^|\]]+)\|(\d+)\]")


def split_genes(name, known):
    parts = name.split("_")
    out, i = [], 0
    while i < len(parts):
        for j in range(len(parts), i, -1):
            cand = "_".join(parts[i:j])
            if cand in known or j == i + 1:
                out.append(cand)
                i = j
                break
    return out


def load_gene_ids(path):
    with open(path) as f:
        return {line.strip() for line in f if line.strip()}


def analyze_file(input_file, known):
    gene_tsgs = defaultdict(set)
    gene_msts = defaultdict(set)
    with open(input_file) as f:
        f.readline()
        for line_num, line in enumerate(f, start=2):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            tx_id, tsg_id, annotation = parts[0], parts[1], parts[2]
            nodes = NODE_PAT.findall(annotation)
            if len(nodes) != annotation.count("["):
                raise ValueError(f"{input_file}:{line_num}: could not parse all segments of {tx_id}")
            gene_names = set()
            for node in nodes:
                raw = node[2]
                if raw == "NA":
                    continue
                gene_names.update(split_genes(raw, known) if "_" in raw and raw not in known else [raw])
            for gene in gene_names:
                gene_tsgs[gene].add(tsg_id)
                gene_msts[gene].add(tx_id)
    return [(g, len(gene_tsgs[g]), len(gene_msts[g]), ",".join(sorted(gene_tsgs[g])))
            for g in sorted(gene_tsgs)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="transcripts_annotation/<sample>.txt")
    ap.add_argument("-g", "--gene-ids", required=True, help="reference gene_id list (one per line)")
    ap.add_argument("-o", "--output", required=True, help="<sample>_gene_mst_tsg_counts.csv")
    a = ap.parse_args()
    results = analyze_file(a.input, load_gene_ids(a.gene_ids))
    with open(a.output, "w") as out:
        out.write("gene,tsg_count,mst_count,tsg_ids\n")
        for gene, tsg_count, mst_count, tsg_ids in results:
            out.write(f"{gene},{tsg_count},{mst_count},\"{tsg_ids}\"\n")
    summary = defaultdict(list)
    for _, tsg_count, mst_count, _ in results:
        summary[tsg_count].append(mst_count)
    for tsg_count in sorted(summary):
        c = summary[tsg_count]
        sys.stderr.write(f"genes in {tsg_count} TSG(s): {len(c)}; MSTs {sum(c)}; mean {sum(c) / len(c):.2f}\n")


if __name__ == "__main__":
    main()
