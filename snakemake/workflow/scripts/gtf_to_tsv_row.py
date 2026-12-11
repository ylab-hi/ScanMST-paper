#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Flatten scanmst transcript(s) into one TSV row each."""
import argparse
import csv
import os
import re
import sys
from collections import OrderedDict, defaultdict

# FIX(prostate): removed the hard-coded figure2 BASE path and TCOF1 defaults; every
# input/output is now a required argument (a missing argument used to silently read
# or overwrite figure2 files).

ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')
BLOCK_RE = re.compile(r"\[([^\]]*)\]")
BRIDGE_RE = re.compile(r"___(.*?)___")


def parse_attrs(field):
    return dict(ATTR_RE.findall(field))


def parse_gtf(path):
    """Return ordered segments, gene_id, and insertions (by preceding segment) per transcript."""
    trx_segs = OrderedDict()          # trx_id -> [segment_id, ...] (file order, unique)
    seen = defaultdict(set)           # trx_id -> set(segment_id)
    trx_gene = {}                     # trx_id -> gene_id
    trx_ins = defaultdict(list)       # trx_id -> [(preceding_segment_id, sequence), ...]
    last_seg = {}                     # trx_id -> last exon's segment_id

    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            ftype = f[2]
            attrs = parse_attrs(f[8])
            trx = attrs.get("transcript_id")
            if trx is None:
                continue
            if ftype == "transcript":
                trx_segs.setdefault(trx, [])
                if "gene_id" in attrs:
                    trx_gene[trx] = attrs["gene_id"]
            elif ftype == "exon":
                sid = attrs.get("segment_id")
                trx_gene.setdefault(trx, attrs.get("gene_id", ""))
                lst = trx_segs.setdefault(trx, [])
                if sid not in seen[trx]:
                    lst.append(sid)
                    seen[trx].add(sid)
                last_seg[trx] = sid
            elif ftype == "insertion":
                trx_ins[trx].append((last_seg.get(trx), attrs.get("sequence", "")))
    return trx_segs, trx_gene, trx_ins


def parse_annotation(path, wanted=None):
    """trx_id -> (seg_ids, link_types, {(seg_a, seg_b): link_type}, {TSR, JSR})."""
    result = {}
    with open(path) as fh:
        fh.readline()  # header
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            trx = f[0]
            if wanted is not None and trx not in wanted:
                continue
            annot = f[2]
            info = f[4] if len(f) > 4 else ""
            meta = {}
            for key in ("TSR", "JSR"):
                m = re.search(rf"(?:^|;){key}=([^;]*)", info)
                meta[key] = m.group(1) if m else ""
            seg_ids = [b.split("|", 1)[0] for b in BLOCK_RE.findall(annot)]
            links = [b.split("|", 1)[0] for b in BRIDGE_RE.findall(annot)]
            pair = {}
            for i, lt in enumerate(links):
                if i + 1 < len(seg_ids):
                    pair[(seg_ids[i], seg_ids[i + 1])] = lt
            result[trx] = (seg_ids, links, pair, meta)
    return result


def parse_cell_segments(path):
    """Per-cell transcript_segments/<CELL>.txt: segment_id -> unique_id (no header)."""
    uid = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            uid[f[2]] = f[0]
    return uid


def parse_segments(path):
    """segment_id -> {...}, plus the same records keyed by unique_id."""
    seg = {}
    by_uid = {}
    with open(path) as fh:
        fh.readline()  # header
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            unique_id, tg_id = f[0], f[2]
            associated_gene, group, supergroup = f[6], f[9], f[10]
            chrom = strand = exons_str = None
            for part in unique_id.split(";"):
                if part.startswith("chrom:"):
                    chrom = part[len("chrom:"):]
                elif part.startswith("strand:"):
                    strand = part[len("strand:"):]
                elif part.startswith("exons:"):
                    exons_str = part[len("exons:"):]
            starts, ends = [], []
            for e in exons_str.split(","):
                s, en = e.split("-")
                starts.append(int(s))
                ends.append(int(en))
            span = f"{min(starts)}-{max(ends)}"
            gene = "NA" if associated_gene.startswith("novel") else associated_gene
            rec = dict(
                chrom=chrom, strand=strand, exons=exons_str, span=span,
                gene=gene, group=group, supergroup=supergroup,
            )
            seg[tg_id] = rec
            by_uid[unique_id] = rec
    return seg, by_uid


def build_row(trx, gene_id, ordered_segs, insertions, seg_dict, ann,
              seg_by_uid=None, cell_uid=None):
    cells = {"transcript_id": trx, "gene_id": gene_id}
    meta = ann[3] if ann is not None else {}
    cells["TSR"] = meta.get("TSR", "")
    cells["JSR"] = meta.get("JSR", "")
    ins_by_prev = {prev: seq for prev, seq in insertions}
    n = len(ordered_segs)

    for i, sid in enumerate(ordered_segs, start=1):
        info = seg_dict.get(sid)
        if info is None and cell_uid and seg_by_uid:
            info = seg_by_uid.get(cell_uid.get(sid))
        if info is None:
            sys.stderr.write(f"WARN: segment {sid} (trx {trx}) missing from segments file\n")
            cells[f"seg{i}"] = "NA"
            cells[f"seg{i}_exons"] = ""
            continue
        cells[f"seg{i}"] = "|".join(
            [info["chrom"], info["strand"], info["span"], info["gene"],
             info["group"], info["supergroup"]]
        )
        cells[f"seg{i}_exons"] = info["exons"]

    for i in range(n - 1):
        a, b = ordered_segs[i], ordered_segs[i + 1]
        lt = ""
        if ann is not None:
            _, links, pair, _meta = ann
            lt = pair.get((a, b))
            if lt is None:
                lt = links[i] if i < len(links) else ""
        if a in ins_by_prev:
            seq = ins_by_prev[a]
            lt = f"{lt}|INS={seq}" if lt else f"INS={seq}"
        cells[f"link{i + 1}"] = lt

    return cells, n


def columns(max_n):
    cols = ["transcript_id", "gene_id", "TSR", "JSR"]
    for i in range(1, max_n + 1):
        cols.append(f"seg{i}")
        cols.append(f"seg{i}_exons")
        if i < max_n:
            cols.append(f"link{i}")
    return cols


def main():
    p = argparse.ArgumentParser(description="Flatten scanmst transcript(s) into one TSV row each.")
    p.add_argument("--gtf", required=True, help="scanmst GTF file")
    p.add_argument("--annotation-file", required=True, help="transcripts_annotation/*.txt")
    p.add_argument("--segments-file", required=True, help="combined_TGs.final.txt")
    p.add_argument("--cell-segments-file", required=True,
                   help="transcript_segments/<CELL>.txt giving segment_id -> unique_id, used "
                        "to resolve segments whose per-cell id was re-keyed in combined_TGs")
    p.add_argument("--trx", default="ALL",
                   help="transcript_id(s) to emit: one id, a comma-separated list "
                        "(order preserved), or ALL for every transcript in the GTF")
    p.add_argument("-o", "--output", required=True, help="output TSV path")
    args = p.parse_args()

    trx_segs, trx_gene, trx_ins = parse_gtf(args.gtf)

    if args.trx and args.trx != "ALL":
        wanted = [t.strip() for t in args.trx.split(",") if t.strip()]
        missing = [t for t in wanted if t not in trx_segs]
        if missing:
            sys.exit(f"ERROR: transcript(s) not found in {args.gtf}: {', '.join(missing)}")
        trx_list = wanted  # preserve requested order
    else:
        trx_list = [t for t in trx_segs if trx_segs[t]]

    ann = parse_annotation(args.annotation_file, wanted=set(trx_list))
    seg_dict, seg_by_uid = parse_segments(args.segments_file)

    cell_uid = parse_cell_segments(args.cell_segments_file)

    rows, max_n = [], 0
    for trx in trx_list:
        ordered = trx_segs[trx]
        if not ordered:
            continue
        cells, n = build_row(trx, trx_gene.get(trx, ""), ordered,
                              trx_ins.get(trx, []), seg_dict, ann.get(trx),
                              seg_by_uid=seg_by_uid, cell_uid=cell_uid)
        rows.append(cells)
        max_n = max(max_n, n)

    cols = columns(max_n)
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])

    sys.stderr.write(f"Wrote {len(rows)} row(s), {len(cols)} columns -> {args.output}\n")


if __name__ == "__main__":
    main()
