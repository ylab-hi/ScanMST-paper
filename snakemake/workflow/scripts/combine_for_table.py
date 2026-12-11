#!/usr/bin/env python
"""Combine per-sample for_table/<sample>.tsv into one table with a leading `sample` column."""
import argparse
import csv
import re
import sys

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-i", "--inputs", nargs="+", required=True, help="per-sample TSVs, in output order")
ap.add_argument("-l", "--labels", nargs="+", required=True, help="sample label for each input")
ap.add_argument("-o", "--output", required=True)
a = ap.parse_args()
if len(a.inputs) != len(a.labels):
    raise SystemExit("--inputs and --labels must have the same length")

rows, max_n = [], 0
for path, label in zip(a.inputs, a.labels):
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        segs = [int(m.group(1)) for c in r.fieldnames for m in [re.fullmatch(r"seg(\d+)", c)] if m]
        max_n = max([max_n] + segs)
        for d in r:
            if not (d.get("transcript_id") or "").strip():
                continue
            d["sample"] = label
            rows.append(d)

cols = ["sample", "transcript_id", "gene_id", "TSR", "JSR"]
for i in range(1, max_n + 1):
    cols += [f"seg{i}", f"seg{i}_exons"]
    if i < max_n:
        cols.append(f"link{i}")
with open(a.output, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for d in rows:
        w.writerow([d.get(c, "") or "" for c in cols])
sys.stderr.write(f"Wrote {len(rows)} row(s), {len(cols)} columns -> {a.output}\n")
