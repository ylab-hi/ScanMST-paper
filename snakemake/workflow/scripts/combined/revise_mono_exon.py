#!/usr/bin/env python
"""Re-check the group of mono-exon segments against the reference GTF."""
import argparse
import csv
import re
import sys
from collections import defaultdict

UID_RE = re.compile(r"chrom:([^;]+);strand:([+-]);exons:(\d+)-(\d+)$")
GENE_RE = re.compile(r'gene_id "([^"]*)"')
TRX_RE = re.compile(r'transcript_id "([^"]*)"')
TARGET_CATEGORIES = {"genic", "incomplete-splice_match", "novel_in_catalog"}
CANONICAL = "Canonical segment"
SPLICE_VARIANT = "Splice-variant segment"


def is_target(row):
    return "mono-exon" in row["subcategory"] and row["category"] in TARGET_CATEGORIES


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


def load_reference(gtf, wanted_names):
    """gene_id -> {transcript_id: (chrom, strand, sorted [(start0, end)])} for wanted genes."""
    # gene_ids can contain '_', so collect every '_'-joined sub-span of every name
    wanted = set()
    for name in wanted_names:
        parts = name.split("_")
        for i in range(len(parts)):
            for j in range(i + 1, len(parts) + 1):
                wanted.add("_".join(parts[i:j]))
    exons = defaultdict(list)
    meta = {}
    with open(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if len(p) < 9 or p[2] != "exon":
                continue
            m = GENE_RE.search(p[8])
            if not m or m.group(1) not in wanted:
                continue
            t = TRX_RE.search(p[8]).group(1)
            key = (m.group(1), t)
            exons[key].append((int(p[3]) - 1, int(p[4])))
            meta[key] = (p[0], p[6])
    ref = defaultdict(dict)
    for (g, t), ex in exons.items():
        ref[g][t] = (meta[(g, t)][0], meta[(g, t)][1], sorted(ex))
    return ref


def classify(uid, associated_gene, ref, max_intron_bp):
    m = UID_RE.match(uid)
    if not m:
        return None, "unparsed_unique_id"
    chrom, strand, s, e = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
    candidates = []
    for g in split_genes(associated_gene, ref):
        for t, (c, st, ex) in ref.get(g, {}).items():
            if c != chrom or st != strand:
                continue
            ovs = [(i, min(e, b) - max(s, a)) for i, (a, b) in enumerate(ex)]
            ovs = [(i, o) for i, o in ovs if o > 0]
            if not ovs:
                continue
            span_s, span_e = ex[0][0], ex[-1][1]
            in_span = max(0, min(e, span_e) - max(s, span_s))
            intronic = in_span - sum(o for _, o in ovs)
            best_i, best_o = max(ovs, key=lambda x: x[1])
            n = len(ex)
            # strand-aware exon index (0 = 5' exon)
            idx = best_i if strand == "+" else n - 1 - best_i
            candidates.append((intronic, -best_o, t, idx, n, sum(o for _, o in ovs)))
    if not candidates:
        return None, "no_reference_overlap"
    min_intronic = min(c[0] for c in candidates)
    if min_intronic > max_intron_bp:
        best = min(candidates)
        return ("intron_retention", SPLICE_VARIANT), f"intronic_bp={min_intronic};ref={best[2]}"
    within = [c for c in candidates if c[0] <= max_intron_bp]
    intronic, neg_ov, t, idx, n, _ = min(within, key=lambda c: (c[1], c[0], c[2]))
    info = f"intronic_bp={intronic};ref={t};exon={idx + 1}/{n}"
    if n == 1:
        return None, "single_exon_reference;" + info
    if idx == 0:
        group = "5prime_fragment"
    elif idx == n - 1:
        group = "3prime_fragment"
    else:
        group = "internal_fragment"
    return (group, CANONICAL), info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="combined_TGs.update.txt")
    ap.add_argument("-r", "--ref", required=True, help="reference GTF")
    ap.add_argument("-o", "--output", required=True, help="combined_TGs.final.txt")
    ap.add_argument("-c", "--changes", required=True, help="audit table of checked rows")
    ap.add_argument("--max-intron-bp", type=int, default=20)
    a = ap.parse_args()

    with open(a.input) as f:
        reader = csv.DictReader(f, delimiter="\t")
        fieldnames = reader.fieldnames
        rows = list(reader)
    targets = [r for r in rows if is_target(r)]
    ref = load_reference(a.ref, {r["associated_gene"] for r in targets})

    n_changed = 0
    with open(a.changes, "w", newline="") as fc:
        cw = csv.writer(fc, delimiter="\t", lineterminator="\n")
        cw.writerow(["unique_id", "tg_id", "category", "subcategory", "associated_gene",
                     "old_group", "old_supergroup", "new_group", "new_supergroup", "changed", "evidence"])
        for r in targets:
            new, evidence = classify(r["unique_id"], r["associated_gene"], ref, a.max_intron_bp)
            old = (r["group"], r["supergroup"])
            if new is None:
                new = old
            changed = new != old
            n_changed += changed
            cw.writerow([r["unique_id"], r["tg_id"], r["category"], r["subcategory"], r["associated_gene"],
                         old[0], old[1], new[0], new[1], "yes" if changed else "no", evidence])
            r["group"], r["supergroup"] = new

    with open(a.output, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    sys.stderr.write(f"mono-exon rows checked: {len(targets)}; regrouped: {n_changed}\n")


if __name__ == "__main__":
    main()
