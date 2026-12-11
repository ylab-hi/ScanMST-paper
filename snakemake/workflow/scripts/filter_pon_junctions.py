#!/usr/bin/env python
"""Remove raw ScanMST MSTs that share a junction with the WTC11 reference."""
import argparse
import bisect
import os
import sys
from collections import defaultdict

FLIP = {"+": "-", "-": "+"}
PARALLEL_KEYS = ("TRANSCRIPT_ID", "SEGMENT1", "SEGMENT2", "SR_ID")


def parse_info(info_str):
    """INFO string -> ordered list of (key, value-or-None)."""
    items = []
    for kv in info_str.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            items.append((k, v))
        else:
            items.append((kv, None))
    return items


def info_dict(items):
    return {k: v for k, v in items}


def junction_of(fields, info):
    return (
        info["LINKTYPE"],
        fields[0],
        info["STRAND1"],
        int(fields[1]),
        info["CHR2"],
        info["STRAND2"],
        int(info["SVEND"]),
    )


def iter_vcf_records(path):
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            yield fields


class JunctionIndex:
    def __init__(self):
        self.idx = defaultdict(list)  # (lt, c1, s1, c2, s2) -> sorted [(p1, p2, label)]

    def add(self, junction, label):
        lt, c1, s1, p1, c2, s2, p2 = junction
        self.idx[(lt, c1, s1, c2, s2)].append((p1, p2, label))

    def finalize(self):
        for v in self.idx.values():
            v.sort()
        self.keys = {k: [x[0] for x in v] for k, v in self.idx.items()}

    def query(self, junction, window):
        lt, c1, s1, p1, c2, s2, p2 = junction
        k = (lt, c1, s1, c2, s2)
        arr = self.idx.get(k)
        if not arr:
            return []
        pos = self.keys[k]
        i = bisect.bisect_left(pos, p1 - window)
        hits = []
        while i < len(arr) and arr[i][0] <= p1 + window:
            if abs(arr[i][1] - p2) <= window:
                hits.append(arr[i][2])
            i += 1
        return hits


def reverse_complement(junction):
    lt, c1, s1, p1, c2, s2, p2 = junction
    return (lt, c2, FLIP[s2], p2, c1, FLIP[s1], p1)


def fmt_junction(j):
    lt, c1, s1, p1, c2, s2, p2 = j
    return f"{lt}:{c1}:{s1}:{p1}->{c2}:{s2}:{p2}"


def build_reference(ref_vcf):
    index = JunctionIndex()
    n = 0
    for fields in iter_vcf_records(ref_vcf):
        info = info_dict(parse_info(fields[7]))
        j = junction_of(fields, info)
        label = f"{fmt_junction(j)}|{info.get('TRANSCRIPT_ID', '.')}"
        index.add(j, label)
        n += 1
    index.finalize()
    return index, n


def filter_vcf(in_vcf, out_vcf, removed):
    """Strip removed MSTs from the parallel INFO lists; drop empty records."""
    n_in = n_out = n_dropped = n_touched = 0
    with open(in_vcf) as fin, open(out_vcf, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            n_in += 1
            fields = line.rstrip("\n").split("\t")
            items = parse_info(fields[7])
            info = info_dict(items)
            lists = {k: info[k].split(",") for k in PARALLEL_KEYS}
            n_trx = len(lists["TRANSCRIPT_ID"])
            for k in PARALLEL_KEYS:
                if len(lists[k]) != n_trx:
                    raise ValueError(
                        f"{in_vcf}: {k} has {len(lists[k])} entries but TRANSCRIPT_ID has "
                        f"{n_trx} at {fields[0]}:{fields[1]}"
                    )
            keep = [i for i, t in enumerate(lists["TRANSCRIPT_ID"]) if t not in removed]
            if not keep:
                n_dropped += 1
                continue
            if len(keep) != n_trx:
                n_touched += 1
                new = {k: ",".join(lists[k][i] for i in keep) for k in PARALLEL_KEYS}
                items = [(k, new[k] if k in new else v) for k, v in items]
                fields[7] = ";".join(k if v is None else f"{k}={v}" for k, v in items)
            fout.write("\t".join(fields) + "\n")
            n_out += 1
    return n_in, n_out, n_dropped, n_touched


def gtf_transcript_id(attr):
    i = attr.find('transcript_id "')
    if i < 0:
        return None
    i += len('transcript_id "')
    return attr[i : attr.index('"', i)]


def filter_gtf(in_gtf, out_gtf, removed):
    kept_trx, removed_trx = set(), set()
    with open(in_gtf) as fin, open(out_gtf, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            tid = gtf_transcript_id(parts[8]) if len(parts) >= 9 else None
            if tid in removed:
                removed_trx.add(tid)
                continue
            if tid:
                kept_trx.add(tid)
            fout.write(line)
    return kept_trx, removed_trx


def filter_fasta(in_fa, out_fa, removed):
    n_kept = n_removed = 0
    write = True
    with open(in_fa) as fin, open(out_fa, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                tid = line[1:].split()[0]
                write = tid not in removed
                if write:
                    n_kept += 1
                else:
                    n_removed += 1
            if write:
                fout.write(line)
    return n_kept, n_removed


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ref-vcf", required=True, help="WTC11 ScanMST VCF")
    p.add_argument("--vcf", required=True, help="raw sample ScanMST VCF")
    p.add_argument("--gtf", required=True, help="raw sample ScanMST GTF")
    p.add_argument("--fasta", required=True, help="raw sample ScanMST FASTA")
    p.add_argument("--sample", required=True)
    p.add_argument("--window", type=int, default=10)
    p.add_argument("--out-vcf", required=True)
    p.add_argument("--out-gtf", required=True)
    p.add_argument("--out-fasta", required=True)
    p.add_argument("--out-matched", required=True, help="matched junctions TSV")
    p.add_argument("--out-removed", required=True, help="removed MST ids")
    p.add_argument("--out-summary", required=True, help="one-row summary TSV")
    a = p.parse_args()

    index, n_ref = build_reference(a.ref_vcf)
    sys.stderr.write(f"WTC11 reference: {n_ref} junctions\n")

    removed = set()
    all_mst = set()
    n_junctions = 0
    matched_rows = []
    lt_matched = defaultdict(int)
    for fields in iter_vcf_records(a.vcf):
        n_junctions += 1
        info = info_dict(parse_info(fields[7]))
        tsps = info["TRANSCRIPT_ID"].split(",")
        all_mst.update(tsps)
        j = junction_of(fields, info)
        fwd = index.query(j, a.window)
        rev = index.query(reverse_complement(j), a.window)
        if fwd or rev:
            removed.update(tsps)
            lt_matched[j[0]] += 1
            orient = "both" if fwd and rev else ("fwd" if fwd else "rc")
            matched_rows.append(
                [fmt_junction(j), info.get("SR", "."), orient,
                 ";".join(sorted(set(fwd + [x + "(rc)" for x in rev]))), ",".join(sorted(set(tsps)))]
            )

    for d in (a.out_vcf, a.out_gtf, a.out_fasta, a.out_matched, a.out_removed, a.out_summary):
        os.makedirs(os.path.dirname(os.path.abspath(d)), exist_ok=True)

    n_in, n_out, n_dropped, n_touched = filter_vcf(a.vcf, a.out_vcf, removed)
    kept_trx, removed_trx = filter_gtf(a.gtf, a.out_gtf, removed)
    n_fa_kept, n_fa_removed = filter_fasta(a.fasta, a.out_fasta, removed)

    # sanity checks
    if removed - removed_trx:
        raise ValueError(f"{len(removed - removed_trx)} removed MSTs not found in GTF")
    if kept_trx & removed:
        raise AssertionError("removed MST still present in GTF output")
    if len(kept_trx) + len(removed_trx) != len(kept_trx | removed_trx):
        raise AssertionError("GTF kept/removed overlap")

    with open(a.out_matched, "w") as f:
        f.write("junction\tSR\torientation\tWTC11_match\tremoved_MSTs\n")
        for r in matched_rows:
            f.write("\t".join(r) + "\n")
    with open(a.out_removed, "w") as f:
        f.write("transcript_id\n")
        f.writelines(t + "\n" for t in sorted(removed))

    summary = {
        "sample": a.sample,
        "window": a.window,
        "raw_junctions": n_in,
        "matched_junctions": len(matched_rows),
        "kept_junctions": n_out,
        "dropped_junctions": n_dropped,
        "junctions_lost_a_sharing_MST": n_touched,
        "raw_MSTs_gtf": len(kept_trx) + len(removed_trx),
        "removed_MSTs": len(removed_trx),
        "kept_MSTs_gtf": len(kept_trx),
        "fasta_kept": n_fa_kept,
        "fasta_removed": n_fa_removed,
        **{f"matched_{lt}": lt_matched.get(lt, 0) for lt in ("ICRL", "ICTL", "ITPL", "ITTL")},
    }
    with open(a.out_summary, "w") as f:
        f.write("\t".join(summary) + "\n")
        f.write("\t".join(str(v) for v in summary.values()) + "\n")
    sys.stderr.write(
        f"{a.sample}: {len(matched_rows)}/{n_in} junctions matched WTC11; "
        f"removed {len(removed_trx)} of {len(kept_trx) + len(removed_trx)} MSTs\n"
    )


if __name__ == "__main__":
    main()
