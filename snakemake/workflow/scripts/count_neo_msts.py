#!/usr/bin/env python3
"""Count MSTs that contain at least one neo-segment, per sample."""
import argparse
import csv
import re
import sys
from pathlib import Path

DATA = Path("results/data")  # pipeline output root, relative to the project root
SAMPLES = ["22Rv1", "DU145", "LNCaP", "LuCaP", "PC3", "VCaP"]
SEG_RE = re.compile(r"\[([^\]]*)\]")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_supergroups(path):
    """Map unique_id -> supergroup from combined_TGs.final.txt."""
    return {r["unique_id"].strip(): r["supergroup"].strip() for r in read_tsv(path)}


def load_tsn_to_uid(path):
    """Map tg_id (TSN...) -> unique_id from transcript_segments/<S>.txt."""
    return {r["tg_id"].strip(): r["unique_id"].strip() for r in read_tsv(path)}


def count_sample(path, is_neo, min_segments=2):
    n_mst = n_neo_mst = n_seg = n_neo_seg = 0
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            segs = SEG_RE.findall(row["annotation"])
            if len(segs) < min_segments:
                continue
            n_mst += 1
            flags = [is_neo(seg.split("|")) for seg in segs]
            n_seg += len(flags)
            n_neo_seg += sum(flags)
            n_neo_mst += any(flags)
    return n_mst, n_neo_mst, n_seg, n_neo_seg


def pct(a, b):
    return f"{100 * a / b:.1f}%" if b else "NA"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", type=Path, default=DATA / "transcripts_annotation",
                    help="transcripts_annotation directory")
    ap.add_argument("--samples", nargs="+", default=SAMPLES)
    ap.add_argument("--mode", choices=["annotated_gene", "supergroup"], default="annotated_gene")
    ap.add_argument("--combined-tgs", type=Path,
                    default=DATA / "transcript_segments/combined_data/combined_TGs.final.txt",
                    help="needed for --mode supergroup")
    ap.add_argument("--segments-dir", type=Path, default=DATA / "transcript_segments",
                    help="per-sample transcript_segments/<S>.txt (for --mode supergroup)")
    ap.add_argument("--min-segments", type=int, default=2,
                    help="only count MSTs with at least this many segments (3 = multi-hop)")
    ap.add_argument("--out", type=Path, help="write TSV here (default: stdout)")
    args = ap.parse_args()

    groups = load_supergroups(args.combined_tgs) if args.mode == "supergroup" else None

    def make_is_neo(sample):
        if groups is None:
            return lambda fields: fields[2] == "NA"
        tsn2uid = load_tsn_to_uid(args.segments_dir / f"{sample}.txt")

        def is_neo(fields):
            uid = tsn2uid.get(fields[0])
            if uid is None or uid not in groups:
                sys.exit(f"ERROR: {sample} {fields[0]} has no supergroup")
            return groups[uid] == "Neo-segment"
        return is_neo

    header = ["sample", "MSTs", "MSTs_with_neo", "pct", "segments", "neo_segments"]
    rows, tot = [], [0, 0, 0, 0]
    for s in args.samples:
        c = count_sample(args.dir / f"{s}.txt", make_is_neo(s), args.min_segments)
        tot = [x + y for x, y in zip(tot, c)]
        rows.append([s, c[0], c[1], pct(c[1], c[0]), c[2], c[3]])
    rows.append(["TOTAL", tot[0], tot[1], pct(tot[1], tot[0]), tot[2], tot[3]])

    out = open(args.out, "w", newline="") if args.out else sys.stdout
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    if args.out:
        out.close()


if __name__ == "__main__":
    main()
