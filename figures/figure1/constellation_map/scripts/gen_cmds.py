#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
#         FILE: gen_cmds.py
#  DESCRIPTION: Generate the shell commands for the three stages of the
#               constellation-map (star-plot) pipeline:
#                 stage1 (anno)   -> anno_selection.py
#                 stage2 (coord)  -> star_coordinate_{diff,same}_loci.py
#                 stage3 (plot)   -> star_plot.py
#               Paths are supplied via CLI args so the script is portable
#               (no hardcoded interpreter or absolute input paths).
#       AUTHOR: Tingyou Wang (tywang@northwestern.edu)
# ORGANIZATION: Northwestern University
# =============================================================================
import argparse
import os


def stage1_anno(python, scripts_dir, raw_anno, anno_out_dir):
    """Split the raw annotation .txt into same.txt / diff.txt."""
    script = os.path.join(scripts_dir, "anno_selection.py")
    print(f"{python} {script} -i {raw_anno} -o {anno_out_dir}")


def stage2_coord(python, scripts_dir, gtf, anno_dir, coord_out_dir, boundary):
    """Compute plot coordinates (.data) from the SQANTI GTF + split anno files."""
    diff_script = os.path.join(scripts_dir, "star_coordinate_diff_loci.py")
    same_script = os.path.join(scripts_dir, "star_coordinate_same_loci.py")
    diff_anno = os.path.join(anno_dir, "diff.txt")
    same_anno = os.path.join(anno_dir, "same.txt")
    diff_out = os.path.join(coord_out_dir, "diff.data")
    same_out = os.path.join(coord_out_dir, "same.data")
    print(f"{python} {diff_script} -g {gtf} -i {diff_anno} -o {diff_out} -b {boundary}")
    print(f"{python} {same_script} -g {gtf} -i {same_anno} -o {same_out}")


def stage3_plot(python, scripts_dir, coord_dir, anno_dir, fig_dir,
                node_size, node_color, line_width):
    """Render one PDF per transcript listed in the anno files."""
    script = os.path.join(scripts_dir, "star_plot.py")
    for kind in ("diff", "same"):
        coord = os.path.join(coord_dir, f"{kind}.data")
        anno = os.path.join(anno_dir, f"{kind}.txt")
        if not os.path.exists(anno):
            continue
        with open(anno) as f:
            f.readline()  # header
            for line in f:
                trx_id = line.rstrip("\n").split("\t")[0]
                out = os.path.join(fig_dir, f"{trx_id}.pdf")
                print(
                    f"{python} {script} -i {coord} -t {trx_id} -c {kind} "
                    f"-s {node_size} -n {node_color} -l {line_width} -o {out}"
                )


def main():
    p = argparse.ArgumentParser(
        description="Generate pipeline commands for the constellation-map analysis."
    )
    p.add_argument("--stage", choices=["anno", "coord", "plot", "all"], default="all",
                   help="which stage's commands to emit (default: %(default)s)")
    p.add_argument("--python", default="python",
                   help="python interpreter to use in emitted commands (default: %(default)s)")
    p.add_argument("--scripts-dir", default=".",
                   help="directory holding the pipeline scripts (default: %(default)s)")
    # stage1 input
    p.add_argument("--raw-anno", default="raw_anno/anno.txt",
                   help="upstream raw annotation .txt file (stage 'anno')")
    # shared dirs
    p.add_argument("--anno-dir", default="../data/anno_files",
                   help="dir for split {same,diff}.txt files")
    p.add_argument("--coord-dir", default="../data/coord_files",
                   help="dir for coordinate {same,diff}.data files")
    p.add_argument("--gtf", default="gtf/anno.gtf",
                   help="upstream SQANTI .gtf file (stage 'coord')")
    p.add_argument("--fig-dir", default="../figures",
                   help="output dir for figures (stage 'plot')")
    # params
    p.add_argument("--boundary", type=int, default=500,
                   help="between-chrom distance on X-axis for diff loci (default: %(default)s)")
    p.add_argument("--node-size", type=int, default=50)
    p.add_argument("--node-color", default="black")
    p.add_argument("--line-width", type=int, default=1)
    args = p.parse_args()

    if args.stage in ("anno", "all"):
        stage1_anno(args.python, args.scripts_dir, args.raw_anno, args.anno_dir)
    if args.stage in ("coord", "all"):
        stage2_coord(args.python, args.scripts_dir, args.gtf, args.anno_dir,
                     args.coord_dir, args.boundary)
    if args.stage in ("plot", "all"):
        stage3_plot(args.python, args.scripts_dir, args.coord_dir, args.anno_dir,
                    args.fig_dir, args.node_size, args.node_color, args.line_width)


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        # Allow clean piping into `head`, `less`, etc. without a traceback.
        import sys
        try:
            sys.stdout.close()
        except Exception:
            pass
