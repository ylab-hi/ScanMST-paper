# all_neo_segments, transcripts/for_table, cross_tsg_analysis


rule all_neo_segments:
    input:
        f"{D}/transcripts_annotation/{{sample}}.txt",
    output:
        f"{D}/all_neo_segments/{{sample}}.bed",
    shell:
        "{PY} {SCRIPTS}/extract_all_neo_segments.py -i {input} -o {output}"


rule all_neo_segments_merged:
    input:
        expand(f"{D}/all_neo_segments/{{sample}}.bed", sample=SAMPLES),
    output:
        f"{D}/all_neo_segments/all.bed",
    shell:
        "cat {input} | LC_ALL=C sort -k1,1 -k2,2n -k3,3n -k4,4 > {output}"


rule for_table:
    input:
        gtf=f"{D}/transcripts/{{sample}}.gtf",
        anno=f"{D}/transcripts_annotation/{{sample}}.txt",
        segments=f"{D}/transcript_segments/combined_data/combined_TGs.final.txt",
        cell_segments=f"{D}/transcript_segments/{{sample}}.txt",
    output:
        f"{D}/transcripts/for_table/{{sample}}.tsv",
    log:
        "logs/for_table/{sample}.log",
    shell:
        # every segment must resolve: an NA segment cell means a segment id reached neither key
        "{PY} {SCRIPTS}/gtf_to_tsv_row.py --gtf {input.gtf} --annotation-file {input.anno} "
        "--segments-file {input.segments} --cell-segments-file {input.cell_segments} "
        "--trx ALL -o {output} 2> {log} && "
        "n=$(tail -n +2 {output} | grep -cP '\\tNA\\t' || true); "
        "if [ \"$n\" -ne 0 ]; then echo \"$n unresolved segment cells in {output}\" >&2; exit 1; fi"


rule for_table_combined:
    input:
        expand(f"{D}/transcripts/for_table/{{sample}}.tsv", sample=SAMPLES),
    output:
        f"{D}/transcripts/for_table/Prostate_cancer.tsv",
    params:
        labels=" ".join(f'"{label(s)}"' for s in SAMPLES),
    shell:
        "{PY} {SCRIPTS}/combine_for_table.py -i {input} -l {params.labels} -o {output}"


rule ref_gene_ids:
    input:
        config["ref_gtf"],
    output:
        "resources/ref_gene_ids.txt",
    resources:
        runtime=30,
    shell:
        "{PY} {SCRIPTS}/gtf_gene_ids.py {input} {output}"


rule cross_tsg_counts:
    input:
        anno=f"{D}/transcripts_annotation/{{sample}}.txt",
        genes="resources/ref_gene_ids.txt",
    output:
        f"{D}/cross_tsg_analysis/{{sample}}_gene_mst_tsg_counts.csv",
    log:
        "logs/cross_tsg/{sample}.counts.log",
    shell:
        "{PY} {SCRIPTS}/calculate_msts.py -i {input.anno} -g {input.genes} -o {output} 2> {log}"


rule cross_tsg_plots:
    input:
        f"{D}/cross_tsg_analysis/{{sample}}_gene_mst_tsg_counts.csv",
    output:
        dotplot=f"{D}/cross_tsg_analysis/{{sample}}_gene_mst_tsg_plot_ranked_dotplot.pdf",
    params:
        label=lambda wc: label(wc.sample),
        ymax_arg=lambda wc: (f"--dotplot-ymax {config['cross_tsg_dotplot_ymax'][wc.sample]}"
                             if wc.sample in (config.get("cross_tsg_dotplot_ymax") or {}) else ""),
    shell:
        "{PY} {SCRIPTS}/plot_cross_tsg.py -i {input} -s '{params.label}' "
        "--dotplot {output.dotplot} {params.ymax_arg}"
