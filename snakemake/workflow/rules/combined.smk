# Cross-sample tables

C = f"{SCRIPTS}/combined"


rule combine_transcript_segments:
    input:
        expand(f"{D}/transcript_segments/{{sample}}.txt", sample=SAMPLES),
    output:
        f"{D}/transcript_segments/combined_data/combined_TGs.txt",
    shell:
        "{PY} {C}/combine_dedup.py -i {input} --cols unique_id -o {output}"


rule segment_group:
    input:
        tgs=f"{D}/transcript_segments/combined_data/combined_TGs.txt",
        ref_gtf=config["ref_gtf"],
    output:
        f"{D}/transcript_segments/combined_data/combined_TGs.update.txt",
    params:
        max_gap=config["readthrough_max_gap"],
    log:
        "logs/combined/segment_group.log",
    resources:
        mem_mb=24000,
        runtime=120,
    shell:
        "{PY} {C}/segment_group.py -i {input.tgs} -r {input.ref_gtf} -o {output} "
        "--readthrough-max-gap {params.max_gap} > {log} 2>&1"


rule revise_mono_exon:
    input:
        tgs=f"{D}/transcript_segments/combined_data/combined_TGs.update.txt",
        ref_gtf=config["ref_gtf"],
    output:
        final=f"{D}/transcript_segments/combined_data/combined_TGs.final.txt",
        changes=f"{D}/transcript_segments/combined_data/mono-exon.changes.txt",
    params:
        max_intron=config["mono_exon_max_intron_bp"],
    log:
        "logs/combined/revise_mono_exon.log",
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        "{PY} {C}/revise_mono_exon.py -i {input.tgs} -r {input.ref_gtf} -o {output.final} "
        "-c {output.changes} --max-intron-bp {params.max_intron} > {log} 2>&1"


rule combine_adjacent_segments:
    input:
        expand(f"{D}/adjacent_segments/{{sample}}.txt", sample=SAMPLES),
    output:
        f"{D}/adjacent_segments/combined_data/combined_adjacentTGs.txt",
    shell:
        "{PY} {C}/combine_dedup.py -i {input} "
        "--cols source_unique_id,target_unique_id,link_category -o {output}"


rule combined_segment_link_stats:
    input:
        f"{D}/adjacent_segments/combined_data/combined_adjacentTGs.txt",
    output:
        f"{D}/adjacent_segments/combined_data/segment_link.data.txt",
    shell:
        "{PY} {C}/segment_link_stats.py -i {input} -o {output}"


# Same subtypes, but each unique (source 3' breakpoint, target 5' breakpoint)
# pair is counted once (strand-aware breakpoints; see the script docstring).
rule combined_segment_link_dedup_stats:
    input:
        f"{D}/adjacent_segments/combined_data/combined_adjacentTGs.txt",
    output:
        f"{D}/adjacent_segments/combined_data/segment_link.dedup.data.txt",
    log:
        "logs/combined/segment_link_dedup_stats.log",
    shell:
        "{PY} {SCRIPTS}/segment_link_dedup_stats.py -i {input} -o {output} > {log} 2>&1"


rule combine_tsg_stats:
    input:
        expand(f"{D}/TSG_stats/{{sample}}.txt", sample=SAMPLES),
    output:
        f"{D}/TSG_stats/combined_data/combined_TSG_stats.txt",
    shell:
        "{PY} {C}/combine_with_cell.py -i {input} -o {output}"


rule combine_path_length:
    input:
        expand(f"{D}/path_length/{{sample}}.txt", sample=SAMPLES),
    output:
        f"{D}/path_length/combined_data/combined_path_length.txt",
    shell:
        "{PY} {C}/combine_with_cell.py -i {input} -o {output}"
