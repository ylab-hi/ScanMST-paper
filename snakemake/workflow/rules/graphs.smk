# Steps 04-10: TSG graphs, segments, adjacent segments and per-sample statistics

ANNO = f"{D}/transcripts_annotation/{{sample}}.txt"
FILTERED = f"{D}/transcript_segment_graphs/filtered/{{sample}}"


rule tsg_graphs:
    input:
        graphs=f"{RAW}/graph_{{sample}}",
        anno=ANNO,
    output:
        directory(FILTERED),
    log:
        "logs/04_tsg_graphs/{sample}.log",
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        "{PY} {SCRIPTS}/04_transcript_segment_graphs.py -i {input.graphs} -a {input.anno} "
        "-o {output} > {log} 2>&1"


rule tsg_graphs_original:
    input:
        graphs=f"{RAW}/graph_{{sample}}",
        filtered=FILTERED,
    output:
        directory(f"{D}/transcript_segment_graphs/original_with_gene_id_in_filtered/{{sample}}"),
    log:
        "logs/04b_tsg_graphs_original/{sample}.log",
    shell:
        "mkdir -p {output} && {PY} {SCRIPTS}/04_transcript_segment_graphs_copy_original_json.py "
        "{input.graphs}/ {input.filtered}/ {output}/ > {log} 2>&1"


rule transcript_segments:
    input:
        gtf=f"{D}/SQANTI_GTF/{{sample}}.gtf",
        filtered=FILTERED,
    output:
        f"{D}/transcript_segments/{{sample}}.txt",
    log:
        "logs/05_transcript_segments/{sample}.log",
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        "{PY} {SCRIPTS}/05_transcript_segments.py -i {input.gtf} -f {input.filtered} "
        "-o {output} > {log} 2>&1"


rule adjacent_segments:
    input:
        gtf=f"{D}/transcripts/{{sample}}.gtf",
        segments=f"{D}/transcript_segments/{{sample}}.txt",
        anno=ANNO,
        filtered=FILTERED,
    output:
        f"{D}/adjacent_segments/{{sample}}.txt",
    log:
        "logs/06_adjacent_segments/{sample}.log",
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        "{PY} {SCRIPTS}/06_adjacent_segments.py -i {input.gtf} -t {input.segments} "
        "-a {input.anno} -f {input.filtered} -o {output} > {log} 2>&1"


rule segment_link_stats:
    input:
        f"{D}/adjacent_segments/{{sample}}.txt",
    output:
        f"{D}/segment_links_stats/{{sample}}.txt",
    log:
        "logs/07_segment_link_stats/{sample}.log",
    shell:
        "{PY} {SCRIPTS}/07_segment_link_stats.py -i {input} -o {output} > {log} 2>&1"


rule tsg_stats:
    input:
        anno=ANNO,
        filtered=FILTERED,
    output:
        f"{D}/TSG_stats/{{sample}}.txt",
    log:
        "logs/08_TSG_stats/{sample}.log",
    shell:
        "{PY} {SCRIPTS}/08_TSG_stats.py -i {input.anno} -j {input.filtered}/ -o {output} > {log} 2>&1"


rule tsg_classification:
    input:
        ANNO,
    output:
        f"{D}/TSG_classifications/{{sample}}.txt",
    log:
        "logs/09_TSG_classification/{sample}.log",
    shell:
        "{PY} {SCRIPTS}/09_TSG_classification.py -i {input} -o {output} > {log} 2>&1"


rule path_length:
    input:
        ANNO,
    output:
        f"{D}/path_length/{{sample}}.txt",
    log:
        "logs/10_path_length/{sample}.log",
    shell:
        "{PY} {SCRIPTS}/10_path_length.py -i {input} -o {output} > {log} 2>&1"
