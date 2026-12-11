# junction filter. Currently WTC11 (normal iPSC) is used as the normal.
rule pon_filter:
    input:
        ref=config["pon_vcf"],
        vcf=f"{RAW}/{{sample}}.vcf",
        gtf=f"{RAW}/{{sample}}.gtf",
        fasta=f"{RAW}/{{sample}}.fasta",
    output:
        vcf=f"{D}/raw_MSTs/{{sample}}.vcf",
        gtf=f"{D}/raw_MSTs/{{sample}}.gtf",
        fasta=f"{D}/raw_MSTs/{{sample}}.fasta",
        matched=f"{D}/PON_filter/{{sample}}.matched_junctions.tsv",
        removed=f"{D}/PON_filter/{{sample}}.removed_MSTs.txt",
        summary=f"{D}/PON_filter/{{sample}}.summary.tsv",
    params:
        window=config["pon_window"],
    log:
        "logs/pon_filter/{sample}.log",
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        "{PY} {SCRIPTS}/filter_pon_junctions.py --ref-vcf {input.ref} "
        "--vcf {input.vcf} --gtf {input.gtf} --fasta {input.fasta} "
        "--sample {wildcards.sample} --window {params.window} "
        "--out-vcf {output.vcf} --out-gtf {output.gtf} --out-fasta {output.fasta} "
        "--out-matched {output.matched} --out-removed {output.removed} "
        "--out-summary {output.summary} 2> {log}"


rule pon_summary:
    input:
        expand(f"{D}/PON_filter/{{sample}}.summary.tsv", sample=SAMPLES),
    output:
        f"{D}/PON_filter/summary.tsv",
    shell:
        "head -n 1 {input[0]} > {output} && for f in {input}; do tail -n +2 $f >> {output}; done"
