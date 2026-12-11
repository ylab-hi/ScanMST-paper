# Steps 01-03: SQANTI3 segment annotation, JSR filter + classification, annotation table


rule sqanti_gtf:
    input:
        gtf=f"{D}/raw_MSTs/{{sample}}.gtf",
        ref_gtf=config["ref_gtf"],
        ref_fa=config["ref_fa"],
    output:
        f"{D}/SQANTI_GTF/{{sample}}.gtf",
    params:
        sqanti=config["sqanti"],
        motif=config["polya_motif"],
        tmpdir=config["tmpdir"],
    log:
        "logs/01_sqanti_gtf/{sample}.log",
    threads: 1
    resources:
        mem_mb=40000,
        runtime=720,
    shell:
        "{PY} {SCRIPTS}/01_annotate_gtf_by_sqanti.py -i {input.gtf} -o {output} "
        "--ref-gtf {input.ref_gtf} --ref-fa {input.ref_fa} --sqanti {params.sqanti} "
        "--polya-motif {params.motif} --tmpdir {params.tmpdir} > {log} 2>&1"


rule transcript_classification:
    input:
        gtf=f"{D}/SQANTI_GTF/{{sample}}.gtf",
        vcf=f"{D}/raw_MSTs/{{sample}}.vcf",
        ref_gtf=config["ref_gtf"],
    output:
        vcf=f"{D}/transcripts/{{sample}}.vcf",
        gtf=f"{D}/transcripts/{{sample}}.gtf",
    params:
        prefix=f"{D}/transcripts/{{sample}}",
        sr=config["sr"],
    log:
        "logs/02_transcript_classification/{sample}.log",
    resources:
        mem_mb=20000,
        runtime=240,
    shell:
        "{PY} {SCRIPTS}/02_transcript_classification.py --gtf {input.gtf} --vcf {input.vcf} "
        "--ref-gtf {input.ref_gtf} --output {params.prefix} --sr {params.sr} > {log} 2>&1"


rule transcript_annotation:
    input:
        gtf=f"{D}/SQANTI_GTF/{{sample}}.gtf",
        vcf=f"{D}/transcripts/{{sample}}.vcf",
        fasta=f"{D}/raw_MSTs/{{sample}}.fasta",
    output:
        f"{D}/transcripts_annotation/{{sample}}.txt",
    params:
        sr=config["sr"],
    log:
        "logs/03_transcript_annotation/{sample}.log",
    resources:
        mem_mb=20000,
        runtime=120,
    shell:
        "{PY} {SCRIPTS}/03_transcript_annotation.py --gtf {input.gtf} --vcf {input.vcf} "
        "--fasta {input.fasta} --output {output} --sr {params.sr} > {log} 2>&1"
