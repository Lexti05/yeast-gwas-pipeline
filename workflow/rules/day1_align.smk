rule alignment:
    input:
        ref="data/ref/reference.fasta",
        idx="data/ref/reference.fasta.bwt",
        r1="results/trimmed/{sample}_R1.clean.fastq.gz",
        r2="results/trimmed/{sample}_R2.clean.fastq.gz"
    output:
        sam=temp("results/align/{sample}.sam")
    params:
        run=lambda wildcards: SAMPLE_MAP[wildcards.sample]["run_accession"]
    threads: config["threads"]
    shell:
        """
        mkdir -p results/align
        bwa mem \
            -t {threads} \
            -R '@RG\\tID:{params.run}\\tSM:{wildcards.sample}\\tPL:ILLUMINA' \
            {input.ref} \
            {input.r1} \
            {input.r2} > {output.sam}
        """

rule bam_processing:
    input:
        sam="results/align/{sample}.sam"
    output:
        bam="results/bam/{sample}.bam",
        bai="results/bam/{sample}.bam.bai",
        flagstat="results/bam/{sample}.flagstat.txt",
        coverage="results/bam/{sample}.coverage.tsv"
    params:
        tmp_ns="results/bam/{sample}.namesort.bam",
        tmp_fm="results/bam/{sample}.fixmate.bam",
        tmp_cs="results/bam/{sample}.coordsort.bam"
    threads: config["threads"]
    shell:
        """
        mkdir -p results/bam
        samtools sort -n -@ {threads} -o {params.tmp_ns} {input.sam}
        samtools fixmate -m -@ {threads} {params.tmp_ns} {params.tmp_fm}
        samtools sort -@ {threads} -o {params.tmp_cs} {params.tmp_fm}
        samtools markdup -@ {threads} {params.tmp_cs} {output.bam}
        samtools index {output.bam}
        samtools flagstat {output.bam} > {output.flagstat}
        samtools coverage {output.bam} > {output.coverage}
        rm -f {params.tmp_ns} {params.tmp_fm} {params.tmp_cs}
        """
