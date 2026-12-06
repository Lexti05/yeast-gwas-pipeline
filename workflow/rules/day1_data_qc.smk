rule prepare_samples:
    output:
        mapping="config/sample_id_mapping.tsv",
        samples="config/samples.tsv",
        pheno="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    shell:
        "python workflow/scripts/prepare_samples.py"

rule download_fastq:
    input:
        "config/samples.tsv"
    output:
        r1="data/raw/{sample}_1.fastq.gz",
        r2="data/raw/{sample}_2.fastq.gz"
    params:
        run=lambda wildcards: SAMPLE_MAP[wildcards.sample]["run_accession"],
        url1=lambda wildcards: SAMPLE_MAP[wildcards.sample]["url_1"],
        url2=lambda wildcards: SAMPLE_MAP[wildcards.sample]["url_2"]
    threads: 2
    shell:
        """
        mkdir -p data/raw
        if ! (curl -4 -fSL --retry 3 --retry-delay 5 -o {output.r1} {params.url1} && \
              curl -4 -fSL --retry 3 --retry-delay 5 -o {output.r2} {params.url2}); then
            echo "Descarga directa por ENA falló, intentando vía SRA Toolkit ({params.run})..."
            rm -f {output.r1} {output.r2}
            fasterq-dump {params.run} --split-files -O data/raw -e {threads}
            gzip -c data/raw/{params.run}_1.fastq > {output.r1}
            gzip -c data/raw/{params.run}_2.fastq > {output.r2}
            rm -f data/raw/{params.run}_1.fastq data/raw/{params.run}_2.fastq
        fi
        """

rule prepare_reference:
    output:
        fasta="data/ref/reference.fasta",
        fai="data/ref/reference.fasta.fai",
        gff="data/ref/annotation.gff3",
        bwa_idx="data/ref/reference.fasta.bwt"
    params:
        fasta_url=config["ref_fasta_url"],
        gff_url=config["ref_gff_url"]
    shell:
        """
        wget -q -O data/ref/raw_genome.fna.gz {params.fasta_url}
        wget -q -O data/ref/raw_annot.gff.gz {params.gff_url}

        # Filtrar únicamente los 16 cromosomas nucleares (NC_001133 a NC_001148)
        python -c '
import gzip
with gzip.open("data/ref/raw_genome.fna.gz", "rt") as fin, open("{output.fasta}", "w") as fout:
    keep = False
    for line in fin:
        if line.startswith(">"):
            keep = line.startswith(">NC_0011")
        if keep:
            fout.write(line)
with gzip.open("data/ref/raw_annot.gff.gz", "rt") as fin, open("{output.gff}", "w") as fout:
    for line in fin:
        if line.startswith("#") or line.startswith("NC_0011"):
            fout.write(line)
'
        rm -f data/ref/raw_genome.fna.gz data/ref/raw_annot.gff.gz
        bwa index {output.fasta}
        samtools faidx {output.fasta}
        """

rule read_qc:
    input:
        r1="data/raw/{sample}_1.fastq.gz",
        r2="data/raw/{sample}_2.fastq.gz"
    output:
        r1="results/trimmed/{sample}_R1.clean.fastq.gz",
        r2="results/trimmed/{sample}_R2.clean.fastq.gz",
        html="results/qc/{sample}_fastp.html",
        json="results/qc/{sample}_fastp.json"
    params:
        q=config["fastp"]["qualified_quality_phred"],
        l=config["fastp"]["length_required"]
    threads: config["threads"]
    shell:
        """
        mkdir -p results/trimmed results/qc
        fastp \
            -i {input.r1} \
            -I {input.r2} \
            -o {output.r1} \
            -O {output.r2} \
            -q {params.q} \
            -l {params.l} \
            --detect_adapter_for_pe \
            -h {output.html} \
            -j {output.json} \
            -w {threads}
        """
