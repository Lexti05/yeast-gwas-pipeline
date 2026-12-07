rule joint_variant_calling:
    input:
        ref="data/ref/reference.fasta",
        fai="data/ref/reference.fasta.fai",
        bams=expand("results/bam/{sample}.bam", sample=SAMPLES),
        bais=expand("results/bam/{sample}.bam.bai", sample=SAMPLES)
    output:
        vcf="results/variants/variants.raw.vcf.gz",
        tbi="results/variants/variants.raw.vcf.gz.tbi"
    threads: config["threads"]
    shell:
        """
        mkdir -p results/variants
        printf "* * * * 2\\n" > results/variants/ploidy.txt
        bcftools mpileup \
            -Ou \
            -f {input.ref} \
            -a FORMAT/AD,FORMAT/DP \
            --threads {threads} \
            {input.bams} | \
        bcftools call \
            -mv \
            -Oz \
            -a FORMAT/GQ \
            --ploidy-file results/variants/ploidy.txt \
            --threads {threads} \
            -o {output.vcf}
        bcftools index -t {output.vcf}
        """

rule filter_variants:
    input:
        ref="data/ref/reference.fasta",
        vcf="results/variants/variants.raw.vcf.gz",
        tbi="results/variants/variants.raw.vcf.gz.tbi"
    output:
        vcf="results/variants/variants.filtered.vcf.gz",
        tbi="results/variants/variants.filtered.vcf.gz.tbi",
        stats="results/variants/filtering_statistics.tsv"
    params:
        qual=config["variants"]["min_qual"],
        dp=config["variants"]["min_dp"],
        gq=config["variants"]["min_gq"],
        miss=config["variants"]["max_missing"]
    shell:
        """
        mkdir -p results/variants/tmp
        RAW_CNT=$(bcftools view -H {input.vcf} | wc -l)

        # 1. Normalizar variantes y verificar alelos de referencia
        bcftools norm -f {input.ref} -m -any -Oz -o results/variants/tmp/norm.vcf.gz {input.vcf}
        NORM_CNT=$(bcftools view -H results/variants/tmp/norm.vcf.gz | wc -l)

        # 2. Filtrar por calidad de variante (QUAL >= 30)
        bcftools view -i "QUAL>={params.qual}" -Oz -o results/variants/tmp/qual.vcf.gz results/variants/tmp/norm.vcf.gz
        QUAL_CNT=$(bcftools view -H results/variants/tmp/qual.vcf.gz | wc -l)

        # 3. Seleccionar únicamente SNPs bialélicos
        bcftools view -v snps -m2 -M2 -Oz -o results/variants/tmp/snps.vcf.gz results/variants/tmp/qual.vcf.gz
        SNP_CNT=$(bcftools view -H results/variants/tmp/snps.vcf.gz | wc -l)

        # 4. Marcar genotipos con DP < 5 o GQ < 20 como faltantes (./.) ANTES del filtro de missingness
        bcftools +setGT results/variants/tmp/snps.vcf.gz -Ou -- \
            -t q -n . -i "FMT/DP<{params.dp} || FMT/GQ<{params.gq}" | \
        bcftools view -i "F_MISSING<={params.miss}" -Oz -o {output.vcf}

        bcftools index -t {output.vcf}
        FINAL_CNT=$(bcftools view -H {output.vcf} | wc -l)

        printf "Step\\tVariants\\n" > {output.stats}
        printf "Raw variants\\t%s\\n" "$RAW_CNT" >> {output.stats}
        printf "Normalized variants\\t%s\\n" "$NORM_CNT" >> {output.stats}
        printf "Quality filtering\\t%s\\n" "$QUAL_CNT" >> {output.stats}
        printf "Biallelic SNPs\\t%s\\n" "$SNP_CNT" >> {output.stats}
        printf "Final variants\\t%s\\n" "$FINAL_CNT" >> {output.stats}

        rm -rf results/variants/tmp
        """

rule annotate_variants:
    input:
        ref="data/ref/reference.fasta",
        gff="data/ref/annotation.gff3",
        vcf="results/variants/variants.filtered.vcf.gz",
        tbi="results/variants/variants.filtered.vcf.gz.tbi"
    output:
        vcf="results/variants/variants.annotated.vcf.gz",
        tbi="results/variants/variants.annotated.vcf.gz.tbi",
        html="results/variants/annotation_summary.html"
    shell:
        """
        mkdir -p data/snpeff_db/sacCer3_R64 results/variants
        cp {input.ref} data/snpeff_db/sacCer3_R64/sequences.fa
        cp {input.gff} data/snpeff_db/sacCer3_R64/genes.gff

        DB_DIR=$(realpath data/snpeff_db)
        cat << EOC > data/snpeff_db/snpEff.config
data.dir = $DB_DIR
sacCer3_R64.genome : Saccharomyces_cerevisiae_R64
EOC

        snpEff build -c data/snpeff_db/snpEff.config -gff3 -noCheckCds -noCheckProtein -v sacCer3_R64
        snpEff -c data/snpeff_db/snpEff.config -stats {output.html} sacCer3_R64 {input.vcf} | bgzip -c > {output.vcf}
        bcftools index -t {output.vcf}
        """

rule extract_annotations:
    input:
        vcf="results/variants/variants.annotated.vcf.gz"
    output:
        tsv="results/variants/variant_annotations.tsv"
    script:
        "../scripts/parse_snpeff.py"

rule plot_variant_metrics:
    input:
        stats="results/variants/filtering_statistics.tsv",
        annot="results/variants/variant_annotations.tsv"
    output:
        filter_plot="results/variants/variant_filtering_plot.png",
        func_plot="results/variants/functional_consequences_plot.png"
    script:
        "../scripts/plot_variants_summary.py"
