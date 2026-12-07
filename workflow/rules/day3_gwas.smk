def get_input_vcf(wildcards):
    if wildcards.dataset == "population":
        return "data/published/published.diploid.vcf.gz"
    return "results/variants/variants.filtered.vcf.gz"

def get_mapping_file(wildcards):
    if wildcards.dataset == "population":
        return "data/published/published_sample_mapping.tsv"
    return "config/sample_id_mapping.tsv"

def get_annot_file(wildcards):
    if wildcards.dataset == "population":
        return "results/gwas/population/published_annotations.tsv"
    return "results/variants/variant_annotations.tsv"

# Módulo 10: Descarga y preparación de genotipos publicados (Experimento B)
rule download_published_vcf:
    output:
        raw_vcf="data/published/1011Matrix.gvcf.gz"
    params:
        url=config["published_vcf_url"]
    shell:
        """
        mkdir -p data/published
        curl -4 -fSL --retry 3 --retry-delay 5 -o {output.raw_vcf} {params.url}
        """

rule prepare_published_genotypes:
    input:
        raw_vcf="data/published/1011Matrix.gvcf.gz",
        pheno="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    output:
        vcf="data/published/published.diploid.vcf.gz",
        tbi="data/published/published.diploid.vcf.gz.tbi",
        mapping="data/published/published_sample_mapping.tsv"
    threads: config["threads"]
    script:
        "../scripts/prepare_published.py"

# Anotación funcional independiente para variantes publicadas (compatible con SnpEff sacCer3_R64)
rule annotate_published_variants:
    input:
        vcf="data/published/published.diploid.vcf.gz",
        db_ready="results/variants/variants.annotated.vcf.gz"
    output:
        vcf="results/gwas/population/published.annotated.vcf.gz",
        html="results/gwas/population/published_annotation_summary.html"
    shell:
        """
        mkdir -p results/gwas/population
        bcftools view -G -Oz -o results/gwas/population/sites_only.vcf.gz {input.vcf}
        snpEff -c data/snpeff_db/snpEff.config -stats {output.html} sacCer3_R64 results/gwas/population/sites_only.vcf.gz | bgzip -c > {output.vcf}
        rm -f results/gwas/population/sites_only.vcf.gz
        """

rule extract_published_annotations:
    input:
        vcf="results/gwas/population/published.annotated.vcf.gz"
    output:
        tsv="results/gwas/population/published_annotations.tsv"
    script:
        "../scripts/parse_snpeff.py"

# Módulo 11: Control de calidad poblacional con PLINK 2
rule population_qc:
    input:
        vcf=get_input_vcf
    output:
        bed="results/gwas/{dataset}/qc.bed",
        bim="results/gwas/{dataset}/qc.bim",
        fam="results/gwas/{dataset}/qc.fam"
    params:
        prefix="results/gwas/{dataset}/qc",
        maf=lambda w: config["gwas"][w.dataset]["maf"],
        mac=lambda w: config["gwas"][w.dataset]["mac"],
        mind=lambda w: config["gwas"][w.dataset]["mind"],
        geno=lambda w: config["gwas"][w.dataset]["geno"]
    shell:
        """
        mkdir -p results/gwas/{wildcards.dataset}
        plink2 \
            --vcf {input.vcf} \
            --allow-extra-chr \
            --chr-set 16 no-xy no-mt \
            --snps-only just-acgt \
            --max-alleles 2 \
            --maf {params.maf} \
            --mac {params.mac} \
            --mind {params.mind} \
            --geno {params.geno} \
            --set-all-var-ids '@:#:$r:$a' \
            --make-bed \
            --out {params.prefix}
        """

# Módulo 12: LD pruning y Análisis de Componentes Principales (PCA)
rule pca:
    input:
        bed="results/gwas/{dataset}/qc.bed",
        bim="results/gwas/{dataset}/qc.bim",
        fam="results/gwas/{dataset}/qc.fam"
    output:
        prune_in="results/gwas/{dataset}/ld.prune.in",
        eigenvec="results/gwas/{dataset}/pca.eigenvec",
        eigenval="results/gwas/{dataset}/pca.eigenval"
    params:
        bfile="results/gwas/{dataset}/qc",
        ld_prefix="results/gwas/{dataset}/ld",
        pca_prefix="results/gwas/{dataset}/pca"
    shell:
        """
        NSAMP=$(wc -l < {input.fam})
        LD_FLAG=""
        if [ "$NSAMP" -lt 50 ]; then LD_FLAG="--bad-ld"; fi
        plink2 \
            --bfile {params.bfile} \
            --allow-extra-chr \
            --chr-set 16 no-xy no-mt \
            $LD_FLAG \
            --indep-pairwise 50 5 0.2 \
            --out {params.ld_prefix}
        NPCS=$(( NSAMP - 1 ))
        if [ "$NPCS" -gt 10 ]; then NPCS=10; fi
        if [ "$NPCS" -lt 1 ]; then NPCS=1; fi
        FREQ_FLAG=""
        if [ "$NSAMP" -lt 50 ]; then
            plink2 --bfile {params.bfile} --allow-extra-chr --chr-set 16 no-xy no-mt --freq --out {params.pca_prefix}
            FREQ_FLAG="--read-freq {params.pca_prefix}.afreq"
        fi
        plink2 \
            --bfile {params.bfile} \
            --allow-extra-chr \
            --chr-set 16 no-xy no-mt \
            $FREQ_FLAG \
            --extract {output.prune_in} \
            --pca $NPCS \
            --out {params.pca_prefix}
        """

# Módulo 13: Integración y validación estricta genotipo-fenotipo-covariables
rule match_samples:
    input:
        fam="results/gwas/{dataset}/qc.fam",
        eigenvec="results/gwas/{dataset}/pca.eigenvec",
        mapping=get_mapping_file,
        pheno_matrix="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    output:
        matched="results/gwas/{dataset}/matched_samples.tsv",
        excluded="results/gwas/{dataset}/excluded_samples.tsv",
        pheno_plink="results/gwas/{dataset}/phenotypes.plink.tsv",
        covar_plink="results/gwas/{dataset}/covariates.plink.tsv",
        report="results/gwas/{dataset}/sample_matching_report.tsv"
    params:
        pheno_col=config["phenotype_column"],
        n_pcs=lambda w: config["gwas"][w.dataset]["n_pcs"]
    script:
        "../scripts/match_samples.py"

# Módulo 14: GWAS mediante regresión lineal ajustada por componentes principales
rule gwas:
    input:
        bed="results/gwas/{dataset}/qc.bed",
        bim="results/gwas/{dataset}/qc.bim",
        fam="results/gwas/{dataset}/qc.fam",
        pheno="results/gwas/{dataset}/phenotypes.plink.tsv",
        covar="results/gwas/{dataset}/covariates.plink.tsv",
        report="results/gwas/{dataset}/sample_matching_report.tsv"
    output:
        glm="results/gwas/{dataset}/assoc.Phenotype.glm.linear"
    params:
        bfile="results/gwas/{dataset}/qc",
        out_prefix="results/gwas/{dataset}/assoc"
    shell:
        """
        NROWS=$(tail -n +2 {input.pheno} | wc -l)
        if [ "$NROWS" -le 2 ]; then
            printf "#CHROM\tPOS\tID\tREF\tALT\tA1\tA1_FREQ\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP\n" > {output.glm}
            exit 0
        fi
        NCOLS=$(head -n 1 {input.covar} | wc -w)
        if [ "$NCOLS" -gt 2 ]; then
            plink2 \
                --bfile {params.bfile} \
                --allow-extra-chr \
                --chr-set 16 no-xy no-mt \
                --pheno {input.pheno} \
                --pheno-name Phenotype \
                --covar {input.covar} \
                --glm hide-covar cols=chrom,pos,ref,alt,a1freq,nobs,beta,se,tz,p \
                --out {params.out_prefix}
        else
            plink2 \
                --bfile {params.bfile} \
                --allow-extra-chr \
                --chr-set 16 no-xy no-mt \
                --pheno {input.pheno} \
                --pheno-name Phenotype \
                --glm allow-no-covars cols=chrom,pos,ref,alt,a1freq,nobs,beta,se,tz,p \
                --out {params.out_prefix}
        fi
        """

# Módulo 15: Visualización de resultados e interpretación biológica
rule report_results:
    input:
        glm="results/gwas/{dataset}/assoc.Phenotype.glm.linear",
        eigenvec="results/gwas/{dataset}/pca.eigenvec",
        eigenval="results/gwas/{dataset}/pca.eigenval",
        pheno="results/gwas/{dataset}/phenotypes.plink.tsv",
        annot=get_annot_file
    output:
        gwas_tsv="results/gwas/{dataset}/gwas_results.tsv",
        top10_tsv="results/gwas/{dataset}/top10_variants_annotated.tsv",
        manhattan="results/gwas/{dataset}/manhattan_plot.png",
        qq="results/gwas/{dataset}/qq_plot.png",
        pca="results/gwas/{dataset}/pca_plot.png",
        boxplot="results/gwas/{dataset}/top_variant_boxplot.png",
        summary="results/gwas/{dataset}/gwas_summary_report.txt"
    params:
        bfile="results/gwas/{dataset}/qc"
    script:
        "../scripts/report_gwas.py"
