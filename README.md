# Pipeline Reproducible FASTQ-to-GWAS en *Saccharomyces cerevisiae*

Pipeline automatizado en **Snakemake** (15 módulos) para procesar lecturas WGS pareadas (`FASTQ`) de *Saccharomyces cerevisiae* (referencia **S288C R64 / `GCF_000146045.2`**) hasta estudios **GWAS** sobre tolerancia a sulfato de cobre (**`YPDCUSO410MM`**, 10 mM CuSO4).

## Arquitectura y DAGs Acumulados

1. **Día 1 (`docs/dag_day1.svg` — 6 módulos):** Preparación de manifiestos (`prepare_samples`), descarga e indexado de referencia (`download_reference`, `index_reference`), descarga ENA/SRA (`download_fastq`), control de calidad (`fastp`) y alineamiento (`bwa_align`, `bam_qc`).
2. **Día 2 (`docs/dag_day2.svg` — 9 módulos):** Llamado conjunto diploide (`joint_variant_calling` con `bcftools`), filtrado (`filter_variants`), anotación funcional (`annotate_variants` con `SnpEff`), extracción tabular (`extract_annotations`) y gráficos (`plot_variant_metrics`).
3. **Día 3 (`docs/dag_day3.svg` — 15 módulos):** QC poblacional (`population_qc` en `PLINK 2`), poda por LD y PCA (`pca`), validación 1-a-1 genotipo-fenotipo (`match_samples`), anotación poblacional (`annotate_published_variants`), regresión GWAS (`gwas`) y generación de reportes (`report_results`).

## Instalación y Ejecución

```bash
conda env create -f environments/environment.yml
conda activate yeast_gwas
snakemake --dry-run
snakemake --cores 4
```

## Estructura del Repositorio

```text
yeast-gwas-pipeline/
├── README.md
├── .gitignore
├── config/
│   ├── config.yaml
│   ├── samples.tsv
│   └── sample_id_mapping.tsv
├── workflow/
│   ├── Snakefile
│   ├── rules/
│   └── scripts/
├── environments/
│   └── environment.yml
├── docs/
│   ├── dag_day1.svg
│   ├── dag_day2.svg
│   ├── dag_day3.svg
│   └── REPORTE_CIENTIFICO.md
└── results/
    ├── qc/
    ├── bam/
    ├── variants/
    └── gwas/
        ├── exploratory/
        └── population/
```

## Resultados Principales

* **Cohorte secuenciada (Experimento A, n = 10):** `248,196` registros crudos filtrados a **`205,233` SNPs bialélicos** (`539` HIGH, `52,559` MODERATE, `75,773` LOW, `76,362` MODIFIER).
* **Cohorte poblacional (Experimento B, n = 971):** `102,516` SNPs evaluados; **486 variantes significativas** tras corrección de Bonferroni (`p <= 4.88e-7`).
* **Genes candidatos principales:** `ADH6` (`YMR318C`, `p = 1.30e-17`), `MPA43` (`YNL249C`, `p = 2.85e-16`), `RIM15` (`YFL033C`, `p = 7.89e-15`), `UBP12` (`YJL197W`, `p = 2.79e-14`), `RHO5` (`YNL180C`, `p = 3.74e-14`) y `AUS1` (`YOR011W`, `p = 1.38e-13`).