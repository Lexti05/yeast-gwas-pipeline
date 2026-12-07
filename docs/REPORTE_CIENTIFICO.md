# Estudio de Asociación de Genoma Completo (GWAS) para la Tolerancia a Sulfato de Cobre en *Saccharomyces cerevisiae* mediante un Pipeline Automatizado en Snakemake

**Autor:** Saúl Alejandro Tinoco Ramos

**Programa:** Ingeniería en Informática — Programación Bioinformatica - Centro Universitario de Ciencias Exactas e Ingenierías (CUCEI), Universidad de Guadalajara  

**Fecha:** Diciembre de 2026  

---

## 1. Introducción

*Saccharomyces cerevisiae* constituye el organismo modelo eucariota de referencia para disectar la arquitectura genética de rasgos complejos gracias a su genoma compacto (~12.1 Mb en 16 cromosomas nucleares) y a la disponibilidad de colecciones genómicas y fenotípicas caracterizadas (Peter et al., 2018). La exposición a concentraciones elevadas de sulfato de cobre (CuSO4, 10 mM) genera estrés oxidativo por especies reactivas de oxígeno (ROS), peroxidación lipídica en membranas y daño proteico. Los estudios de asociación de genoma completo (**GWAS**) permiten identificar variantes naturales asociadas a la tolerancia cuantitativa frente a este estrés químico.

---

## 2. Objetivo

Desarrollar, validar y documentar un pipeline bioinformático modular, automatizado y reproducible en **Snakemake** capaz de procesar lecturas crudas pareadas (`FASTQ`) de *Saccharomyces cerevisiae* hasta la anotación funcional de variantes, la integración verificada con datos fenotípicos y la ejecución de análisis GWAS corregidos por estructura poblacional para identificar loci candidatos asociados a la tolerancia a CuSO4 (`YPDCUSO410MM`).

---

## 3. Datos

* **Genoma de referencia y anotación:** Ensamblaje oficial *Saccharomyces cerevisiae* **S288C R64 (RefSeq `GCF_000146045.2`)**, restringido a los 16 cromosomas nucleares (`NC_001133.9` a `NC_001148.4`) y su archivo de anotación `GFF3`.
* **Fenotipos y selección de muestras:** Matriz fenotípica normalizada del proyecto *1002 Yeast Genomes* (`phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`, rasgo `YPDCUSO410MM`). Tras cruzar los metadatos de ENA (`ERP014555`), la tabla oficial de cepas y los fenotipos, se identificaron **758 cepas diploides emparejadas**, seleccionando **10 cepas** para procesamiento completo desde `FASTQ` (**Experimento A**) y **971 cepas diploides** del catálogo publicado (`1011Matrix.gvcf.gz`) como cohorte poblacional (**Experimento B**):

| canonical_id | run_accession | ena_sample_accession | published_vcf_id | phenotype_value |
| --- | --- | --- | --- | --- |
| CRL | ERR1308952 | SAMEA3895813 | CRL | 0.973110 |
| BVH | ERR1309123 | SAMEA3895538 | BVH | 0.011008 |
| CAS | ERR1308926 | SAMEA3895558 | CAS | 0.956417 |
| BTD | ERR1308763 | SAMEA3895518 | BTD | 0.207403 |
| CMP | ERR1309443 | SAMEA3895748 | CMP | 0.104903 |
| BPG | ERR1308932 | SAMEA3895460 | BPG | 0.223948 |
| CMT | ERR1309134 | SAMEA3895751 | CMT | 1.320877 |
| AQM | ERR1308875 | SAMEA3895153 | AQM | 0.447298 |
| CMM | ERR1308706 | SAMEA3895746 | CMM | 0.088945 |
| CMC | ERR1309021 | SAMEA3895737 | CMC | 0.103376 |

---

## 4. Metodología

1. **Control de calidad y preprocesamiento (`fastp`):** Eliminación de adaptadores, recorte de bases con calidad `Phred < 20` y descarte de lecturas `< 50 pb`.
2. **Alineamiento y métricas (`BWA-MEM` y `SAMtools`):** Mapeo contra S288C R64, ordenamiento por coordenadas, indexado (`.bai`) y cálculo de estadísticas (`samtools flagstat`, `samtools coverage`).
3. **Llamado conjunto de variantes (`BCFtools mpileup/call`):** Llamado multi-muestra diploide (`-m -v`, `-d 250`) con etiquetas `AD,DP,GQ`.
4. **Normalización y filtrado (`BCFtools norm/view`):** Descomposición de sitios multialélicos, alineamiento izquierdo y filtrado estricto (`QUAL >= 30`, `DP >= 5`, `GQ >= 20`, `F_MISSING <= 0.10`, SNPs bialélicos).
5. **Anotación funcional (`SnpEff v5.4c`):** Base de datos personalizada `sacCer3_R64` construida a partir de RefSeq (`FASTA` + `GFF3`), clasificando consecuencias moleculares, impacto funcional y símbolos génicos oficiales en **SGD**.
6. **QC poblacional, PCA y GWAS (`PLINK 2 v2.0.0`):** Filtrado (`MAF >= 0.05`, `--geno 0.10`), poda por desequilibrio de ligamiento (`--indep-pairwise 50 5 0.2`), PCA y regresión lineal aditiva (`--glm hide-covar`) ajustada por componentes principales.

---

## 5. Arquitectura del Pipeline

* **Día 1 (`docs/dag_day1.svg` — 6 módulos):** Paralelización por muestra (`{sample}`) para descarga, `fastp`, `bwa mem` y `samtools`.
* **Día 2 (`docs/dag_day2.svg` — 9 módulos):** Agregación (*fan-in*) de los 10 archivos `.bam` hacia `joint_variant_calling`, filtrado, anotación funcional y gráficos resumen (`variant_filtering_plot.png`, `functional_consequences_plot.png`).
* **Día 3 (`docs/dag_day3.svg` — 15 módulos):** Ramas paralelas por cohorte (`population` y `exploratory`) con puntos de control de integridad (`match_samples`) previos al GWAS y reportes gráficos automatizados.
* ![DAG Día 1](dag_day1.svg)
![DAG Día 2](dag_day2.svg)
![DAG Día 3](dag_day3.svg)

---

## 6. Integración Genotipo–Fenotipo

El módulo `match_samples.py` ejecuta una intersección estricta 1-a-1 entre `.fam`, `.eigenvec` y la matriz fenotípica, verificando que no existan discrepancias antes de ejecutar `PLINK 2 --glm`:

| Cohorte | Genotipos post-QC | Fenotipos válidos | Covariables PCA | Intersección GWAS | Excluidos | Estado |
| --- | --- | --- | --- | --- | --- | --- |
| `population` | 971 | 971 | 971 (3 PCs) | 971 | 0 | PASSED |
| `exploratory` | 10 | 971 | 10 (2 PCs) | 10 | 0 | PASSED |

---

## 7. Resultados

### 7.1 Filtrado y anotación funcional de variantes (10 cepas)
El llamado conjunto generó **`248,196` registros crudos**, de los cuales **`205,233` SNPs bialélicos** superaron los filtros de calidad (`results/variants/variant_filtering_plot.png`). La anotación con `SnpEff` (`results/variants/functional_consequences_plot.png`) mostró la siguiente distribución por impacto:

| Impacto funcional | Variantes anotadas |
| --- | --- |
| `MODIFIER` | 76,362 |
| `LOW` | 75,773 |
| `MODERATE` | 52,559 |
| `HIGH` | 539 |

### 7.2 GWAS Exploratorio (Experimento A, n = 10 cepas)
Se evaluaron **`198,335` SNPs** ajustados por 2 PCs (umbral Bonferroni `2.521e-7`, `lambda_GC = 0.4622`). Ninguna variante superó el umbral estricto de Bonferroni; el locus prioritario fue `NC_001147.6:697884:G:C` aguas arriba de **`THI72`** (`BETA = 0.4958`, `P = 2.56e-4`).

### 7.3 GWAS Poblacional (Experimento B, n = 971 cepas diploides)
Se evaluaron **`102,516` SNPs** ajustados por 3 PCs (umbral Bonferroni `4.877e-7`, `lambda_GC = 2.9586`), identificando **486 variantes significativas** (`manhattan_plot.png`, `qq_plot.png`, `pca_plot.png`, `top_variant_boxplot.png`):

| SNP_ID | SGD_Gene | Consequence | Impact | BETA | P | SIGNIFICANT_BONF |
| --- | --- | --- | --- | --- | --- | --- |
| NC_001145.3:915009:T:A | ADH6 (YMR318C) | upstream_gene_variant | MODIFIER | -0.168342 | 1.297860e-17 | True |
| NC_001146.8:179537:C:G | MPA43 (YNL249C) | missense_variant | MODERATE | -0.199586 | 2.850100e-16 | True |
| NC_001138.5:76160:G:A | RIM15 (YFL033C) | upstream_gene_variant | MODIFIER | -0.218822 | 7.887650e-15 | True |
| NC_001142.9:66411:A:G | UBP12 (YJL197W) | synonymous_variant | LOW | 0.188650 | 2.788050e-14 | True |
| NC_001146.8:300017:T:C | RHO5 (YNL180C) | synonymous_variant | LOW | 0.195809 | 3.735650e-14 | True |
| NC_001145.3:915455:T:G | ADH6 (YMR318C) | upstream_gene_variant | MODIFIER | -0.151291 | 7.210140e-14 | True |
| NC_001147.6:352665:A:G | AUS1 (YOR011W) | missense_variant | MODERATE | 0.179521 | 1.384170e-13 | True |
| NC_001148.4:818228:G:A | LOA1 (YPR139C) | upstream_gene_variant | MODIFIER | 0.124965 | 1.549540e-13 | True |
| NC_001143.9:584994:G:A | VPS501 (YKR078W) | missense_variant | MODERATE | -0.210908 | 3.403970e-13 | True |
| NC_001147.6:354233:A:G | YNCO0013C | upstream_gene_variant | MODIFIER | 0.179340 | 5.145010e-13 | True |

![Filtrado de variantes](../results/variants/variant_filtering_plot.png)
![Consecuencias funcionales](../results/variants/functional_consequences_plot.png)
![PCA poblacional](../results/gwas/population/pca_plot.png)
![Manhattan plot](../results/gwas/population/manhattan_plot.png)
![QQ plot](../results/gwas/population/qq_plot.png)
![Genotipo vs Fenotipo](../results/gwas/population/top_variant_boxplot.png)

---

## 8. Discusión

* **`ADH6` (`YMR318C`, Cromosoma XIII — `p = 1.30e-17`, `BETA = -0.168`):** Alcohol deshidrogenasa dependiente de NADPH implicada en la detoxificación de aldehídos de peroxidación lipídica y mantenimiento del balance redox NADPH/NADP+ frente al estrés oxidativo catalizado por cobre.
* **`RIM15` (`YFL033C`, Cromosoma VI — `p = 7.89e-15`, `BETA = -0.219`):** Quinasa reguladora que integra las rutas TORC1/PKA/Sch9 para activar los factores de transcripción de respuesta general al estrés (`Msn2p/Msn4p` y `Gis1p`).
* **`AUS1` (`YOR011W`, Cromosoma XV — variante *missense*, `p = 1.38e-13`, `BETA = +0.180`):** Transportador ABC de esteroles esencial para preservar la estabilidad de la membrana plasmática ante el daño oxidativo por Cu2+.
* **`MPA43` (`YNL249C`, *missense*, `p = 2.85e-16`) y `UBP12` (`YJL197W`, `p = 2.79e-14`):** Relacionados con homeostasis mitocondrial y deubiquitinación proteasomal de proteínas oxidadas.
* **Potencia estadística y estructura poblacional:** El contraste entre `n = 10` (`lambda_GC = 0.462`, sin hits Bonferroni) y `n = 971` (486 hits, `lambda_GC = 2.959`) demuestra tanto el efecto determinante del tamaño muestral como la fuerte estructura clonal de *S. cerevisiae*, refinable en futuros análisis mediante modelos lineales mixtos (LMM).

---

## 9. Conclusiones

1. Se implementó y validó un pipeline reproducible de **15 módulos en Snakemake** que automatiza el procesamiento desde lecturas crudas `FASTQ` hasta GWAS en *Saccharomyces cerevisiae*.
2. La verificación automatizada (`match_samples.py`) garantizó una correspondencia genotipo-fenotipo del 100% sin discordancias en ambas cohortes (`n = 10` y `n = 971`).
3. Se identificaron **486 variantes significativas** asociadas a la tolerancia a CuSO4 (10 mM), destacando **`ADH6`**, **`RIM15`**, **`AUS1`** y **`MPA43`** como candidatos prioritarios.

---

## 10. Referencias

1. Peter, J., et al. (2018). Genome evolution across 1,011 *Saccharomyces cerevisiae* isolates. *Nature*, 556(7701), 339–344.
2. Mölder, F., et al. (2021). Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.
3. Chang, C. C., et al. (2015). Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience*, 4(1), s13742-015-0047-8.
4. Danecek, P., et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*, 10(2), giab008.
5. Cingolani, P., et al. (2012). A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly*, 6(2), 80–92.
