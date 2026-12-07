import gzip
import os
import subprocess
from collections import Counter
import pandas as pd
import yaml

with open("config/config.yaml") as f:
    cfg = yaml.safe_load(f)

os.makedirs("data/published", exist_ok=True)

raw_vcf = snakemake.input.raw_vcf
out_vcf = snakemake.output.vcf
out_map = snakemake.output.mapping
threads = snakemake.threads

# 1. Leer matriz de fenotipos y conservar valores válidos (no NA)
pheno_df = pd.read_csv("data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz", sep="\t", index_col=0)
pheno_col = cfg["phenotype_column"] if cfg["phenotype_column"] in pheno_df.columns else pheno_df.columns[0]
valid_pheno = pheno_df[pheno_col].dropna()
pheno_dict = {str(k).strip().upper(): (str(k).strip(), float(v)) for k, v in valid_pheno.items()}

# 2. Detectar cepas diploides (2n) directamente desde los genotipos de 1011Matrix.gvcf.gz
print("Analizando ploidía y muestras en 1011Matrix.gvcf.gz...")
samples = []
ploidy_counts = {}
records_read = 0

with gzip.open(raw_vcf, "rt") as fin:
    for line in fin:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            ploidy_counts = {s: Counter() for s in samples}
            continue
        fields = line.rstrip("\n").split("\t")[9:]
        for s, cell in zip(samples, fields):
            gt = cell.split(":", 1)[0]
            if gt not in (".", "./.", ".|.", "././."):
                alleles = gt.replace("|", "/").split("/")
                ploidy_counts[s][len(alleles)] += 1
        records_read += 1
        if records_read >= 2500:
            break

diploid_samples = []
for s in samples:
    if ploidy_counts[s]:
        modal_ploidy = ploidy_counts[s].most_common(1)[0][0]
        if modal_ploidy == 2:
            diploid_samples.append(s)

print(f"Total muestras en VCF: {len(samples)} | Cepas diploides (2n) detectadas: {len(diploid_samples)}")

# 3. Cruzar cepas diploides con fenotipos disponibles
eligible_rows = []
for s in diploid_samples:
    su = s.strip().upper()
    if su in pheno_dict:
        pheno_id, pheno_val = pheno_dict[su]
        eligible_rows.append({
            "canonical_id": s,
            "phenotype_id": pheno_id,
            "published_vcf_id": s,
            "phenotype_value": pheno_val
        })

map_df = pd.DataFrame(eligible_rows).drop_duplicates(subset=["canonical_id"]).sort_values("canonical_id")
if map_df.empty:
    raise ValueError("No se encontraron cepas diploides con fenotipo válido.")

map_df.to_csv(out_map, sep="\t", index=False)
samples_txt = "data/published/eligible_diploid_samples.txt"
map_df["published_vcf_id"].to_csv(samples_txt, index=False, header=False)
print(f"Cepas diploides elegibles con fenotipo: {len(map_df)}")

# 4. Renombrar chromosome1..chromosome16 -> NC_001133.9..NC_001148.4 y extraer SNPs bialélicos sin requerir índice (-t)
nc_list = [
    "NC_001133.9", "NC_001134.8", "NC_001135.5", "NC_001136.10",
    "NC_001137.3", "NC_001138.5", "NC_001139.9", "NC_001140.6",
    "NC_001141.2", "NC_001142.9", "NC_001143.9", "NC_001144.5",
    "NC_001145.3", "NC_001146.8", "NC_001147.6", "NC_001148.4"
]
rename_path = "data/published/chr_rename.txt"
chroms = []
with open(rename_path, "w") as rf:
    for i, nc in enumerate(nc_list, start=1):
        old_chr = f"chromosome{i}"
        rf.write(f"{old_chr}\t{nc}\n")
        chroms.append(old_chr)

regions_arg = ",".join(chroms)
print("Extrayendo SNPs bialélicos de cepas diploides y renombrando cromosomas (tarda ~1-2 min)...")
cmd = (
    f"bcftools view -S {samples_txt} -t {regions_arg} -v snps -m2 -M2 "
    f"--threads {threads} -Ou {raw_vcf} | "
    f"bcftools annotate -x INFO,^FORMAT/GT --rename-chrs {rename_path} --threads {threads} -Oz -o {out_vcf} && "
    f"bcftools index -t {out_vcf}"
)
subprocess.run(cmd, shell=True, check=True)
print(f"VCF publicado preparado exitosamente: {out_vcf}")
