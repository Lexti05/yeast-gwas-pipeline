import os
import pandas as pd

fam_path = snakemake.input.fam
eigenvec_path = snakemake.input.eigenvec
mapping_path = snakemake.input.mapping
pheno_matrix_path = snakemake.input.pheno_matrix
pheno_col = snakemake.params.pheno_col
max_pcs = int(snakemake.params.n_pcs)
dataset_name = snakemake.wildcards.dataset

out_matched = snakemake.output.matched
out_excluded = snakemake.output.excluded
out_pheno = snakemake.output.pheno_plink
out_covar = snakemake.output.covar_plink
out_report = snakemake.output.report

os.makedirs(os.path.dirname(out_matched), exist_ok=True)

# 1. Leer identificadores genómicos definitivos post-QC (.fam de PLINK)
fam_df = pd.read_csv(
    fam_path, sep=r"\s+", header=None,
    names=["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"]
)
fam_df["FID"] = fam_df["FID"].astype(str)
fam_df["IID"] = fam_df["IID"].astype(str)

if fam_df["IID"].duplicated().any():
    dups = fam_df[fam_df["IID"].duplicated()]["IID"].tolist()
    raise ValueError(f"[VALIDACIÓN FALLIDA - {dataset_name}] IDs duplicados en genotipos (.fam): {dups}")

geno_df = fam_df[["FID", "IID"]].copy()
geno_df["vcf_sample_id"] = geno_df["IID"]

# 2. Leer tabla de correspondencia (sample_id_mapping.tsv)
map_df = pd.read_csv(mapping_path, sep="\t")
map_df["canonical_id"] = map_df["canonical_id"].astype(str)
map_df["phenotype_id"] = map_df["phenotype_id"].astype(str)

if map_df["canonical_id"].duplicated().any() or map_df["phenotype_id"].duplicated().any():
    raise ValueError(f"[VALIDACIÓN FALLIDA - {dataset_name}] Identificadores duplicados en {mapping_path}")

# 3. Leer matriz fenotípica original y reorganizar por phenotype_id
raw_pheno = pd.read_csv(pheno_matrix_path, sep="\t", index_col=0)
if pheno_col not in raw_pheno.columns:
    pheno_col = raw_pheno.columns[0]

pheno_df = pd.DataFrame({
    "phenotype_id": raw_pheno.index.astype(str).str.strip(),
    "Phenotype": pd.to_numeric(raw_pheno[pheno_col], errors="coerce")
})
if pheno_df["phenotype_id"].duplicated().any():
    raise ValueError(f"[VALIDACIÓN FALLIDA - {dataset_name}] phenotype_id duplicados en matriz fenotípica")

# 4. Leer covariables de PCA (.eigenvec de PLINK 2)
cov_raw = pd.read_csv(eigenvec_path, sep=r"\s+")
if "#IID" in cov_raw.columns:
    cov_raw = cov_raw.rename(columns={"#IID": "IID"})
if "#FID" in cov_raw.columns:
    cov_raw = cov_raw.rename(columns={"#FID": "FID"})
if "FID" not in cov_raw.columns:
    cov_raw.insert(0, "FID", "0")

cov_raw["FID"] = cov_raw["FID"].astype(str)
cov_raw["IID"] = cov_raw["IID"].astype(str)

if cov_raw["IID"].duplicated().any():
    raise ValueError(f"[VALIDACIÓN FALLIDA - {dataset_name}] IDs duplicados en covariables PCA (.eigenvec)")

pc_cols = [c for c in cov_raw.columns if c.startswith("PC")]
cov_df = cov_raw[["FID", "IID"] + pc_cols].copy()

# 5. Uniones estrictas 1-a-1 mediante merge(..., validate="one_to_one")
step1 = pd.merge(
    geno_df, map_df[["canonical_id", "phenotype_id"]],
    left_on="vcf_sample_id", right_on="canonical_id",
    how="left", validate="one_to_one"
)
step2 = pd.merge(
    step1, pheno_df,
    on="phenotype_id", how="left", validate="one_to_one"
)
merged = pd.merge(
    step2, cov_df,
    on=["FID", "IID"], how="left", validate="one_to_one"
)

# 6. Identificar muestras válidas vs excluidas (S_GWAS = S_genotypes ∩ S_phenotypes ∩ S_covariates)
excluded_records = []
valid_mask = []

for _, row in merged.iterrows():
    reasons = []
    if pd.isna(row["canonical_id"]):
        reasons.append("Sin correspondencia en tabla de mapeo")
    if pd.isna(row["Phenotype"]):
        reasons.append("Fenotipo faltante (NA) o no encontrado")
    if pc_cols and pd.isna(row[pc_cols[0]]):
        reasons.append("Covariables PCA faltantes")

    if reasons:
        valid_mask.append(False)
        excluded_records.append({
            "sample_id": row["IID"],
            "phenotype_id": row["phenotype_id"] if pd.notna(row["phenotype_id"]) else "NA",
            "reason": "; ".join(reasons)
        })
    else:
        valid_mask.append(True)

matched_df = merged[valid_mask].copy()
excluded_df = pd.DataFrame(excluded_records, columns=["sample_id", "phenotype_id", "reason"])

# Ajustar número de PCs según grados de libertad disponibles (N > K + 3)
n_final = len(matched_df)
if n_final < 2:
    raise ValueError(f"[VALIDACIÓN FALLIDA - {dataset_name}] Cohorte final insuficiente para GWAS: {n_final} muestras")

effective_pcs = min(max_pcs, len(pc_cols), max(0, n_final - 4))
selected_pcs = pc_cols[:effective_pcs]

# 7. Guardar archivos oficiales para PLINK 2
pheno_plink = matched_df[["FID", "IID", "Phenotype"]].copy()
covar_plink = matched_df[["FID", "IID"] + selected_pcs].copy()

# Validación cruzada final antes de autorizar el GWAS
assert list(pheno_plink["FID"]) == list(covar_plink["FID"]), "Desalineación en FID"
assert list(pheno_plink["IID"]) == list(covar_plink["IID"]), "Desalineación en IID"
assert not pheno_plink["Phenotype"].isna().any(), "Existen fenotipos NA en archivo final"

matched_out_df = matched_df[["FID", "IID", "canonical_id", "phenotype_id", "Phenotype"] + selected_pcs]
matched_out_df.to_csv(out_matched, sep="\t", index=False)
excluded_df.to_csv(out_excluded, sep="\t", index=False)
pheno_plink.to_csv(out_pheno, sep="\t", index=False)
covar_plink.to_csv(out_covar, sep="\t", index=False)

report_df = pd.DataFrame([
    {"Metric": "Dataset", "Value": dataset_name},
    {"Metric": "S_genotypes (post-QC .fam)", "Value": len(geno_df)},
    {"Metric": "S_phenotypes (valid non-NA)", "Value": int(pheno_df["Phenotype"].notna().sum())},
    {"Metric": "S_covariates (.eigenvec)", "Value": len(cov_df)},
    {"Metric": "S_GWAS (final intersection)", "Value": n_final},
    {"Metric": "Excluded samples", "Value": len(excluded_df)},
    {"Metric": "PC covariates included", "Value": effective_pcs},
    {"Metric": "Validation status", "Value": "PASSED"}
])
report_df.to_csv(out_report, sep="\t", index=False)

print(f"\n=== Reporte de integración ({dataset_name}) ===")
print(report_df.to_string(index=False))
