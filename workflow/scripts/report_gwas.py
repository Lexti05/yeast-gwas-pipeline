import os
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

glm_raw_path = snakemake.input.glm
eigenvec_path = snakemake.input.eigenvec
eigenval_path = snakemake.input.eigenval
pheno_path = snakemake.input.pheno
annot_path = snakemake.input.annot
bfile_prefix = snakemake.params.bfile
dataset_name = snakemake.wildcards.dataset

out_gwas = snakemake.output.gwas_tsv
out_top10 = snakemake.output.top10_tsv
out_manhattan = snakemake.output.manhattan
out_qq = snakemake.output.qq
out_pca = snakemake.output.pca
out_box = snakemake.output.boxplot
out_summary = snakemake.output.summary

os.makedirs(os.path.dirname(out_gwas), exist_ok=True)

cols_out = ["CHROM", "POS", "SNP_ID", "REF", "ALT", "Effect_Allele", "N", "BETA", "SE", "P", "NEG_LOG10_P", "BONFERRONI_ALPHA", "SIGNIFICANT_BONF"]

nc_info = [
    ("NC_001133.9", 1, "I"), ("NC_001134.8", 2, "II"), ("NC_001135.5", 3, "III"), ("NC_001136.10", 4, "IV"),
    ("NC_001137.3", 5, "V"), ("NC_001138.5", 6, "VI"), ("NC_001139.9", 7, "VII"), ("NC_001140.6", 8, "VIII"),
    ("NC_001141.2", 9, "IX"), ("NC_001142.9", 10, "X"), ("NC_001143.9", 11, "XI"), ("NC_001144.5", 12, "XII"),
    ("NC_001145.3", 13, "XIII"), ("NC_001146.8", 14, "XIV"), ("NC_001147.6", 15, "XV"), ("NC_001148.4", 16, "XVI")
]
nc_to_num = {nc: num for nc, num, _ in nc_info}
num_to_rom = {num: rom for _, num, rom in nc_info}

# 1. Leer resultados de PLINK 2 --glm
df = pd.read_csv(glm_raw_path, sep="\t")
df = df.rename(columns={"#CHROM": "CHROM", "A1": "Effect_Allele", "OBS_CT": "N"})
if "TEST" in df.columns:
    df = df[df["TEST"] == "ADD"].copy()

df["P"] = pd.to_numeric(df["P"], errors="coerce")
df["BETA"] = pd.to_numeric(df["BETA"], errors="coerce")
df["SE"] = pd.to_numeric(df["SE"], errors="coerce")
df = df.dropna(subset=["P"]).copy()
df = df[df["P"] > 0].copy()

if len(df) == 0:
    pd.DataFrame(columns=cols_out).to_csv(out_gwas, sep="\t", index=False)
    pd.DataFrame(columns=["SNP_ID", "CHROM", "POS", "REF", "ALT", "Effect_Allele", "N", "BETA", "SE", "P", "SIGNIFICANT_BONF", "Gene", "SGD_Gene", "Consequence", "Impact"]).to_csv(out_top10, sep="\t", index=False)
    for p in [out_manhattan, out_qq, out_pca, out_box]:
        plt.figure(figsize=(6, 4), dpi=150)
        plt.text(0.5, 0.5, f"Muestra insuficiente en '{dataset_name}'\npara regresión GWAS (N < 3)", ha="center", va="center")
        plt.axis("off")
        plt.savefig(p)
        plt.close()
    with open(out_summary, "w") as sf:
        sf.write(f"=== RESUMEN GWAS ({dataset_name.upper()}) ===\nCohorte insuficiente (N < 3) para grados de libertad de regresión lineal.\n")
    raise SystemExit(0)

df["SNP_ID"] = df["CHROM"].astype(str) + ":" + df["POS"].astype(str) + ":" + df["REF"].astype(str) + ":" + df["ALT"].astype(str)
df["CHR_NUM"] = df["CHROM"].map(nc_to_num).fillna(0).astype(int)
df = df.sort_values(["CHR_NUM", "POS"]).reset_index(drop=True)

# 2. Corrección de Bonferroni
M_evaluated = len(df)
alpha_bonf = 0.05 / M_evaluated if M_evaluated > 0 else 1.0
neglog_bonf = -np.log10(alpha_bonf) if alpha_bonf > 0 else 6.0

df["NEG_LOG10_P"] = -np.log10(df["P"])
df["BONFERRONI_ALPHA"] = alpha_bonf
df["SIGNIFICANT_BONF"] = df["P"] <= alpha_bonf

df[cols_out].to_csv(out_gwas, sep="\t", index=False)

# 3. Gráfica PCA
eigvec = pd.read_csv(eigenvec_path, sep=r"\s+").rename(columns={"#IID": "IID", "#FID": "FID"})
eigval = pd.read_csv(eigenval_path, header=None)[0].tolist()
pheno_df = pd.read_csv(pheno_path, sep="\t")
eigvec["IID"] = eigvec["IID"].astype(str)
pheno_df["IID"] = pheno_df["IID"].astype(str)
pca_merged = pd.merge(eigvec, pheno_df, on="IID", how="inner")

tot_var = sum(eigval) if sum(eigval) > 0 else 1.0
pc1_pct = (eigval[0] / tot_var) * 100 if len(eigval) >= 1 else 0
pc2_pct = (eigval[1] / tot_var) * 100 if len(eigval) >= 2 else 0

plt.figure(figsize=(8, 6), dpi=150)
if "PC2" in pca_merged.columns and len(pca_merged) > 0:
    sc = plt.scatter(pca_merged["PC1"], pca_merged["PC2"], c=pca_merged["Phenotype"], cmap="viridis", s=55, alpha=0.85, edgecolors="k", linewidths=0.4)
    plt.colorbar(sc, label="Fenotipo (crecimiento normalizado)")
    plt.ylabel(f"PC2 ({pc2_pct:.2f}% varianza)")
else:
    plt.scatter(pca_merged["PC1"], np.zeros(len(pca_merged)), c=pca_merged["Phenotype"], cmap="viridis", s=70)
    plt.ylabel("PC2 (N/A)")
plt.xlabel(f"PC1 ({pc1_pct:.2f}% varianza)")
plt.title(f"Análisis de Componentes Principales (PCA) — {dataset_name} (n={len(pca_merged)})")
plt.grid(alpha=0.25)
plt.tight_layout()
plt.savefig(out_pca)
plt.close()

# 4. Manhattan Plot (16 cromosomas nucleares)
plt.figure(figsize=(13, 5.5), dpi=150)
colors = ["#1f77b4", "#ff7f0e"]
x_offset = 0
xticks = []
xticklabels = []

for chr_num in range(1, 17):
    sub = df[df["CHR_NUM"] == chr_num]
    if sub.empty:
        continue
    pos_cum = sub["POS"] + x_offset
    plt.scatter(pos_cum, sub["NEG_LOG10_P"], c=colors[(chr_num - 1) % 2], s=10, alpha=0.8)
    mid = x_offset + (sub["POS"].max() + sub["POS"].min()) / 2
    xticks.append(mid)
    xticklabels.append(num_to_rom[chr_num])
    x_offset += sub["POS"].max() + 50000

plt.axhline(neglog_bonf, color="red", linestyle="--", linewidth=1.2, label=f"Bonferroni α={alpha_bonf:.2e} (-log10 p={neglog_bonf:.2f})")
plt.xticks(xticks, xticklabels)
plt.xlabel("Cromosoma nuclear (S. cerevisiae S288C)")
plt.ylabel(r"$-\log_{10}(p)$")
plt.title(f"Manhattan Plot — GWAS ({dataset_name}, M={M_evaluated:,} SNPs)")
plt.legend(loc="upper right")
plt.grid(axis="y", alpha=0.25)
plt.tight_layout()
plt.savefig(out_manhattan)
plt.close()

# 5. QQ Plot y factor de inflación genómica (lambda_GC)
obs_p = np.sort(df["P"].values)
n_p = len(obs_p)
exp_p = (np.arange(1, n_p + 1) - 0.5) / n_p
obs_log = -np.log10(obs_p)
exp_log = -np.log10(exp_p)

try:
    from scipy.stats import chi2
    chisq = chi2.isf(obs_p, df=1)
    lambda_gc = float(np.median(chisq) / chi2.ppf(0.5, df=1)) if n_p > 0 else 1.0
except Exception:
    lambda_gc = float(np.median(obs_log) / np.median(exp_log)) if n_p > 0 else 1.0

plt.figure(figsize=(6, 6), dpi=150)
plt.scatter(exp_log, obs_log, s=12, alpha=0.75, color="#2b5c8f")
max_val = max(exp_log.max(), obs_log.max()) * 1.05
plt.plot([0, max_val], [0, max_val], color="red", linestyle="--", linewidth=1.2, label="Nula esperada (y = x)")
plt.xlabel(r"$-\log_{10}(p)$ esperado")
plt.ylabel(r"$-\log_{10}(p)$ observado")
plt.title(f"QQ Plot — {dataset_name} (λ_GC = {lambda_gc:.3f})")
plt.legend(loc="upper left")
plt.grid(alpha=0.25)
plt.tight_layout()
plt.savefig(out_qq)
plt.close()

# 6. Top 10 variantes y cruce con anotación funcional + nombres oficiales SGD
top10 = df.sort_values("P", ascending=True).head(10).copy()
annot_df = pd.read_csv(annot_path, sep="\t")
top10_annot = pd.merge(
    top10[["SNP_ID", "CHROM", "POS", "REF", "ALT", "Effect_Allele", "N", "BETA", "SE", "P", "SIGNIFICANT_BONF"]],
    annot_df[["Variant_ID", "Gene", "Consequence", "Impact"]],
    left_on="SNP_ID", right_on="Variant_ID", how="left"
).drop(columns=["Variant_ID"])
top10_annot["Gene"] = top10_annot["Gene"].fillna("INTERGENIC")
top10_annot["Consequence"] = top10_annot["Consequence"].fillna("intergenic_region")
top10_annot["Impact"] = top10_annot["Impact"].fillna("MODIFIER")

rna_to_gene = {}
if os.path.exists("data/ref/annotation.gff3"):
    with open("data/ref/annotation.gff3") as gf:
        for line in gf:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            for key in ("Name", "ID", "transcript_id"):
                val = attrs.get(key, "")
                if val.startswith("NM_") or val.startswith("rna-NM_"):
                    clean = val.replace("rna-", "")
                    gene = attrs.get("gene", attrs.get("locus_tag", clean))
                    locus = attrs.get("locus_tag", "")
                    rna_to_gene[clean] = f"{gene} ({locus})" if locus and gene != locus else gene

def map_sgd_gene(g):
    g = str(g)
    if g.startswith("exon-"):
        nm = g.replace("exon-", "").rsplit("-", 1)[0]
        return rna_to_gene.get(nm, g)
    return g

top10_annot["SGD_Gene"] = top10_annot["Gene"].apply(map_sgd_gene)
top10_annot.to_csv(out_top10, sep="\t", index=False)

# 7. Boxplot fenotipo vs genotipo para el SNP líder
lead_snp = top10.iloc[0]
lead_id = lead_snp["SNP_ID"]
raw_out = f"results/gwas/{dataset_name}/lead_snp_gt"
subprocess.run(
    f"plink2 --bfile {bfile_prefix} --allow-extra-chr --chr-set 16 no-xy no-mt "
    f"--snp {lead_id} --export A --out {raw_out}",
    shell=True, check=True
)
raw_gt = pd.read_csv(f"{raw_out}.raw", sep=r"\s+")
raw_gt["IID"] = raw_gt["IID"].astype(str)
gt_col = raw_gt.columns[-1]
box_df = pd.merge(pheno_df, raw_gt[["IID", gt_col]], on="IID", how="inner").dropna()

gt_labels = {0: "0/0 (Hom Ref)", 1: "0/1 (Het)", 2: "1/1 (Hom Alt)"}
box_df["Genotype_Label"] = box_df[gt_col].round().astype(int).map(gt_labels)

plt.figure(figsize=(7, 5.5), dpi=150)
order = [lbl for lbl in ["0/0 (Hom Ref)", "0/1 (Het)", "1/1 (Hom Alt)"] if lbl in box_df["Genotype_Label"].values]
groups = [box_df[box_df["Genotype_Label"] == lbl]["Phenotype"].values for lbl in order]
try:
    plt.boxplot(groups, tick_labels=order, patch_artist=True, boxprops=dict(facecolor="#a6cee3", alpha=0.8))
except TypeError:
    plt.boxplot(groups, labels=order, patch_artist=True, boxprops=dict(facecolor="#a6cee3", alpha=0.8))

for idx, vals in enumerate(groups, start=1):
    jitter = np.random.normal(0, 0.04, size=len(vals))
    plt.scatter(np.repeat(idx, len(vals)) + jitter, vals, color="#1f78b4", alpha=0.75, s=28)
plt.xlabel(f"Genotipo en {lead_id}")
plt.ylabel("Fenotipo cuantitativo")
plt.title(f"Distribución fenotípica por genotipo — SNP líder ({dataset_name})\np = {lead_snp['P']:.3e}, β = {lead_snp['BETA']:.3f}")
plt.grid(axis="y", alpha=0.25)
plt.tight_layout()
plt.savefig(out_box)
plt.close()

# 8. Resumen interpretativo automático
n_sig = int(df["SIGNIFICANT_BONF"].sum())
status_text = (
    f"Se identificaron {n_sig} variantes estadísticamente significativas tras Bonferroni (p <= {alpha_bonf:.3e})."
    if n_sig > 0 else
    f"Ninguna variante superó el umbral estricto de Bonferroni (p <= {alpha_bonf:.3e}); las variantes reportadas se clasifican como variantes priorizadas o exploratorias."
)

with open(out_summary, "w") as sf:
    sf.write(f"=== RESUMEN GWAS ({dataset_name.upper()}) ===\n")
    sf.write(f"SNPs evaluados (M): {M_evaluated}\n")
    sf.write(f"Umbral Bonferroni (0.05 / M): {alpha_bonf:.6e} (-log10 p = {neglog_bonf:.3f})\n")
    sf.write(f"Factor de inflación genómica (lambda_GC): {lambda_gc:.4f}\n")
    sf.write(f"Resultado de significancia: {status_text}\n\n")
    sf.write("Top 10 variantes priorizadas:\n")
    sf.write(top10_annot[["SNP_ID", "SGD_Gene", "Consequence", "Impact", "BETA", "P", "SIGNIFICANT_BONF"]].to_string(index=False) + "\n")

print(open(out_summary).read())
