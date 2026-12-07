import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

stats_path = snakemake.input.stats
annot_path = snakemake.input.annot
out_filter_plot = snakemake.output.filter_plot
out_func_plot = snakemake.output.func_plot

# --- Gráfico 1: Variantes antes y después del filtrado ---
stats_df = pd.read_csv(stats_path, sep="\t")
raw_val = stats_df["Variants"].iloc[0] if len(stats_df) > 0 else 1

plt.figure(figsize=(8.5, 5), dpi=150)
colors = ["#4c72b0", "#55a868", "#c44e52", "#8172b3", "#ccb974"]
bars = plt.bar(stats_df["Step"], stats_df["Variants"], color=colors[:len(stats_df)], edgecolor="black", linewidth=0.6)
for bar, val in zip(bars, stats_df["Variants"]):
    pct = (val / raw_val) * 100 if raw_val > 0 else 0
    plt.text(bar.get_x() + bar.get_width() / 2, val + (raw_val * 0.015), f"{val:,}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=9)

plt.ylim(0, stats_df["Variants"].max() * 1.18)
plt.ylabel("Número de variantes")
plt.title("Retención de variantes a través del filtrado de calidad (BCFtools)")
plt.xticks(rotation=15, ha="right")
plt.grid(axis="y", alpha=0.25)
plt.tight_layout()
plt.savefig(out_filter_plot)
plt.close()

# --- Gráfico 2: Distribución de consecuencias funcionales ---
annot_df = pd.read_csv(annot_path, sep="\t")

fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), dpi=150)

# Panel A: Impacto funcional
impact_order = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
impact_counts = annot_df["Impact"].value_counts().reindex(impact_order, fill_value=0)
imp_colors = ["#d62728", "#ff7f0e", "#2ca02c", "#1f77b4"]
bars_a = axes[0].bar(impact_counts.index, impact_counts.values, color=imp_colors, edgecolor="black", linewidth=0.6)
for bar, val in zip(bars_a, impact_counts.values):
    axes[0].text(bar.get_x() + bar.get_width() / 2, val + max(impact_counts.values) * 0.015, f"{val:,}", ha="center", va="bottom", fontsize=9)
axes[0].set_ylim(0, max(impact_counts.values) * 1.15)
axes[0].set_title("Clasificación por impacto funcional (SnpEff)")
axes[0].set_ylabel("Número de variantes")
axes[0].grid(axis="y", alpha=0.25)

# Panel B: Top 8 consecuencias funcionales
cons_counts = annot_df["Consequence"].value_counts().head(8)[::-1]
bars_b = axes[1].barh(cons_counts.index, cons_counts.values, color="#3b7ea1", edgecolor="black", linewidth=0.6)
for bar, val in zip(bars_b, cons_counts.values):
    axes[1].text(val + max(cons_counts.values) * 0.015, bar.get_y() + bar.get_height() / 2, f"{val:,}", va="center", ha="left", fontsize=9)
axes[1].set_xlim(0, max(cons_counts.values) * 1.18)
axes[1].set_title("Principales consecuencias funcionales")
axes[1].set_xlabel("Número de variantes")
axes[1].grid(axis="x", alpha=0.25)

plt.tight_layout()
plt.savefig(out_func_plot)
plt.close()
