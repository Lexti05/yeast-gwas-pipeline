import gzip
import pandas as pd

vcf_path = snakemake.input.vcf
out_tsv = snakemake.output.tsv

rows = []
with gzip.open(vcf_path, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        chrom, pos, var_id, ref, alt, qual, flt, info = parts[:8]
        if var_id == ".":
            var_id = f"{chrom}:{pos}:{ref}:{alt}"

        gene = "INTERGENIC"
        consequence = "intergenic_region"
        impact = "MODIFIER"

        for entry in info.split(";"):
            if entry.startswith("ANN="):
                # Tomar la primera anotación (principal) del campo ANN de SnpEff
                first_ann = entry[4:].split(",")[0]
                ann_fields = first_ann.split("|")
                if len(ann_fields) >= 4:
                    consequence = ann_fields[1] or consequence
                    impact = ann_fields[2] or impact
                    gene = ann_fields[3] or ann_fields[4] or gene
                break

        rows.append({
            "Variant_ID": var_id,
            "Chromosome": chrom,
            "Position": int(pos),
            "REF": ref,
            "ALT": alt,
            "Gene": gene,
            "Consequence": consequence,
            "Impact": impact
        })

df = pd.DataFrame(rows)
df.to_csv(out_tsv, sep="\t", index=False)
print(f"Anotaciones extraídas: {len(df)} variantes guardadas en {out_tsv}")
if not df.empty:
    print("\nDistribución por impacto funcional:")
    print(df["Impact"].value_counts().to_string())
