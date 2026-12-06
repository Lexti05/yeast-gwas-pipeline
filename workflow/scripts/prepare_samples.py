import os
import urllib.request
from html.parser import HTMLParser
import pandas as pd
import yaml

class TableParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.in_td = False
        self.rows = []
        self.cur_row = []
        self.cur_cell = []

    def handle_starttag(self, tag, attrs):
        if tag in ("td", "th"):
            self.in_td = True
            self.cur_cell = []
        elif tag == "tr":
            self.cur_row = []

    def handle_endtag(self, tag):
        if tag in ("td", "th"):
            self.in_td = False
            self.cur_row.append("".join(self.cur_cell).strip())
        elif tag == "tr":
            if self.cur_row:
                self.rows.append(self.cur_row)

    def handle_data(self, data):
        if self.in_td:
            self.cur_cell.append(data)

with open("config/config.yaml") as f:
    cfg = yaml.safe_load(f)

os.makedirs("data/phenotypes", exist_ok=True)
os.makedirs("config", exist_ok=True)

# 1. Descargar matriz de fenotipos
pheno_path = "data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
if not os.path.exists(pheno_path):
    print("Descargando matriz de fenotipos...")
    urllib.request.urlretrieve(cfg["pheno_url"], pheno_path)

pheno_df = pd.read_csv(pheno_path, sep="\t", index_col=0)
pheno_col = cfg["phenotype_column"]
if pheno_col not in pheno_df.columns:
    pheno_col = pheno_df.columns[0]

valid_pheno = pheno_df[pheno_col].dropna()
pheno_lookup = {str(k).strip().upper(): (str(k).strip(), float(v)) for k, v in valid_pheno.items()}

# 2. Descargar tabla oficial de equivalencias del proyecto 1002 Yeast Genomes
print("Descargando tabla de correspondencia de cepas (1002 Yeast Genomes)...")
iso_url = "http://1002genomes.u-strasbg.fr/isolates/isolates/isolatestable.html"
html_text = urllib.request.urlopen(iso_url).read().decode("utf-8", errors="ignore")
parser = TableParser()
parser.feed(html_text)

headers = parser.rows[0]
data_rows = [r for r in parser.rows[1:] if len(r) == len(headers)]
iso_df = pd.DataFrame(data_rows, columns=headers)

std_col = [c for c in iso_df.columns if "standard" in c.lower()][0]
name_col = [c for c in iso_df.columns if "strain" in c.lower() or "name" in c.lower()][0]
ploidy_cols = [c for c in iso_df.columns if "ploidy" in c.lower()]

strain_to_std = {}
diploid_stds = set()

for _, row in iso_df.iterrows():
    std_id = str(row[std_col]).strip().upper()
    s_name = str(row[name_col]).strip()
    if std_id and s_name and std_id != "NAN" and s_name.lower() != "nan":
        strain_to_std[s_name.upper()] = std_id
        strain_to_std[s_name.upper().replace(" ", "_")] = std_id
    if ploidy_cols:
        p_val = str(row[ploidy_cols[0]]).strip()
        if p_val in ["2", "2n", "2.0"]:
            diploid_stds.add(std_id)

# 3. Consultar metadatos de ENA (ERP014555)
print(f"Consultando metadatos de ENA para proyecto {cfg['ena_project']}...")
ena_url = (
    f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={cfg['ena_project']}"
    "&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,"
    "library_layout,read_count,fastq_ftp,fastq_bytes&format=tsv"
)
ena_df = pd.read_csv(ena_url, sep="\t")
ena_df = ena_df[ena_df["library_layout"] == "PAIRED"].copy()
ena_df = ena_df[ena_df["fastq_ftp"].notna() & ena_df["fastq_ftp"].str.contains(";")].copy()

def resolve_canonical_id(row):
    candidates = []
    title = str(row.get("sample_title", "")).strip()
    if "sample " in title:
        candidates.append(title.split("sample ", 1)[1].strip())
    alias = str(row.get("sample_alias", "")).strip()
    if "," in alias:
        candidates.append(alias.split(",")[-1].strip())
    for c in candidates:
        cu = c.upper()
        if cu in strain_to_std:
            std = strain_to_std[cu]
            if std in pheno_lookup:
                return pheno_lookup[std][0]
        if cu in pheno_lookup:
            return pheno_lookup[cu][0]
    return None

ena_df["canonical_id"] = ena_df.apply(resolve_canonical_id, axis=1)
ena_df = ena_df[ena_df["canonical_id"].notna()].copy()

# Conservar cepas con UNA única corrida de secuenciación
run_counts = ena_df["canonical_id"].value_counts()
ena_df = ena_df[ena_df["canonical_id"].isin(run_counts[run_counts == 1].index)].copy()

# Priorizar cepas diploides (Ploidy = 2)
if diploid_stds:
    diploids = ena_df[ena_df["canonical_id"].str.upper().isin(diploid_stds)]
    if len(diploids) >= cfg["num_samples"]:
        ena_df = diploids.copy()

# Ordenar por tamaño en bytes para empezar con muestras rápidas de descargar
ena_df["total_bytes"] = ena_df["fastq_bytes"].apply(
    lambda x: sum(int(b) for b in str(x).split(";") if b.isdigit())
)
ena_df = ena_df[ena_df["total_bytes"] > 0].sort_values("total_bytes", ascending=True)

selected = ena_df.head(cfg["num_samples"]).copy()

mapping_rows = []
samples_rows = []

for _, r in selected.iterrows():
    cid = r["canonical_id"]
    run = r["run_accession"]
    ftps = r["fastq_ftp"].split(";")
    url_1 = "https://" + ftps[0].strip()
    url_2 = "https://" + ftps[1].strip()
    pheno_val = pheno_lookup[cid.upper()][1]

    mapping_rows.append({
        "canonical_id": cid,
        "phenotype_id": cid,
        "run_accession": run,
        "ena_sample_accession": r["sample_accession"],
        "published_vcf_id": cid,
        "phenotype_value": pheno_val
    })

    samples_rows.append({
        "sample_id": cid,
        "run_accession": run,
        "fastq_1": f"data/raw/{cid}_1.fastq.gz",
        "fastq_2": f"data/raw/{cid}_2.fastq.gz",
        "url_1": url_1,
        "url_2": url_2
    })

mapping_df = pd.DataFrame(mapping_rows)
samples_df = pd.DataFrame(samples_rows)

mapping_df.to_csv("config/sample_id_mapping.tsv", sep="\t", index=False)
samples_df.to_csv("config/samples.tsv", sep="\t", index=False)

print(f"\nTotal de cepas diploides emparejadas disponibles: {len(ena_df)}")
print(f"Muestras seleccionadas ({len(mapping_df)}):")
print(mapping_df.to_string(index=False))
