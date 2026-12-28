"""TCGA-BRCA tumour vs normal, using the matched sheet of 40 files."""
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

Path("results").mkdir(exist_ok=True)


sheet = pd.read_csv("matched_20_patients_40_files.tsv", sep="\t")

sheet["condition"] = sheet["Tissue Type"].str.lower()
sheet["patient"] = sheet["Case ID"]
table = pd.crosstab(sheet["patient"], sheet["condition"])
print(table)
assert set(sheet["condition"]) == {"tumor", "normal"}, "Unexpected tissue type"
assert (table == 1).all().all(), "Each patient needs exactly 1 tumor and 1 normal"
patients = list(table.index)
print("Patients:", len(patients), "Samples:", len(sheet))

meta = sheet[["File ID", "File Name", "patient", "condition"]].copy()
meta.index = meta["patient"] + "_" + meta["condition"]

Path("data").mkdir(exist_ok=True)
found = {p.name: p for p in Path("data").rglob("*.tsv")}
for number, (name, row) in enumerate(meta.iterrows(), start=1):
    if row["File Name"] not in found:
        print(f"Downloading {number}/{len(meta)}: {name}")
        path = Path("data") / row["File Name"]
        part = path.with_suffix(".part")
        urllib.request.urlretrieve("https://api.gdc.cancer.gov/data/" + row["File ID"], part)
        part.rename(path)
        found[path.name] = path
columns = {}
symbols = None
for name, row in meta.iterrows():
    table = pd.read_csv(found[row["File Name"]], sep="\t", comment="#", index_col="gene_id")
    table = table[~table.index.str.startswith("N_")]  # drop summary rows
    columns[name] = table["unstranded"].astype(int)   # raw counts
    symbols = table["gene_name"]

counts = pd.DataFrame(columns).T  # rows = samples, columns = genes
meta = meta.loc[counts.index]
meta.to_csv("results/samples_used.csv")

keep = (counts >= 10).sum(axis=0) >= len(patients)
counts = counts.loc[:, keep]
print("Genes kept:", counts.shape[1])

dds = DeseqDataSet(counts=counts, metadata=meta, design="~patient + condition")
dds.deseq2()
stat = DeseqStats(dds, contrast=["condition", "tumor", "normal"], alpha=0.05)
stat.summary()
res = stat.results_df.copy()

res["gene"] = symbols.reindex(res.index)
res = res.dropna(subset=["padj", "log2FoldChange"])
res.sort_values("padj").to_csv("results/all_genes.csv")
sig = res[res["padj"] < 0.05]
up = sig[sig["log2FoldChange"] > 0].nlargest(20, "log2FoldChange")
down = sig[sig["log2FoldChange"] < 0].nsmallest(20, "log2FoldChange")
up.to_csv("results/top20_up.csv")
down.to_csv("results/top20_down.csv")

res["y"] = -np.log10(res["padj"].clip(lower=1e-300))
is_up = (res["padj"] < 0.05) & (res["log2FoldChange"] > 1)
is_down = (res["padj"] < 0.05) & (res["log2FoldChange"] < -1)

plt.figure(figsize=(9, 7))
for mask, colour, label in [
    (~(is_up | is_down), "lightgrey", "not significant / small change"),
    (is_up, "tab:red", "up in tumour"),
    (is_down, "tab:blue", "down in tumour"),
]:
    plt.scatter(res.loc[mask, "log2FoldChange"], res.loc[mask, "y"],
                s=8, c=colour, label=label)
for x in (-1, 1):
    plt.axvline(x, ls="--", c="black", lw=0.7)
plt.axhline(-np.log10(0.05), ls="--", c="black", lw=0.7)

top = res.loc[up.index[:10].append(down.index[:10])]
texts = [plt.text(r.log2FoldChange, r.y, r.gene, fontsize=8) for r in top.itertuples()]
plt.xlabel("log2 fold change (tumour vs normal)")
plt.ylabel("-log10 adjusted p-value")
plt.title("Breast cancer (TCGA-BRCA): tumour vs normal")
plt.legend()
adjust_text(texts, arrowprops=dict(arrowstyle="-", color="black", lw=0.5))
plt.tight_layout()
plt.savefig("results/volcano.png", dpi=300)
print("Up:", int(is_up.sum()), "Down:", int(is_down.sum()))

