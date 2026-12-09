"""Figures from SAVED data only. Fig A: exon-intron schematic (+ optional amplicon). Fig B: GTEx median expression.
config/target.json may hold "amplicon_genomic": [start, end] (from UCSC In-Silico PCR) - optional.
Usage: python scripts/09_figures.py"""
import glob, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import ROOT, load_target

t = load_target(); tab = ROOT / "tables"; fig = ROOT / "figures"
# --- Fig A: gene structure
exf = glob.glob(str(tab / "exons_ENST*.tsv"))[0]
ex = pd.read_csv(exf, sep="\t"); g = pd.read_csv(tab / "gene_summary.tsv", sep="\t").iloc[0]
tr = pd.read_csv(tab / "transcripts.tsv", sep="\t"); sel = exf.split("exons_")[1][:-4]
cds = tr[tr["transcript"] == sel].iloc[0]
fa, ax = plt.subplots(figsize=(9, 2.4))
ax.plot([g["start"], g["end"]], [0, 0], color="black", lw=1, zorder=1)
for _, e in ex.iterrows():
    ax.add_patch(plt.Rectangle((e["start"], -0.25), e["end"] - e["start"] + 1, 0.5, color="#bbbbbb", zorder=2))
    if pd.notna(cds["cds_genomic_start"]):
        a, b = max(e["start"], cds["cds_genomic_start"]), min(e["end"], cds["cds_genomic_end"])
        if a <= b:
            ax.add_patch(plt.Rectangle((a, -0.25), b - a + 1, 0.5, color="#1f77b4", zorder=3))
if "amplicon_genomic" in t:
    ax.plot(t["amplicon_genomic"], [0.55, 0.55], color="#d62728", lw=4); ax.text(sum(t["amplicon_genomic"]) / 2, 0.62, "primer amplicon", color="#d62728", ha="center", fontsize=8)
ax.set_ylim(-0.6, 0.9); ax.set_yticks([]); ax.set_xlabel(f"Chromosome {g['seq_region_name']} position ({g['assembly_name']}); gene on {'+' if g['strand'] == 1 else '-'} strand")
ax.set_title(f"{g['display_name']} {sel}: exons (grey = UTR, blue = CDS)", fontsize=10)
plt.tight_layout(); fa.savefig(fig / "fig_gene_structure.png", dpi=300); fa.savefig(fig / "fig_gene_structure.svg")
# --- Fig B: GTEx expression
d = pd.read_csv(tab / "gtex_median_expression.tsv", sep="\t").sort_values("median")
fb, ax = plt.subplots(figsize=(7, 9))
ax.barh(d["tissueSiteDetailId"].str.replace("_", " "), d["median"], color="#1f77b4")
ax.set_xlabel("Median expression (TPM), GTEx v8"); ax.set_title(f"{t['gene_symbol']} expression across human tissues", fontsize=11)
ax.tick_params(axis="y", labelsize=7); plt.tight_layout(); fb.savefig(fig / "fig_gtex_expression.png", dpi=300); fb.savefig(fig / "fig_gtex_expression.svg")
print("Saved figures to", fig)
