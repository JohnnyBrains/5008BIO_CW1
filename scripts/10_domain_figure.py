"""Protein schematic from saved UniProt tables (tables/protein_summary.tsv, tables/protein_features.tsv).
Transmembrane helices are drawn on the protein bar; other features and any extra domains get their own rows.
Optional: config/target.json "extra_domains": [["Name", start, end], ...] (for example from the InterPro page).
Usage: python scripts/10_domain_figure.py"""
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import ROOT, load_target

t = load_target(); tab = ROOT / "tables"; fig = ROOT / "figures"
s = pd.read_csv(tab / "protein_summary.tsv", sep="\t").iloc[0]
f = pd.read_csv(tab / "protein_features.tsv", sep="\t").dropna(subset=["start", "end"])
L = s["length_aa"]
tm = f[f["type"] == "Transmembrane"].reset_index(drop=True)
other = f[f["type"].isin(["Domain", "Repeat", "Zinc finger", "Signal", "Motif", "DNA binding"])]
rows = [(f"{r['type']}: {r['description']}", r["start"], r["end"]) for _, r in other.iterrows()]
rows += [(n, a, b) for n, a, b in t.get("extra_domains", [])]
n = len(rows)
fa, ax = plt.subplots(figsize=(9, 1.6 + 0.4 * n))
ax.add_patch(plt.Rectangle((1, n + 0.1), L, 0.5, color="#dddddd"))
for i, r in tm.iterrows():
    ax.add_patch(plt.Rectangle((r["start"], n + 0.1), r["end"] - r["start"] + 1, 0.5, color="#1f77b4"))
    ax.text((r["start"] + r["end"]) / 2, n + 0.7, str(i + 1), ha="center", va="bottom", fontsize=6)
ax.text(L / 2, n + 1.15, f"{s['accession']}: {L} aa; blue = transmembrane helices (numbered)", ha="center", fontsize=8)
for i, (name, a, b) in enumerate(rows):
    y = n - 1 - i
    ax.add_patch(plt.Rectangle((a, y), b - a + 1, 0.5, color=plt.cm.tab10.colors[(i + 1) % 10]))
    ax.text(b + L * 0.01, y + 0.25, f"{name} ({int(a)}-{int(b)})", va="center", fontsize=7)
ax.set_xlim(0, L * 1.6); ax.set_ylim(-0.3, n + 1.6); ax.set_yticks([])
ax.set_xlabel("Residue position (amino acids), UniProt annotation"); plt.tight_layout()
fa.savefig(fig / "fig_protein_domains.png", dpi=300); fa.savefig(fig / "fig_protein_domains.svg")
print("Saved", fig / "fig_protein_domains.png")
