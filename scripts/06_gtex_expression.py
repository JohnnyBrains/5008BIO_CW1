"""GTEx median expression (TPM) by tissue + HPA JSON download. Needs config/target.json: gtex_gencode_id (VERSIONED, e.g. ENSG....N), ensembl_gene_id.
Find the versioned ID on the GTEx Portal gene page. Docs: https://gtexportal.org/api/v2/redoc
Usage: python scripts/06_gtex_expression.py"""
import json
import pandas as pd
from common import ROOT, load_target, fetch

t = load_target(); raw = ROOT / "raw_data/expression"
r = json.loads(fetch("https://gtexportal.org/api/v2/expression/medianGeneExpression", raw / f"{t['gtex_gencode_id']}_gtex_v8_median.json",
                     "GTEx Portal API v2", params={"gencodeId": t["gtex_gencode_id"], "datasetId": "gtex_v8", "itemsPerPage": 250},
                     release="dataset gtex_v8"))
df = pd.DataFrame(r["data"])
print(df.columns.tolist(), len(df), "tissues; units:", df["unit"].unique() if "unit" in df else "?")
df = df.sort_values("median", ascending=False)
df.to_csv(ROOT / "tables" / "gtex_median_expression.tsv", sep="\t", index=False)
print(df[["tissueSiteDetailId", "median"]].head(8).to_string(index=False)); print("...\n", df[["tissueSiteDetailId", "median"]].tail(5).to_string(index=False))
h = fetch(f"https://www.proteinatlas.org/{t['ensembl_gene_id']}.json", raw / f"{t['ensembl_gene_id']}_hpa.json", "Human Protein Atlas")
j = json.loads(h); print("HPA top-level keys:", list(j.keys())[:60])
