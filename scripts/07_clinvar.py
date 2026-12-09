"""ClinVar germline records for the gene via NCBI E-utilities (docs: https://www.ncbi.nlm.nih.gov/books/NBK25501/).
Needs config/target.json: gene_symbol. Output is a STARTING table - check each record on ClinVar before using it.
Retrieves up to 500 pathogenic/likely pathogenic records (older version stopped at 200).
Usage: python scripts/07_clinvar.py"""
import json
import pandas as pd
from common import ROOT, load_target, fetch

RETMAX = 500
t = load_target(); raw = ROOT / "raw_data/clinvar"; base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
term = f'{t["gene_symbol"]}[gene] AND ("pathogenic"[clinsig] OR "likely pathogenic"[clinsig])'
s = json.loads(fetch(base + "esearch.fcgi", raw / f"esearch_pathogenic_retmax{RETMAX}.json", "NCBI E-utilities esearch",
                     params={"db": "clinvar", "term": term, "retmax": RETMAX, "retmode": "json"}, pause=0.5))["esearchresult"]
print("ClinVar records matching (P/LP):", s["count"], "- retrieved IDs:", len(s["idlist"]))
ids = ",".join(s["idlist"])
sm = json.loads(fetch(base + "esummary.fcgi", raw / f"esummary_pathogenic_retmax{RETMAX}.json", "NCBI E-utilities esummary",
                      params={"db": "clinvar", "id": ids, "retmode": "json"}, pause=0.5))["result"]
rows = []
for uid in sm["uids"]:
    r = sm[uid]
    cls = r.get("germline_classification") or r.get("clinical_significance") or {}
    traits = [x.get("trait_name") for x in cls.get("trait_set", [])]
    rows.append({"uid": uid, "title": r.get("title"),
                 "variation_type": (r.get("obj_type") or r.get("variation_set", [{}])[0].get("variant_type")),
                 "molecular_consequence": "; ".join(r.get("molecular_consequence_list", []) or []),
                 "classification": cls.get("description"), "review_status": cls.get("review_status"),
                 "last_evaluated": cls.get("last_evaluated"), "conditions": "; ".join(c for c in traits if c)})
df = pd.DataFrame(rows); df.to_csv(ROOT / "tables" / "clinvar_pathogenic_starting_table.tsv", sep="\t", index=False)
print(df.groupby("variation_type").size())
print(df.groupby("molecular_consequence").size().sort_values(ascending=False).head(12))
print(df.groupby("review_status").size())
print(df.groupby("conditions").size().sort_values(ascending=False).head(10))
