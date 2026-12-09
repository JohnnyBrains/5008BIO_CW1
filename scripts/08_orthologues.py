"""Ensembl Compara orthologues (human -> candidate model species) + protein FASTA for alignment.
Needs config/target.json: ensembl_gene_id, gene_symbol, model_species (list of Ensembl species names).
Usage: python scripts/08_orthologues.py   then:  mafft --auto --quiet FASTA > ALIGNED.fa"""
import json
import pandas as pd
from common import ROOT, load_target, fetch

t = load_target(); raw = ROOT / "raw_data/orthologues"; S = "https://rest.ensembl.org"
H = {"Content-Type": "application/json"}
params = [("type", "orthologues"), ("sequence", "protein"), ("aligned", 1)] + [("target_species", s) for s in t["model_species"]]
j = json.loads(fetch(f"{S}/homology/id/human/{t['ensembl_gene_id']}", raw / f"{t['ensembl_gene_id']}_orthologues.json",
                     "Ensembl REST homology/id", params=params, headers=H))
hom = j["data"][0]["homologies"]
rows, fasta = [], []
src = None
for h in hom:
    tg = h["target"]; src = h["source"]
    sym = ""
    try:
        sym = json.loads(fetch(f"{S}/lookup/id/{tg['id']}", raw / f"{tg['id']}_lookup.json", "Ensembl REST lookup/id", headers=H)).get("display_name", "")
    except Exception as ex:
        print("symbol lookup failed for", tg["id"], ex)
    rows.append({"species": tg["species"], "gene_id": tg["id"], "symbol": sym, "type": h["type"],
                 "taxonomy_level": h.get("taxonomy_level"), "target_pct_id": tg.get("perc_id"), "query_pct_id": src.get("perc_id"),
                 "target_pct_pos": tg.get("perc_pos"), "goc_score": h.get("goc_score"), "wga_coverage": h.get("wga_coverage"),
                 "high_confidence": h.get("is_high_confidence"), "dn_ds": h.get("dn_ds")})
    fasta.append(f">{tg['species']}|{tg['id']}|{tg.get('protein_id')}\n{tg['align_seq'].replace('-', '')}\n")
if src:
    fasta.insert(0, f">homo_sapiens|{src['id']}|{src.get('protein_id')}\n{src['align_seq'].replace('-', '')}\n")
df = pd.DataFrame(rows); df.to_csv(ROOT / "tables" / "orthologues.tsv", sep="\t", index=False)
out = ROOT / "processed_data" / "orthologue_proteins.fa"; out.write_text("".join(fasta))
print(df.to_string(index=False)); print("Wrote", out)
