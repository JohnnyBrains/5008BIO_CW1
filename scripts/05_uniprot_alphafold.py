"""Protein annotation from UniProt REST and AlphaFold DB. Needs config/target.json: gene_symbol (and optionally uniprot_accession).
Usage: python scripts/05_uniprot_alphafold.py"""
import json
import pandas as pd
from common import ROOT, load_target, fetch

t = load_target(); raw = ROOT / "raw_data/uniprot"; tab = ROOT / "tables"
acc = t.get("uniprot_accession")
if not acc:
    q = f"(gene_exact:{t['gene_symbol']}) AND (organism_id:9606) AND (reviewed:true)"
    res = json.loads(fetch("https://rest.uniprot.org/uniprotkb/search", raw / f"{t['gene_symbol']}_uniprot_search.json",
                           "UniProt REST", params={"query": q, "format": "json"}))["results"]
    print([(r["primaryAccession"], r["uniProtkbId"]) for r in res])
    if len(res) != 1:
        raise SystemExit("STOP: expected exactly one reviewed entry; choose the right accession and put it in config/target.json")
    acc = res[0]["primaryAccession"]
e = json.loads(fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.json", raw / f"{acc}.json", "UniProt REST"))
seq = e["sequence"]
summary = {"accession": acc, "entry_name": e.get("uniProtkbId"), "entry_type": e.get("entryType"),
           "protein_name": e["proteinDescription"].get("recommendedName", {}).get("fullName", {}).get("value"),
           "length_aa": seq["length"], "mass_Da": seq["molWeight"],
           "annotation_score": e.get("annotationScore")}
pd.DataFrame([summary]).to_csv(tab / "protein_summary.tsv", sep="\t", index=False)
print(summary)
for c in e.get("comments", []):
    if c["commentType"] == "FUNCTION":
        print("FUNCTION:", c["texts"][0]["value"][:600])
    if c["commentType"] == "SUBCELLULAR LOCATION":
        print("LOCATION:", [s["location"]["value"] for s in c.get("subcellularLocations", [])])
    if c["commentType"] == "DISEASE":
        d = c.get("disease", {}); print("DISEASE:", d.get("diseaseId"), d.get("acronym"), d.get("diseaseCrossReference"))
feat = [{"type": f["type"], "description": f.get("description"), "start": f["location"]["start"].get("value"),
         "end": f["location"]["end"].get("value")} for f in e.get("features", [])
        if f["type"] in ("Domain", "Region", "Motif", "Repeat", "Zinc finger", "DNA binding", "Binding site", "Active site", "Transmembrane", "Signal")]
pd.DataFrame(feat).to_csv(tab / "protein_features.tsv", sep="\t", index=False)
print(pd.DataFrame(feat).to_string(index=False))
xr = {}
for x in e.get("uniProtKBCrossReferences", []):
    xr.setdefault(x["database"], []).append(x["id"])
print({k: v[:5] for k, v in xr.items() if k in ("PDB", "AlphaFoldDB", "InterPro", "Pfam", "Ensembl", "MANE-Select", "RefSeq", "OMIM")})
af = json.loads(fetch(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", raw / f"{acc}_alphafold_api.json", "AlphaFold DB API"))
print({k: af[0].get(k) for k in ("entryId", "latestVersion", "globalMetricValue", "uniprotStart", "uniprotEnd")})
fetch(af[0]["pdbUrl"], raw / f"{acc}_alphafold_model.pdb", "AlphaFold DB", notes="predicted model, not experimental")
