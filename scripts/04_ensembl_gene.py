"""Gene context, structure, transcripts and sequences from Ensembl REST (docs: https://rest.ensembl.org).
Needs config/target.json with ensembl_gene_id. Optional: selected_transcript (ENST...); default = Ensembl canonical.
Usage: python scripts/04_ensembl_gene.py"""
import io, json
import pandas as pd
from Bio import SeqIO
from common import ROOT, load_target, fetch

SERVER = "https://rest.ensembl.org"
JSON = {"Content-Type": "application/json"}
FASTA = {"Content-Type": "text/x-fasta"}


def gene_tables(g, selected=None):
    gene = pd.DataFrame([{k: g.get(k) for k in ["id", "version", "display_name", "description", "biotype",
                          "seq_region_name", "start", "end", "strand", "assembly_name", "source"]}])
    gene["span_bp"] = gene["end"] - gene["start"] + 1
    trs = []
    for t in g.get("Transcript", []):
        tl = t.get("Translation") or {}
        trs.append({"transcript": t["id"], "version": t.get("version"), "name": t.get("display_name"),
                    "biotype": t.get("biotype"), "canonical": t.get("is_canonical"), "start": t["start"], "end": t["end"],
                    "n_exons": len(t.get("Exon", [])), "protein": tl.get("id"), "protein_aa": tl.get("length"),
                    "cds_genomic_start": tl.get("start"), "cds_genomic_end": tl.get("end")})
    trs = pd.DataFrame(trs)
    if selected is None:
        can = trs[trs["canonical"] == 1]
        selected = (can.iloc[0]["transcript"] if len(can) else trs.iloc[0]["transcript"])
    tr = next(t for t in g["Transcript"] if t["id"] == selected)
    ex = pd.DataFrame([{"exon_id": e["id"], "start": e["start"], "end": e["end"]} for e in tr["Exon"]]).sort_values("start")
    ex["length_bp"] = ex["end"] - ex["start"] + 1
    minus = g["strand"] == -1
    ex = ex.iloc[::-1] if minus else ex
    ex.insert(0, "exon_no", range(1, len(ex) + 1))
    ex["intron_after_bp"] = (ex["start"] - ex["end"].shift(-1) - 1) if minus else (ex["start"].shift(-1) - ex["end"] - 1)
    return gene, trs, ex, selected


def flank_table(g, feats):
    s, e, strand = g["start"], g["end"], g["strand"]
    rows = []
    for f in feats:
        if f["id"] == g["id"] or f.get("feature_type", "gene") != "gene":
            continue
        side = "left (lower coordinate)" if f["end"] < s else ("right (higher coordinate)" if f["start"] > e else "overlapping")
        dist = s - f["end"] if f["end"] < s else (f["start"] - e if f["start"] > e else 0)
        rel = {"left (lower coordinate)": "upstream" if strand == 1 else "downstream",
               "right (higher coordinate)": "downstream" if strand == 1 else "upstream"}.get(side, "overlapping")
        rows.append({"id": f["id"], "symbol": f.get("external_name"), "biotype": f.get("biotype"), "start": f["start"],
                     "end": f["end"], "strand": f["strand"], "side": side, "relative_to_target_gene": rel, "distance_bp": dist})
    return pd.DataFrame(rows).sort_values("distance_bp")


def main():
    t = load_target(); ensg = t["ensembl_gene_id"]; raw = ROOT / "raw_data/ensembl"; tab = ROOT / "tables"
    rel = json.loads(fetch(f"{SERVER}/info/data", raw / "info_data.json", "Ensembl REST", headers=JSON))["releases"]
    note = f"Ensembl release {rel}"
    g = json.loads(fetch(f"{SERVER}/lookup/id/{ensg}", raw / f"{ensg}_lookup_expand.json", "Ensembl REST lookup/id",
                         params={"expand": 1}, headers=JSON, release=note))
    gene, trs, ex, sel = gene_tables(g, t.get("selected_transcript") or None)
    gene.to_csv(tab / "gene_summary.tsv", sep="\t", index=False)
    trs.to_csv(tab / "transcripts.tsv", sep="\t", index=False)
    ex.to_csv(tab / f"exons_{sel}.tsv", sep="\t", index=False)
    print(gene.T, "\n", trs, "\n", ex, f"\nSelected transcript: {sel}")
    # flanking genes within +/- 1 Mb (Ensembl limits gene-feature regions to 5 Mb)
    chrom, s, e = g["seq_region_name"], max(1, g["start"] - 1_000_000), g["end"] + 1_000_000
    feats = json.loads(fetch(f"{SERVER}/overlap/region/human/{chrom}:{s}-{e}", raw / f"{ensg}_flank_genes_1Mb.json",
                             "Ensembl REST overlap/region", params={"feature": "gene"}, headers=JSON, release=note))
    fl = flank_table(g, feats)
    fl.to_csv(tab / "flanking_genes.tsv", sep="\t", index=False)
    print(fl[fl["biotype"] == "protein_coding"].groupby("side").head(2).to_string(index=False))
    # sequences: cDNA, CDS, protein for the selected transcript; forward-strand genomic region (gene +/- 1 kb)
    seqs = {}
    for typ in ("cdna", "cds", "protein"):
        txt = fetch(f"{SERVER}/sequence/id/{sel}", raw / f"{sel}_{typ}.fa", "Ensembl REST sequence/id",
                    params={"type": typ}, headers=FASTA, release=note).decode()
        seqs[typ] = str(next(SeqIO.parse(io.StringIO(txt), "fasta")).seq)
    i = seqs["cdna"].find(seqs["cds"])
    lens = {"transcript": sel, "cDNA_bp": len(seqs["cdna"]), "CDS_bp": len(seqs["cds"]),
            "5UTR_bp": i if i >= 0 else "CDS not found in cDNA", "3UTR_bp": len(seqs["cdna"]) - i - len(seqs["cds"]) if i >= 0 else "",
            "start_codon_at_cDNA_position": i + 1 if i >= 0 else "", "protein_aa": len(seqs["protein"])}
    pd.DataFrame([lens]).to_csv(tab / "transcript_lengths.tsv", sep="\t", index=False)
    print(lens)
    gs, ge = g["start"] - 1000, g["end"] + 1000
    fetch(f"{SERVER}/sequence/region/human/{chrom}:{gs}..{ge}:1", raw / f"{chrom}_{gs}_{ge}_forward_strand.fa",
          "Ensembl REST sequence/region", headers=FASTA, release=note,
          notes=f"forward strand; base 1 = {chrom}:{gs} (use --offset {gs} with 03_map_primers.py)")
    print(f"Genomic region FASTA saved. Use: python scripts/03_map_primers.py raw_data/ensembl/{chrom}_{gs}_{ge}_forward_strand.fa --offset {gs}")


if __name__ == "__main__":
    main()
