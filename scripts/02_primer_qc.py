"""Primer3 thermodynamic checks under stated conditions. Values are model estimates, not a substitute for IDT OligoAnalyzer.
Usage: python scripts/02_primer_qc.py"""
import csv
import primer3
from common import ROOT

F = R = None
for line in (ROOT / "config" / "primers.txt").read_text().splitlines():
    if line.startswith("forward="): F = line.split("=", 1)[1].strip().upper()
    if line.startswith("reverse="): R = line.split("=", 1)[1].strip().upper()

# Two stated reaction conditions (mM for ions/dNTP, nM for oligo). Edit to match the conditions you report.
CONDITIONS = {
    "A_50mM_Na_0Mg_250nM": dict(mv_conc=50, dv_conc=0, dntp_conc=0, dna_conc=250),
    "B_50mM_Na_1.5mM_Mg_0.2dNTP_250nM": dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.2, dna_conc=250),
}
rows = []
for cname, c in CONDITIONS.items():
    tmF, tmR = primer3.calc_tm(F, **c), primer3.calc_tm(R, **c)
    hf = primer3.calc_hairpin(F, **c); hr = primer3.calc_hairpin(R, **c)
    sf = primer3.calc_homodimer(F, **c); sr = primer3.calc_homodimer(R, **c)
    het = primer3.calc_heterodimer(F, R, **c)
    e1 = primer3.calc_end_stability(F, R, **c); e2 = primer3.calc_end_stability(R, F, **c)
    k = lambda x: round(x / 1000, 2)  # cal/mol -> kcal/mol
    rows.append([cname, round(tmF, 1), round(tmR, 1), round(abs(tmF - tmR), 1),
                 k(hf.dg) if hf.structure_found else "none", k(hr.dg) if hr.structure_found else "none",
                 k(sf.dg), k(sr.dg), k(het.dg), k(e1.dg), k(e2.dg)])
out = ROOT / "results" / "primer_qc_primer3.tsv"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["conditions", "Tm_F_C", "Tm_R_C", "abs_dTm_C", "hairpin_dG_F_kcal", "hairpin_dG_R_kcal",
                "homodimer_dG_F_kcal", "homodimer_dG_R_kcal", "heterodimer_dG_kcal",
                "3end_stability_F_on_R_kcal", "3end_stability_R_on_F_kcal"])
    w.writerows(rows)
print(open(out).read())
print("primer3-py", primer3.__version__ if hasattr(primer3, "__version__") else "")
