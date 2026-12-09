"""Validate allocated primers and write basic properties. Never silently alters a sequence.
Usage: python scripts/01_validate_primers.py [--accept-cleanup]"""
import sys, csv, re
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
import primer3
from common import ROOT

accept = "--accept-cleanup" in sys.argv
rows, problems = [], []
for line in (ROOT / "config" / "primers.txt").read_text().splitlines():
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    label, _, raw = line.partition("=")
    label = label.strip().lower()
    cleaned = re.sub(r"\s+", "", raw).upper()
    if cleaned != raw:
        print(f"[CLEANUP] {label}: '{raw}' -> '{cleaned}' (whitespace/case only)")
        if not accept:
            problems.append(f"{label} needed cleanup; check it against Aula, then re-run with --accept-cleanup")
    bad = sorted(set(cleaned) - set("ACGT"))
    if bad:
        problems.append(f"{label} contains non-ACGT characters: {bad}")
        continue
    rows.append((label, cleaned))

if problems:
    sys.exit("STOP:\n  " + "\n  ".join(problems))
if {r[0] for r in rows} != {"forward", "reverse"}:
    sys.exit("STOP: config/primers.txt must contain exactly one 'forward=' and one 'reverse=' line")

out = ROOT / "results" / "primer_basic_properties.tsv"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["primer", "sequence_5to3", "length_nt", "GC_percent", "reverse_complement_5to3",
                "last5_3prime", "GC_in_last5", "Tm_primer3_default_C"])
    for label, s in rows:
        w.writerow([label, s, len(s), round(gc_fraction(s) * 100, 1), str(Seq(s).reverse_complement()),
                    s[-5:], sum(c in "GC" for c in s[-5:]), round(primer3.calc_tm(s), 1)])
print(open(out).read())
print(f"Written: {out}")
