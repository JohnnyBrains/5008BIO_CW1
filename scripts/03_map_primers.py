"""Find where the primers anneal in a FASTA sequence (both strands, <= N mismatches) and report product sizes.
Use it on a transcript (cDNA) AND on a genomic region: the two product sizes tell you whether the pair spans an intron.
Usage: python scripts/03_map_primers.py FASTA [--mm 2] [--offset GENOMIC_START_OF_SEQUENCE]"""
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from common import ROOT

args = sys.argv[1:]
fasta = args[0]
mm_max = int(args[args.index("--mm") + 1]) if "--mm" in args else 2
offset = int(args[args.index("--offset") + 1]) if "--offset" in args else 1  # coordinate of base 1 of the sequence

P = {}
for line in (ROOT / "config" / "primers.txt").read_text().splitlines():
    if "=" in line and not line.startswith("#"):
        k, v = line.split("=", 1); P[k.strip().lower()] = v.strip().upper()


def sites(seq, primer):
    """Return (strand, start, end, mismatches, mismatches_in_last5_of_primer_3prime) for each site with <= mm_max mismatches.
    Positions are 1-based on the given sequence; strand '-' means the primer's reverse complement matches the given strand."""
    out, n = [], len(primer)
    for strand, p in (("+", primer), ("-", str(Seq(primer).reverse_complement()))):
        for i in range(len(seq) - n + 1):
            window = seq[i:i + n]
            mm = [j for j in range(n) if window[j] != p[j]]
            if len(mm) <= mm_max:
                three = [j for j in mm if (j >= n - 5 if strand == "+" else j < 5)]
                out.append((strand, i + 1, i + n, len(mm), len(three)))
    return out


for rec in SeqIO.parse(fasta, "fasta"):
    s = str(rec.seq).upper()
    f, r = sites(s, P["forward"]), sites(s, P["reverse"])
    print(f"\n== {rec.id} (length {len(s)} bp; coordinates shown = position + {offset - 1})")
    for name, lst in (("forward", f), ("reverse", r)):
        for t in lst:
            print(f"  {name}: strand {t[0]}  {t[1] + offset - 1}-{t[2] + offset - 1}  mismatches={t[3]}  mismatches_in_3'_last5={t[4]}")
        if not lst:
            print(f"  {name}: no site with <= {mm_max} mismatches")
    for a in f:
        for b in r:
            if a[0] == "+" and b[0] == "-" and a[1] < b[2]:
                print(f"  PRODUCT forward(+)->reverse(-): {b[2] - a[1] + 1} bp ({a[1] + offset - 1}-{b[2] + offset - 1})")
            if a[0] == "-" and b[0] == "+" and b[1] < a[2]:
                print(f"  PRODUCT reverse(+)->forward(-): {a[2] - b[1] + 1} bp ({b[1] + offset - 1}-{a[2] + offset - 1})")
