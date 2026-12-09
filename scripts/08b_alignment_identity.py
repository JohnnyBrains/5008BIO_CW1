"""Pairwise % identity from an aligned FASTA (MAFFT output). identity = identical columns / columns where BOTH sequences have a residue.
Usage: python scripts/08b_alignment_identity.py processed_data/orthologue_proteins_aligned.fa"""
import sys, itertools
from Bio import SeqIO
recs = list(SeqIO.parse(sys.argv[1], "fasta"))
ref = recs[0]
print(f"Reference: {ref.id}")
for r in recs[1:]:
    pairs = [(a, b) for a, b in zip(ref.seq, r.seq) if a != "-" and b != "-"]
    ident = sum(a == b for a, b in pairs)
    cov = len(pairs) / len(str(ref.seq).replace("-", ""))
    print(f"{r.id}: identity {100 * ident / len(pairs):.1f}% over {len(pairs)} aligned residues; covers {100 * cov:.1f}% of the human protein")
