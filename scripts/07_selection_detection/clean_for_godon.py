#!/usr/bin/env python3
# usage: python clean_for_godon.py aln.fasta tree.nwk aln_clean.fasta tree_clean.nwk
import re, sys
from Bio import SeqIO, Phylo
from Bio.Seq import Seq

aln_in, tree_in, aln_out, tree_out = sys.argv[1:5]
MIN_CODONS = 40                      # adjust to taste
STOPS = {"TAA", "TAG", "TGA"}
flag_re = re.compile(r"-\d+([A-Z]*)-RA$")

keep = []
for r in SeqIO.parse(aln_in, "fasta"):
    s = str(r.seq).upper()
    m = flag_re.search(r.id)
    flags = m.group(1) if m else ""
    codons = [s[i:i+3] for i in range(0, len(s), 3)]
    full = [c for c in codons if "-" not in c]
    partial = [i+1 for i, c in enumerate(codons) if "-" in c and c != "---"]
    stops = [i+1 for i, c in enumerate(codons) if c in STOPS]
    if len(s) % 3:
        reason = "length not a multiple of 3"
    elif "P" in flags:
        reason = f"pseudogene flag ({flags})"
    elif stops:
        reason = f"stop codon(s) at {stops}"
    elif partial:
        reason = f"partial-gap codon(s) at {partial}"
    elif len(full) < MIN_CODONS:
        reason = f"only {len(full)} complete codons"
    else:
        reason = None
    if reason:
        print(f"drop {r.id}: {reason}", file=sys.stderr)
    else:
        r.seq = Seq(s)
        keep.append(r)

# drop codon columns that are now all gaps
L = len(keep[0].seq)
cols = [i for i in range(0, L, 3) if any(str(r.seq[i:i+3]) != "---" for r in keep)]
for r in keep:
    seq = str(r.seq)
    r.seq = Seq("".join(seq[i:i+3] for i in cols))
SeqIO.write(keep, aln_out, "fasta")

# prune tree to the kept sequences
ids = {r.id for r in keep}
tree = Phylo.read(tree_in, "newick")
for tip in tree.get_terminals():
    if tip.name not in ids:
        tree.prune(tip)
Phylo.write(tree, tree_out, "newick", format_branch_length="%g")

print(f"kept {len(keep)} sequences, {len(cols)} codons", file=sys.stderr)