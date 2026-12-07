import re
import sys
from pathlib import Path

GFF, FASTA, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
GENES = [g.lower() for g in sys.argv[4:]]

CODE1 = {}
bases = "TCAG"
aas = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
i = 0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODE1[b1 + b2 + b3] = aas[i]
            i += 1
CODE4 = dict(CODE1, TGA="W")          # mould mitochondrial code


def translate(seq, table):
    out = []
    for i in range(0, len(seq) - 2, 3):
        out.append(table.get(seq[i:i+3].upper(), "X"))
    return "".join(out)


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


# the sequence, from a fasta or from the ORIGIN block of a GenBank file
contig, in_origin = [], False
genbank = FASTA.suffix in (".gb", ".gbk", ".gbf")
for line in open(FASTA):
    if genbank:
        if line.startswith("ORIGIN"):
            in_origin = True
        elif line.startswith("//"):
            in_origin = False
        elif in_origin:
            contig.append(re.sub(r"[^A-Za-z]", "", line))
    elif not line.startswith(">"):
        contig.append(line.strip())
contig = "".join(contig).upper()

exons, trans, strand = {}, {}, {}
for line in open(GFF):
    if line.startswith("#"):
        continue
    c = line.rstrip("\n").split("\t")
    if len(c) < 9 or c[2] != "CDS":
        continue
    m = re.search(r"(?:gene=|Name=)([A-Za-z0-9]+)", c[8])
    if not m:
        continue
    g = m.group(1).lower()
    exons.setdefault(g, []).append((int(c[3]), int(c[4])))
    strand[g] = c[6]
    t = re.search(r"translation=([A-Z*]+)", c[8])
    if t:
        trans[g] = t.group(1)

OUT.mkdir(parents=True, exist_ok=True)
seq_id = Path(FASTA).stem
print(f"{'gene':8s} {'exons':>5s} {'nt':>6s} {'aa':>5s}  code4  code1  note")
for g in sorted(exons):
    if GENES and g not in GENES:
        continue
    parts = sorted(set(exons[g]))
    dna = "".join(contig[a-1:b] for a, b in parts)
    if strand[g] == "-":
        dna = revcomp(dna)
    p4, p1 = translate(dna, CODE4).rstrip("*"), translate(dna, CODE1).rstrip("*")
    ref = trans.get(g, "")
    ok4 = "match" if ref and p4 == ref else ("-" if ref else "no ref")
    ok1 = "match" if ref and p1 == ref else ("-" if ref else "no ref")
    note = ""
    if "*" in p4:
        note = f"{p4.count('*')} internal stop under code 4"
    (OUT / f"{g}.fasta").write_text(f">{seq_id} - {g} CDS\n{dna}\n")
    print(f"{g:8s} {len(parts):5d} {len(dna):6d} {len(p4):5d}  {ok4:5s}  {ok1:5s}  {note}")
