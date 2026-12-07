import re
import subprocess
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

MD = Path("mycodnaviridae")
REF = Path("data/gvog7/ncldv_GVOG7_reference.mafft_trimmed")
HMM = Path("viralrecall/db/NCLDV_markers.hmm")
PROT = MD / "mycodnaviridae.faa"
TBL = MD / "mycodnaviridae_markers.tblout"
OUT = MD / "gvog7_partitions.tsv"

ROW = {  # alignment tip  <-  proteome prefix in mycodnaviridae.faa
    "Allomyces_arbuscula_Burma_1F_Blastocladiomycota_virus": "Allomyces_arbusculus_Burma_1F",
    "Allomyces_javanicus_California_12_Blastocladiomycota_virus": "Allomyces_javanicus_California_12",
    "Blyttiomyces_helicus_Chytridiomycota_virus": "Blyttiomyces_helicus",
    "Chytriomyces_hyalinus_JEL345_Chytridiomycota_virus": "Chytriomyces_hyalinus_JEL345",
    "Synchytrium_microbalum_JEL0517_Chytridiomycota_virus": "Synchytrium_microbalum_JEL0517",
}


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


if not TBL.exists():
    subprocess.run(["hmmsearch", "--cpu", "6", "-E", "1e-10", "--tblout", str(TBL),
                    "-o", "/dev/null", str(HMM), str(PROT)], check=True)

best = {}
for line in open(TBL):
    if line.startswith("#"):
        continue
    f = line.split()
    prot, marker, score = f[0], f[2], float(f[5])
    taxon = prot.split("|")[0]
    cur = best.get((taxon, marker))
    if cur is None or score > cur[1]:
        best[(taxon, marker)] = (prot, score)

prots = read_fasta(PROT)
ref = read_fasta(REF)

aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score, aligner.mode = -11, -1, "local"

hits = []
for tip, prefix in ROW.items():
    row = ref[tip]
    cols = [i for i, c in enumerate(row) if c != "-"]
    res = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", row.replace("-", "").upper())
    for (taxon, marker), (prot, score) in sorted(best.items()):
        if taxon != prefix:
            continue
        q = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", prots[prot].upper().rstrip("*"))
        aln = aligner.align(res, q)[0]
        tb = aln.aligned[0]            # blocks on the row (target), not the protein
        lo, hi = int(tb[0][0]), int(tb[-1][1])
        frac = (hi - lo) / len(q)
        hits.append((marker, tip, cols[lo] + 1, cols[hi - 1] + 1, aln.score, frac))

hdr = f"{'marker':8s} {'taxon':34s} {'start':>6s} {'end':>6s} {'score':>8s} {'cov':>5s}"
print(hdr)
for marker, tip, start, end, score, frac in sorted(hits):
    print(f"{marker:8s} {tip.split('_virus')[0][:34]:34s} {start:6d} {end:6d} {score:8.0f} {frac:5.2f}")

with open(OUT, "w") as fh:
    fh.write("marker\ttaxon\tstart\tend\tscore\tcoverage\n")
    for marker, tip, start, end, score, frac in sorted(hits):
        fh.write(f"{marker}\t{tip}\t{start}\t{end}\t{score:.0f}\t{frac:.3f}\n")
print(f"\nwritten to {OUT}")
