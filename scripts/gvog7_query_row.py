import csv
import subprocess
import sys
from pathlib import Path

MD = Path("mycodnaviridae")
REF = Path("data/gvog7/ncldv_GVOG7_reference.mafft_trimmed")
FOCAL = next(r for r in csv.DictReader(open("metadata/genome_machine.csv")) if r["focal"] == "yes")
STEM = Path(FOCAL["fastapath"]).name.removesuffix(".fasta")
PROTEOME = Path(sys.argv[1] if len(sys.argv) > 1 else f"viralrecall/out/{FOCAL['Namecode']}.faa")
MARKERS = Path(sys.argv[2] if len(sys.argv) > 2 else f"viralrecall/out/{STEM}_NCLDV_markers.tsv")
HMM = Path("viralrecall/db/NCLDV_markers.hmm")
OUT = MD / "placement"

WIDTH = 6748
BLOCKS = {  # marker -> first, last column (1-based, from gvog7_partitions.py)
    "PolB":  (1, 1949),
    "RNAPL": (1950, 3580),
    "SFII":  (3581, 4292),
    "A32":   (4710, 5016),
    "VLTF3": (6290, 6748),
}
ROWS_OUT = Path(sys.argv[3]) if len(sys.argv) > 3 else None
CONTIGS = sys.argv[4:] if len(sys.argv) > 4 else (
    [] if len(sys.argv) > 1 else
    ["scaffold_15", "scaffold_21", "scaffold_65", "scaffold_88", "scaffold_105"])


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


OUT.mkdir(parents=True, exist_ok=True)
ref = read_fasta(REF)
prot = read_fasta(PROTEOME)
assert all(len(s) == WIDTH for s in ref.values())

queries = []
for line in open(MARKERS).readlines()[1:]:
    contig, gene, marker, bits = line.split("\t")[:4]
    if (not CONTIGS or contig in CONTIGS) and marker in BLOCKS:
        queries.append((gene, marker, float(bits)))

# one block alignment per marker, shared by the queries that use it
block_file = {}
for marker, (a, b) in BLOCKS.items():
    blk = OUT / f"{marker}_block.faa"
    with open(blk, "w") as fh:
        for tip, s in ref.items():
            fh.write(f">{tip}\n{s[a-1:b].replace('?', '-')}\n")
    block_file[marker] = blk

rows = {}
print(f"{'query':30s} {'marker':7s} {'bits':>8s} {'aa':>5s} {'kept':>5s}  hmm check")
for gene, marker, bits in sorted(queries):
    a, b = BLOCKS[marker]
    name = f"{gene}_{marker}"
    q = OUT / f"{name}_query.faa"
    q.write_text(f">{name}\n{prot[gene].rstrip('*')}\n")
    added = OUT / f"{name}_added.aln"
    with open(added, "w") as fh:
        subprocess.run(["mafft", "--add", str(q), "--keeplength", "--anysymbol",
                        "--thread", "6", "--quiet", str(block_file[marker])],
                       stdout=fh, stderr=subprocess.DEVNULL, check=True)
    arow = read_fasta(added)[name].upper()
    assert len(arow) == b - a + 1, f"{name}: width {len(arow)}"

    chk = OUT / f"{name}_check.faa"
    chk.write_text(f">{name}\n{arow.replace('-', '')}\n")
    tbl = OUT / f"{name}_check.tbl"
    subprocess.run(["hmmsearch", "--cpu", "6", "-E", "1e-5", "--tblout", str(tbl),
                    "-o", "/dev/null", str(HMM), str(chk)], check=True)
    hits = [l.split() for l in open(tbl) if not l.startswith("#") and l.strip()]
    call = max(hits, key=lambda f: float(f[5]))[2] if hits else "none"
    flag = "ok" if call == marker else f"MISMATCH ({call})"
    print(f"{name:30s} {marker:7s} {bits:8.1f} {len(prot[gene]):5d} "
          f"{sum(c != '-' for c in arow):5d}  {flag}")

    row = ["-"] * WIDTH
    row[a-1:b] = list(arow)
    rows[name] = "".join(row)

with open(ROWS_OUT or OUT / "query_rows.aln", "w") as fh:
    for name, row in rows.items():
        fh.write(f">{name}\n{row}\n")
print(f"\n{len(rows)} single-protein query rows written to {ROWS_OUT or OUT / 'query_rows.aln'}")
