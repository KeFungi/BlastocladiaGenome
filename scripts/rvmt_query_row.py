import csv
import gzip
import subprocess
from pathlib import Path

RV = Path("data/rvmt")
GLOBAL = RV / "210822m.77510.09.rt.afa.gz"
TREE = RV / "Duplopiviricetes_subtree.newick"
FOCAL = next(r for r in csv.DictReader(open("metadata/genome_machine.csv")) if r["focal"] == "yes")
QUERY_FAA = Path(f"viralrecall/{FOCAL['Namecode']}_viral_proteins.faa")
QUERY_ID = next(l[1:].split()[0] for l in open(QUERY_FAA) if l.startswith(">") and "_RdRp_" in l)
OUT = Path("rdrp_placement")


def read_fasta(handle):
    seqs, cur = {}, None
    for line in handle:
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


OUT.mkdir(parents=True, exist_ok=True)

nwk = TREE.read_text()
tips = {t.split(":")[0].strip() for t in nwk.replace("(", ",").replace(")", ",").split(",")}
tips = {t for t in tips if t and not t.replace(".", "").isdigit()}
print(f"{len(tips)} tips in the Duplopiviricetes subtree")

with gzip.open(GLOBAL, "rt") as fh:
    ref = read_fasta(fh)
print(f"{len(ref)} sequences in the global RVMT alignment, width {len(next(iter(ref.values())))}")

keep = {t: ref[t] for t in sorted(tips) if t in ref}
missing = sorted(tips - set(ref))
print(f"{len(keep)} tips found in the alignment, {len(missing)} missing")
if missing:
    print("  missing examples:", missing[:5])

sub = OUT / "duplopiviricetes_ref.aln"
with open(sub, "w") as fh:
    for k, s in keep.items():
        fh.write(f">{k}\n{s}\n")

q = OUT / "query.faa"
seq = read_fasta(open(QUERY_FAA))[QUERY_ID]
q.write_text(f">{QUERY_ID}\n{seq}\n")
print(f"query {QUERY_ID}, {len(seq)} aa")

added = OUT / "query_row.aln"
with open(added, "w") as fh:
    subprocess.run(["mafft", "--add", str(q), "--keeplength", "--anysymbol",
                    "--thread", "6", "--quiet", str(sub)],
                   stdout=fh, stderr=subprocess.DEVNULL, check=True)
row = read_fasta(open(added))[QUERY_ID]
(OUT / "query_rows.aln").write_text(f">{QUERY_ID}\n{row}\n")
idx = [i for i, c in enumerate(row) if c != "-"]
print(f"query row: {len(idx)} residues placed in columns {idx[0]+1}-{idx[-1]+1} of {len(row)}")
