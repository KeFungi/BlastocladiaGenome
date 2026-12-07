import csv
import re
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "efl/candidates.faa"
SKIP = set(sys.argv[2:])

def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)

hit = set()
for l in open("efl/hits.tsv"):
    f = l.split("\t")
    hit.add((f[0], f[1]))

out = []
for r in csv.DictReader(open("metadata/genome_machine.csv")):
    if r["set"] == "none":
        continue
    gid = re.sub(r"\.final$", "", r["Genomeid"])
    if gid in SKIP:
        continue
    want = {p for g, p in hit if g == gid}
    for n, s in read_fasta(r["proteinpath"]):
        if n in want:
            out.append((f"{gid}|{n}", s))
# the P. sedebokerense eEF1A seeds the search but is not an alignment reference
refs = {r["label"] for r in csv.DictReader(open("metadata/efl_references.csv"))
        if "reference" in r["role"]}
nref = 0
for n, s in read_fasta("efl/references.faa"):
    if n in refs:
        out.append((n, s)); nref += 1

with open(OUT, "w") as f:
    for n, s in out:
        f.write(">%s\n%s\n" % (n, s))
print(len(out) - nref, "candidates +", nref, "references ->", OUT)
