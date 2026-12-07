import csv
from collections import defaultdict

meta = next(r for r in csv.DictReader(open("metadata/genome_machine.csv")) if r["focal"] == "yes")
name, label = meta["Namecode"], meta["label"]

hits = [(r["contig"], int(r["start"]), r["marker"], r["cds"])
        for r in csv.DictReader(open("tables/viral_region_genes.csv")) if r["genome"] == label]
hits += [(r["contig"], int(r["start"]), "RdRp", r["protein"])
         for r in csv.DictReader(open("tables/rdrpcatch_genomes.csv")) if r["genome_id"] == name]

def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}

faa = read_fasta(f"viralrecall/out/{name}.faa")
fna = read_fasta(f"viralrecall/out/{name}.cds.fasta")

n = defaultdict(int)
with open(f"viralrecall/{name}_viral_proteins.faa", "w") as out_aa, \
     open(f"viralrecall/{name}_viral_proteins.fna", "w") as out_nt:
    for contig, start, marker, prot in sorted(hits, key=lambda h: (h[0], h[1])):
        n[contig, marker] += 1
        head = f">{name}_{contig}_{marker}_{n[contig, marker]} {prot}\n"
        out_aa.write(head + faa[prot].rstrip("*") + "\n")
        out_nt.write(head + fna[prot] + "\n")
