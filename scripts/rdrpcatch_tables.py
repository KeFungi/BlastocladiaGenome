import csv
import glob
import os
import re

MIN_DB = 2
COL = "Total_databases_that_the_sequence_was_detected(No_of_Profiles)"

meta = {re.sub(r"\.(genomic|final)$", "",
               re.sub(r"\.(genomic\.)?fasta$", "", os.path.basename(r["fastapath"]))): r["species"]
        for r in csv.DictReader(open("metadata/genome_machine.csv"))}
focal = next(r for r in csv.DictReader(open("metadata/genome_machine.csv")) if r["focal"] == "yes")

def read(path):
    with open(path) as f:
        return [r for r in csv.DictReader(f, delimiter="\t")
                if r[COL].count("=") >= MIN_DB]

# the transcriptome, searched under both genetic codes
tx = []
for code in (1, 4):
    p = f"RNAvirus_screen/rdrpcatch_code{code}/contigs.500_rdrpcatch_output_annotated.tsv"
    for r in read(p):
        tx.append({"contig": r["Sequence_name"], "genetic_code": code,
                   "length_aa": r["Sequence_length(AA)"],
                   "databases": r[COL].count("="), "profiles": r[COL],
                   "best_database": r["Best_hit_Database"],
                   "best_profile": r["Best_hit_profile_name"],
                   "evalue": r["Best_hit_e-value"], "bitscore": r["Best_hit_bitscore"]})
with open("tables/rdrpcatch_transcriptome.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tx[0])); w.writeheader(); w.writerows(tx)

# genomes: ViralRecall pyrodigal proteins, header carries contig and coordinates
gen = []
for d in sorted(glob.glob("RNAvirus_screen/rdrpcatch_prot/*")):   # table 11 only
    gid = os.path.basename(d)
    hits = glob.glob(f"{d}/*_rdrpcatch_output_annotated.tsv")
    if not hits:
        continue
    coord = {}
    for line in open(f"viralrecall/out/{gid}.faa"):
        if line.startswith(">"):
            p = line[1:].split(" # ")
            coord[p[0]] = (p[1], p[2], p[3])
    for r in read(hits[0]):
        s = r["Sequence_name"]
        start, end, strand = coord.get(s, ("", "", ""))
        gen.append({"genome": meta.get(gid, gid), "genome_id": gid,
                    "contig": re.sub(r"_\d+$", "", s), "protein": s,
                    "start": start, "end": end, "strand": strand,
                    "databases": r[COL].count("="), "profiles": r[COL],
                    "best_profile": r["Best_hit_profile_name"],
                    "evalue": r["Best_hit_e-value"], "bitscore": r["Best_hit_bitscore"]})
with open("tables/rdrpcatch_genomes.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(gen[0])); w.writeheader(); w.writerows(gen)

# tables/rnaseq_viral_hits.csv: one row per contig, E-value per genetic code, blastn match to the assembly
blast = {}
for ln in os.popen("blastn -query RNAvirus_screen/contigs.500.fasta "
                   f"-subject {focal['fastapath']} -evalue 1e-10 "
                   "-outfmt '6 qseqid sseqid pident length qlen sstart send' 2>/dev/null"):
    c = ln.rstrip("\n").split("\t")
    blast.setdefault(c[0], c[1:])

# TPM of the annotated transcript each contig maps onto, libraries A-D (A, B aerobic; C, D anaerobic)
LIBS = sorted(glob.glob("RNAseq/quant/*_quant/quant.sf"))
tpm = {}
for i, f in enumerate(LIBS):
    for r in csv.DictReader(open(f), delimiter="\t"):
        tpm.setdefault(r["Name"], [0.0] * len(LIBS))[i] = float(r["TPM"])

mrna = []
for ln in open(focal["gffpath"]):
    if ln.startswith("#"):
        continue
    c = ln.rstrip("\n").split("\t")
    if len(c) < 9 or c[2] != "mRNA":
        continue
    mrna.append((c[0], int(c[3]), int(c[4]), c[8].split("ID=")[1].split(";")[0]))

def gene_tpm(b):
    """TPM of the annotated transcript the contig's genomic match falls in."""
    if not b[0] or not b[4]:
        return "", [""] * len(LIBS)
    lo, hi = sorted((int(b[4]), int(b[5])))
    hit = [m for m in mrna if m[0] == b[0] and m[1] < hi and m[2] > lo]
    if not hit:
        return "", [""] * len(LIBS)
    g = max(hit, key=lambda m: min(m[2], hi) - max(m[1], lo))
    v = tpm.get(g[3])
    return g[3], ([f"{x:.2f}" for x in v] if v else [""] * len(LIBS))

seq, name = {}, None
for ln in open("RNAvirus_screen/contigs.500.fasta"):
    if ln.startswith(">"):
        name = ln[1:].split()[0]; seq[name] = []
    else:
        seq[name].append(ln.strip())

by_contig = {}
for r in tx:
    by_contig.setdefault(r["contig"], {})[r["genetic_code"]] = r
rows = []
for c, d in by_contig.items():
    r = d.get(1) or d.get(4)
    b = blast.get(c, ["", "", "", "", "", ""])
    gid, gtpm = gene_tpm(b)
    rows.append({"contig": c, "length_bp": b[3] if b[3] else "",
                 "kmer_coverage": c.split("_cov_")[1],
                 "databases": r["databases"], "profiles": r["profiles"],
                 "best_profile": r["best_profile"],
                 "evalue_code1": d.get(1, {}).get("evalue", ""),
                 "evalue_code4": d.get(4, {}).get("evalue", ""),
                 "bitscore": r["bitscore"],
                 "genome_scaffold": b[0], "identity_pct": b[1], "aligned_bp": b[2],
                 "genome_gene": gid,
                 "TPM_A/B/C/D": "/".join(gtpm),
                 "sequence": "".join(seq.get(c, []))})
rows.sort(key=lambda r: float(r["evalue_code1"] or 1))
with open("tables/rnaseq_viral_hits.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("tables/rnaseq_viral_hits.csv: %d contigs" % len(rows))

print("transcriptome: %d hits at >=%d databases" % (len(tx), MIN_DB))
print("genomes      : %d hits at >=%d databases, in %d of %d genomes"
      % (len(gen), MIN_DB, len({g["genome"] for g in gen}),
         len(glob.glob("RNAvirus_screen/rdrpcatch_prot/*"))))
for g in gen:
    print("   %-18s %-14s %s-%s  dbs=%d  E=%s" % (g["genome"], g["contig"], g["start"], g["end"], g["databases"], g["evalue"]))
