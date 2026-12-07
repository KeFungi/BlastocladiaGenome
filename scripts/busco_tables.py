import csv
import glob
import os
import re
import sys

RUNS = sorted(glob.glob("busco/summary/*.full_table.tsv"))
if not RUNS:
    sys.exit("no busco/summary/*.full_table.tsv")

# run directories are named by Genomeid; runs with no table row are skipped
meta = {r["Genomeid"]: r for r in csv.DictReader(open("metadata/genome_machine.csv"))}

def short_summary(table):
    """the <genome>.short_summary.txt beside the marker table"""
    t = open(table.replace(".full_table.tsv", ".short_summary.txt")).read()
    g = lambda p, d="": (re.search(p, t).group(1) if re.search(p, t) else d)
    return {
        "busco_version":   g(r"BUSCO version is: (\S+)"),
        "lineage":         g(r"The lineage dataset is: (\S+)"),
        "lineage_creation": g(r"Creation date: ([\d-]+)"),
        "n_markers":       g(r"(\d+)\s+Total BUSCO groups searched"),
        "complete_pct":    g(r"C:([\d.]+)%"),
        "single_pct":      g(r"S:([\d.]+)%"),
        "dup_pct":         g(r"D:([\d.]+)%"),
        "frag_pct":        g(r"F:([\d.]+)%"),
        "missing_pct":     g(r"M:([\d.]+)%"),
        "complete_n":      g(r"(\d+)\s+Complete BUSCOs"),
        "single_n":        g(r"(\d+)\s+Complete and single-copy"),
        "dup_n":           g(r"(\d+)\s+Complete and duplicated"),
        "frag_n":          g(r"(\d+)\s+Fragmented BUSCOs"),
        "missing_n":       g(r"(\d+)\s+Missing BUSCOs"),
        "internal_stop_n": g(r"of which (\d+) contain internal stop codons", "0"),
        "scaffolds":       g(r"(\d+)\s+Number of scaffolds"),
        "total_length":    g(r"(\d+)\s+Total length"),
        "scaffold_n50":    g(r"\t(\S+ \S+)\tScaffold N50"),
    }

status, copies, order, rows = {}, {}, [], []
for run in RUNS:
    stem = os.path.basename(run).replace(".full_table.tsv", "")
    if stem not in meta:
        continue
    r = meta[stem]
    gid = r["Namecode"] if r["focal"] == "yes" else stem
    order.append(gid)
    seen = {}
    for ln in open(run):
        if ln.startswith("#"):
            continue
        c = ln.rstrip("\n").split("\t")
        if len(c) < 2:
            continue
        bid, st = c[0], c[1]
        seen.setdefault(bid, []).append(st)
    for bid, sts in seen.items():
        # a duplicated marker has one row per copy
        st = "D" if len(sts) > 1 else {"Complete": "S", "Duplicated": "D",
                                       "Fragmented": "F", "Missing": "M"}[sts[0]]
        status.setdefault(bid, {})[gid] = st
        copies.setdefault(bid, {})[gid] = 0 if st == "M" else len(sts)
    rows.append({"genome_id": gid, "strain": r["Strain"], **short_summary(run)})

hdr = ["genome_id", "strain", "busco_version", "lineage", "lineage_creation", "n_markers",
       "complete_pct", "single_pct", "dup_pct", "frag_pct", "missing_pct",
       "complete_n", "single_n", "dup_n", "frag_n", "missing_n", "internal_stop_n",
       "scaffolds", "total_length", "scaffold_n50"]
with open("busco/busco_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=hdr)
    w.writeheader()
    w.writerows(sorted(rows, key=lambda x: x["genome_id"]))

# matrices keyed by buscocode
code = {(v["Namecode"] if v["focal"] == "yes" else k): v["buscocode"]
        for k, v in meta.items() if v["buscocode"]}
cols = [g for g in order if g in code]
for name, tb, blank in (("busco_status_matrix.csv", status, "M"),
                        ("busco_copy_matrix.csv", copies, 0)):
    with open(f"busco/{name}", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["busco_id"] + [code[g] for g in cols])
        for bid in sorted(tb):
            w.writerow([bid] + [tb[bid].get(g, blank) for g in cols])

print(len(rows), "genomes,", len(status), "markers ->",
      "busco/busco_summary.csv, busco_status_matrix.csv, busco_copy_matrix.csv")
