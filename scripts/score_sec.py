import csv
import glob
import os
import re

# exactly as selenoprofiles names them, case included
PROFILES = ["SEPHS2", "pstk", "SecS", "eEFsec", "SBP2", "secp43"]

meta = {r["Genomeid"]: r for r in csv.DictReader(open("metadata/genome_machine.csv"))}
ids = [(v["Namecode"] if v["focal"] == "yes" else k) for k, v in meta.items() if v["ingroup"] == "yes"]
label = {(v["Namecode"] if v["focal"] == "yes" else k): v["species"]
         for k, v in meta.items() if v["ingroup"] == "yes"}

rows, missing = [], []
for gid in ids:
    if not glob.glob(f"selenoprofiles/{gid}/*/output"):
        missing.append(gid)
        continue
    hits = {}
    for f in glob.glob(f"selenoprofiles/{gid}/*/output/*.p2g"):
        m = re.match(r"(.+?)\.\d+\.(.+)\.p2g$", os.path.basename(f))
        if not m:
            continue
        # every prediction kept, with predictor and AWSIc z-score
        txt = open(f).read().split("\n")
        z = next((l.split()[-1] for l in txt if "AWSIc:" in l), "")
        prog = next((l.split()[-1] for l in txt if l.startswith("-Program")), "")
        hits.setdefault(m.group(1), []).append((m.group(2), prog, z))
    for p in PROFILES:
        got = hits.get(p, [])
        rows.append({"genome_id": gid, "species": label[gid], "component": p,
                     "n": len(got),
                     "labels": ";".join(sorted({g[0] for g in got})),
                     "predictors": ";".join(sorted({g[1] for g in got})),
                     "awsic_z": ";".join(sorted({g[2] for g in got}))})

with open("tables/sec_machinery.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["genome_id", "species", "component", "n", "labels", "predictors", "awsic_z"])
    w.writeheader()
    w.writerows(rows)

done = [g for g in ids if g not in missing]
present = {g: sum(1 for r in rows if r["genome_id"] == g and r["n"]) for g in done}
print(len(done), "of", len(ids), "genomes ->", "tables/sec_machinery.csv")
for g in done:
    print(f"  {g:18} {present[g]} of {len(PROFILES)} components")
if missing:
    print("NOT RUN, absent from the table:", ", ".join(missing))
