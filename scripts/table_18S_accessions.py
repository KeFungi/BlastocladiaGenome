import csv
import json
import time
import urllib.request
import xml.etree.ElementTree as ET

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url):
    for _ in range(3):
        try:
            return urllib.request.urlopen(url).read()
        except Exception:
            time.sleep(3)
    raise SystemExit("eutils did not answer")

def read_acc(path):
    return {l.strip().split(".")[0] for l in open(path) if l.strip()}

acc = sorted(read_acc("rDNA_phylogeny/18S.acc"))
porter = read_acc("rDNA_phylogeny/18S_porter.acc")
mbio = read_acc("rDNA_phylogeny/18S_mbio.acc")

d = json.loads(get(E + "esummary.fcgi?db=nuccore&retmode=json&id=" + ",".join(acc)))["result"]
recs = [v for k, v in d.items() if k != "uids"]
if len(recs) != len(acc):
    raise SystemExit("resolved %d of %d accessions" % (len(recs), len(acc)))

lin = {}
tax = sorted({str(v["taxid"]) for v in recs})
for i in range(0, len(tax), 200):
    x = ET.fromstring(get(E + "efetch.fcgi?db=taxonomy&id=" + ",".join(tax[i:i + 200])))
    for t in x.findall("Taxon"):
        lin[t.findtext("TaxId")] = (t.findtext("ScientificName"), t.findtext("Lineage") or "")
    time.sleep(1)

SRC = {(True, True): "Porter et al. 2011 and Seto et al. 2023",
       (True, False): "Porter et al. 2011",
       (False, True): "Seto et al. 2023"}

rows = []
for v in sorted(recs, key=lambda r: r["accessionversion"]):
    organism, lineage = lin[str(v["taxid"])]
    bare = v["accessionversion"].split(".")[0]
    rows.append({"accession": v["accessionversion"], "organism": organism,
                 "phylum": next((p for p in lineage.split("; ") if p.endswith("mycota")), ""),
                 "length_bp": v["slen"],
                 "used in": SRC[(bare in porter, bare in mbio)],
                 "ncbi_title": v["title"]})

# amplicons from metadata/rdna_amplicons.csv, length from the sequence file
for a in csv.DictReader(open("metadata/rdna_amplicons.csv")):
    seq = "".join(l.strip() for l in open(a["file"]) if not l.startswith(">"))
    rows.append({"accession": a["accession"], "organism": a["organism"],
                 "phylum": "Blastocladiomycota", "length_bp": len(seq),
                 "used in": "this study",
                 "ncbi_title": f"{a['organism']} {a['strain']} 18S rRNA gene, partial sequence"})

with open("tables/rdna_18S_accessions.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(len(rows), "sequences -> tables/rdna_18S_accessions.csv")
