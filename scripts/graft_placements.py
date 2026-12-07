import json
import re
import sys
from pathlib import Path

JPLACE, OUT = Path(sys.argv[1]), Path(sys.argv[2])
WEIGHTS = Path(sys.argv[3]) if len(sys.argv) > 3 else None
PUBLISHED = Path(sys.argv[4]) if len(sys.argv) > 4 else None
QUERY = "__LWR"


class Node:
    __slots__ = ("children", "label", "length", "edge")

    def __init__(self):
        self.children, self.label, self.length, self.edge = [], "", None, None


def parse(nwk):
    pos = 0

    def take(pat):
        nonlocal pos
        m = re.compile(pat).match(nwk, pos)
        if not m:
            return None
        pos = m.end()
        return m

    def node():
        nonlocal pos
        n = Node()
        if nwk[pos] == "(":
            pos += 1
            while True:
                n.children.append(node())
                if nwk[pos] == ",":
                    pos += 1
                    continue
                break
            pos += 1  # ')'
        m = take(r"[^,():;{}\[\]]*")
        n.label = (m.group(0).strip() if m else "")
        while pos < len(nwk) and nwk[pos] in ":{":
            if nwk[pos] == ":":
                m = take(r":(-?[\d.eE+-]+)")
                n.length = float(m.group(1))
            else:
                m = take(r"\{(\d+)\}")
                n.edge = int(m.group(1))
        return n

    root = node()
    return root


def write(n):
    inner = f"({','.join(write(c) for c in n.children)})" if n.children else ""
    out = inner + n.label
    if n.length is not None:
        out += f":{n.length:.6f}"
    return out


data = json.loads(JPLACE.read_text())
root = parse(data["tree"])

by_edge, parent_of = {}, {}
stack = [root]
while stack:
    n = stack.pop()
    if n.edge is not None:
        by_edge[n.edge] = n
    for c in n.children:
        parent_of[id(c)] = n
        stack.append(c)

f = data["fields"]
iw, ie = f.index("like_weight_ratio"), f.index("edge_num")
idl, ipl = f.index("distal_length"), f.index("pendant_length")

rows = []
for pq in data["placements"]:
    name = pq["n"][0]
    best = max(pq["p"], key=lambda p: p[iw])
    target = by_edge[best[ie]]
    parent = parent_of.get(id(target))
    if parent is None:
        continue
    L = target.length if target.length is not None else 0.0
    distal = min(max(best[idl], 0.0), L)

    tip = Node()
    tip.label = f"{name}__LWR{best[iw]:.2f}"
    tip.length = max(best[ipl], 1e-6)

    mid = Node()                      # new internal node on the target edge
    mid.length = max(L - distal, 1e-6)
    mid.children = [target, tip]
    target.length = max(distal, 1e-6)

    parent.children[parent.children.index(target)] = mid
    parent_of[id(mid)], parent_of[id(target)], parent_of[id(tip)] = parent, mid, mid
    rows.append((name, best[iw], best[ipl], best[ie]))

def tipsets(n, store):
    s = frozenset([n.label]) if not n.children else frozenset().union(*(tipsets(c, store) for c in n.children))
    store[id(n)] = s
    return s


if PUBLISHED:
    pub, pub_tips, labels = parse(PUBLISHED.read_text().strip()), {}, {}
    tipsets(pub, pub_tips)
    stack = [pub]
    while stack:
        n = stack.pop()
        if n.children and n.label:
            labels[pub_tips[id(n)]] = n.label
        stack.extend(n.children)
    graft_tips = {}
    tipsets(root, graft_tips)
    hit = miss = skipped = 0
    stack = [root]
    while stack:
        n = stack.pop()
        if n.children:
            if any(not c.children and QUERY in c.label for c in n.children):
                n.label, skipped = "", skipped + 1
            else:
                lab = labels.get(frozenset(x for x in graft_tips[id(n)] if QUERY not in x))
                if lab is None:
                    n.label, miss = "", miss + 1
                else:
                    n.label, hit = lab, hit + 1
        stack.extend(n.children)
    print(f"{hit} nodes labelled, {miss} without a match, {skipped} insertion nodes left blank")

OUT.write_text(write(root) + ";\n")
print(f"{len(rows)} queries grafted -> {OUT}")
if WEIGHTS:
    with open(WEIGHTS, "w") as fh:
        fh.write("query\tlwr\tpendant_length\tedge\n")
        for name, w, pl, e in rows:
            fh.write(f"{name}\t{w:.4f}\t{pl:.4f}\t{e}\n")
    print("weights ->", WEIGHTS)
