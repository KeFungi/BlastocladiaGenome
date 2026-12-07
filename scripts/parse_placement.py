import json
import re
import sys
from pathlib import Path

JPLACE = Path(sys.argv[1])
MYCO = ("Blastocladiomycota_virus", "Chytridiomycota_virus")


class Node:
    __slots__ = ("children", "label", "edge", "tips")

    def __init__(self):
        self.children, self.label, self.edge, self.tips = [], None, None, None


def parse(nwk):
    pos = 0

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
            assert nwk[pos] == ")"
            pos += 1
        m = re.compile(r"[^,():;{}]*").match(nwk, pos)
        n.label = m.group(0).strip() or None
        pos = m.end()
        if pos < len(nwk) and nwk[pos] == ":":
            pos = re.compile(r":[^,(){};]*").match(nwk, pos).end()
        if pos < len(nwk) and nwk[pos] == "{":
            m = re.compile(r"\{(\d+)\}").match(nwk, pos)
            n.edge = int(m.group(1))
            pos = m.end()
        if pos < len(nwk) and nwk[pos] == ":":
            pos = re.compile(r":[^,(){};]*").match(nwk, pos).end()
            if pos < len(nwk) and nwk[pos] == "{":
                m = re.compile(r"\{(\d+)\}").match(nwk, pos)
                n.edge = int(m.group(1))
                pos = m.end()
        return n

    root = node()
    return root


def tips(n):
    if not n.children:
        n.tips = [n.label]
    else:
        n.tips = [t for c in n.children for t in tips(c)]
    return n.tips


data = json.loads(JPLACE.read_text())
root = parse(data["tree"])
tips(root)

by_edge, all_tips = {}, set(root.tips)
stack = [(root, None)]
while stack:
    n, parent = stack.pop()
    if n.edge is not None:
        by_edge[n.edge] = (n, parent)
    for c in n.children:
        stack.append((c, n))

fields = data["fields"]
iw, ie = fields.index("like_weight_ratio"), fields.index("edge_num")
ipl = fields.index("pendant_length")

print(f"{'query':24s} {'LWR':>6s} {'pend':>6s} {'clade below edge':>17s}  context")
for pq in data["placements"]:
    name = pq.get("n", pq.get("nm", [["?"]])[0])[0] if isinstance(pq.get("n", None), list) else pq["n"][0]
    best = max(pq["p"], key=lambda p: p[iw])
    node, parent = by_edge[best[ie]]
    below = node.tips
    sister = [t for t in (parent.tips if parent else []) if t not in set(below)]
    inside = any(t.endswith(MYCO) for t in below)
    near = any(t.endswith(MYCO) for t in (below + sister))
    tag = "INSIDE Mycodnaviridae" if inside else ("sister side has Mycodnaviridae" if near else "")
    show = below if len(below) <= 4 else [f"{len(below)} tips"]
    extra = (", ".join(t[:34] for t in (below if len(below) <= 4 else sister[:3])) or "root")
    print(f"{name:24s} {best[iw]:6.2f} {best[ipl]:6.2f} {str(len(below)):>17s}  {tag or extra[:60]}")

print("\nper query, placements holding 90% of the weight:")
for pq in data["placements"]:
    name = pq["n"][0]
    ps = sorted(pq["p"], key=lambda p: -p[iw])
    cum, keep = 0.0, []
    for p in ps:
        keep.append(p)
        cum += p[iw]
        if cum >= 0.9:
            break
    locs = []
    for p in keep:
        node, parent = by_edge[p[ie]]
        inside = any(t.endswith(MYCO) for t in node.tips)
        locs.append(f"{p[iw]:.2f}{'*' if inside else ''}")
    print(f"  {name:24s} {len(keep):3d} edges  {' '.join(locs[:8])}   (* = inside Mycodnaviridae)")
