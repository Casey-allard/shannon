"""Recover candidate physical plans from pinned Ocean. Only extraction imports upstream code."""

import json
import sys
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path

manifest = Path("SHA256SUMS").read_bytes()
assert (
    sha256(manifest).hexdigest()
    == "ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169"
)
for entry in manifest.decode().splitlines():
    digest, name = entry.split("  ", 1)
    assert sha256(Path(name).read_bytes()).hexdigest() == digest
sys.path.insert(0, str(Path("witness").resolve()))
import verify_compass as v

o = sys.modules["custom_graph"].Graph
old = o.atom
physical = {}


@cache
def atom(self, i):
    words = tuple(sorted(self.leaves[i]))
    assert len(set(words)) == len(words)
    # Preserve different physical sets even when the counts agree.
    k = old(self, i)
    key = "physical", words
    if key not in self.ids:
        j = len(self.nodes)
        self.ids[key] = j
        self.nodes.append(self.nodes[k])
        physical[j] = words
    return self.ids[key]


o.atom = atom
d = v.load(Path("witness").resolve())
doc, tables, forest, depth, width, c = v.v.integer.setup(v.v.schedule)
print("setup", len(c.nodes), len(physical))
plans = []
for k, row in enumerate(tables, 1):
    for j, (tag, t) in enumerate(row):
        a = c.alternate(d["continuations"][k - 1][j].get("branch", 0))
        tree = None if v.w.decode(tag)[0] in ("base", "small") else t[0]
        p = list(a.plan(k, tag, tree))
        plans.append((k, j, p))
    print(k, len(c.nodes), len(physical), flush=True)
print(Counter(x for x, _ in c.nodes))
print(Counter(len(p) for k, j, p in plans).most_common(8))
with open(sys.argv[1], "x") as f:
    json.dump((c.wild, c.nodes, physical, plans), f, separators=(",", ":"))
