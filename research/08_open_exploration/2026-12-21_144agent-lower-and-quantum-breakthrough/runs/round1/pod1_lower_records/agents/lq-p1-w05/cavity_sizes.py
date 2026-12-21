"""Quick coverage + cavity-size probe (no exact alpha yet)."""
import json, os, time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d5_M367.txt")
pts = []
with open(SEED) as f:
    for line in f:
        s = line.strip()
        if s and not s.startswith("#"):
            pts.append(tuple(int(t) for t in s.split()))
n = len(pts)
V = 7 ** 5
cov = [None] * V
for i, p in enumerate(pts):
    for d0 in (-1, 0, 1):
        a0 = (p[0] + d0) % 7
        for d1 in (-1, 0, 1):
            a1 = (p[1] + d1) % 7
            for d2 in (-1, 0, 1):
                a2 = (p[2] + d2) % 7
                for d3 in (-1, 0, 1):
                    a3 = (p[3] + d3) % 7
                    for d4 in (-1, 0, 1):
                        a4 = (p[4] + d4) % 7
                        idx = ((((a0 * 7 + a1) * 7 + a2) * 7 + a3) * 7 + a4)
                        if cov[idx] is None:
                            cov[idx] = [i]
                        else:
                            cov[idx].append(i)
cov_sizes = Counter(len(c) for c in cov)
print("coverage size hist", sorted(cov_sizes.items()))
print("max cov size", max(cov_sizes))

def C_of_R(R):
    Rset = set(R)
    return [idx for idx, c in enumerate(cov) if len(c) and all(i in Rset for i in c)]

print("=== 1D fibers ===")
fib = {}
for c in range(5):
    for v in range(7):
        R = [i for i in range(n) if pts[i][c] == v]
        cav = C_of_R(R)
        fib[(c, v)] = (len(R), len(cav))
        print(f"c{c}={v}: removed {len(R)}, cavity {len(cav)}")
print("fiber cavity size stats: min", min(x[1] for x in fib.values()), "max", max(x[1] for x in fib.values()))

print("=== 2D slices ===")
sl = []
for c1 in range(5):
    for c2 in range(c1 + 1, 5):
        for a1 in range(7):
            for a2 in range(7):
                R = [i for i in range(n) if pts[i][c1] == a1 and pts[i][c2] == a2]
                if not R:
                    continue
                cav = C_of_R(R)
                sl.append((c1, c2, a1, a2, len(R), len(cav)))
sizes = [x[5] for x in sl]
print("n slices", len(sl), "cavity sizes min/median/max", min(sizes), sorted(sizes)[len(sizes)//2], max(sizes))
print("top 20 slices by cavity size:")
for x in sorted(sl, key=lambda t: -t[5])[:20]:
    print(x)
out = {"fibers": [{"c": c, "v": v, "removed": fib[(c,v)][0], "cavity": fib[(c,v)][1]} for c in range(5) for v in range(7)],
       "slices": [{"c1": a, "c2": b, "a1": x, "a2": y, "removed": r, "cavity": cc} for a, b, x, y, r, cc in sl],
       "coverage_hist": sorted(cov_sizes.items())}
with open(os.path.join(HERE, "cavity_sizes.json"), "w") as f:
    json.dump(out, f, indent=1)
