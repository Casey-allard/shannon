import sys, os, json, hashlib
from collections import Counter, defaultdict

SEED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt")
SEED = os.path.normpath(SEED)

def load(path):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            pts.append(tuple(int(t) for t in line.split()))
    return pts

pts = load(SEED)
d = len(pts[0])
M = len(pts)
print("d", d, "M", M, "distinct", len(set(pts)))
for j in range(d):
    c = Counter(p[j] for p in pts)
    print("coord", j, [c.get(v,0) for v in range(7)], "min/max", min(c.values()), max(c.values()))
print("sorted corners:", sorted(pts)[:3], sorted(pts)[-3:])
# check hash
with open(SEED,'rb') as fb:
    b = fb.read()
print("seed sha256", hashlib.sha256(b).hexdigest())
# Check whether last two coordinates take special pattern
tail = Counter((p[-1],p[-2]) for p in pts)
print("last-two-coord pair counts:", dict(sorted(tail.items())))
# slice counts on coordinate 7/6 etc
