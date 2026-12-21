import os
from collections import Counter, defaultdict
SEED = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..","..","..","..","..","seeds","d8_M12143.txt"))
pts=[]
with open(SEED) as f:
    for line in f:
        s=line.strip()
        if s and not s.startswith('#'): pts.append(tuple(int(t) for t in s.split()))
M=len(pts)
# prefix3 groups
g=defaultdict(list)
for p in pts: g[p[:3]].append(p[3:])
print("distinct prefix3:", len(g), "group size dist:", Counter(len(v) for v in g.values()))
# prefix2
g2=Counter(p[:2] for p in pts)
print("distinct prefix2:", len(g2), "size dist sample:", Counter(g2.values()))
g1=Counter(p[0] for p in pts); print("prefix1 sizes", g1)
# how many distinct tails
tails=Counter(p[3:] for p in pts)
print("distinct tails:", len(tails), "tail multiplicity dist:", Counter(tails.values()))
# For each prefix3, list the tail sets: are they translates of a base pattern?
pref_sorted=sorted(g)
for k in pref_sorted[:12]:
    print(k, len(g[k]), sorted(g[k])[:8], "...")
# Check if tails across prefixes are same set shifted?
