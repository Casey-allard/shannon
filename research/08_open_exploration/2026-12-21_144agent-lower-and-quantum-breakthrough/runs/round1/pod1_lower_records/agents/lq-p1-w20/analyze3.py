import os
from collections import Counter, defaultdict
SEED = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..","..","..","..","..","seeds","d8_M12143.txt"))
pts=[]
with open(SEED) as f:
    for line in f:
        s=line.strip()
        if s and not s.startswith('#'): pts.append(tuple(int(t) for t in s.split()))
g=defaultdict(list)
for p in pts: g[p[:3]].append(p[3:])
# group prefixes by exact tail set
byset=defaultdict(list)
for k,v in g.items():
    byset[tuple(sorted(v))].append(k)
print("number of distinct tail sets:", len(byset))
for i,(ts,prefs) in enumerate(sorted(byset.items(), key=lambda kv:-len(kv[0]))):
    print(f"--- tailset {i}: |T|={len(ts)}  #prefixes={len(prefs)}  prefixes={sorted(prefs)}")
    print("   first tails:", ts[:6])
