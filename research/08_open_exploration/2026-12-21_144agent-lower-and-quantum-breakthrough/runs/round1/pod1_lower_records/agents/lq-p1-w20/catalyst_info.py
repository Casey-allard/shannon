import os, re, json
from collections import Counter, defaultdict
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
LEAN = os.path.join(ROOT, "ShannonC7/TandonDataLower.lean")
CAT = os.path.join(ROOT, "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json")
def parse_trie7_lean(path, name):
    with open(path, encoding="utf-8") as f:
        txt = f.read()
    m = re.search(rf"def\s+{re.escape(name)}\s*:\s*Trie7\s+5\s*:=\s*", txt)
    toks = re.findall(r"\.n|\.l|\.e|\(|\)", txt[m.end():])
    idx=0
    def parse_node(depth):
        nonlocal idx
        tok=toks[idx]
        if tok=="(":
            idx+=1; r=parse_node(depth); assert toks[idx]==")"; idx+=1; return r
        if tok==".e": idx+=1; return []
        if tok==".l": idx+=1; return [()]
        if tok==".n":
            idx+=1; out=[]
            for d in range(7):
                for t in parse_node(depth-1): out.append((d,)+t)
            return out
        raise ValueError(tok)
    return parse_node(5)
names=["tB5","tPH5","tXV5","tX05","tXH5","tPV5"]
fibs={}
for n in names:
    s=sorted(parse_trie7_lean(LEAN,n)); fibs[n]=set(s)
    print(n, len(s), s[:2])
print("tXV5|tX05", len(fibs["tXV5"]|fibs["tX05"]), "inter", len(fibs["tXV5"]&fibs["tX05"]))
for a in names:
    for b in names:
        if a<b:
            print(a,b,"intersection",len(fibs[a]&fibs[b]))
with open(CAT, encoding="utf-8") as f: d=json.load(f)
print("keys", sorted(d.keys()))
vs=d["vertices"]
print("num catalyst vertices", len(vs))
print("h counts", Counter(int(h) for h,u in vs))
# u coordinates length
print("sample", vs[:3])
us=Counter(tuple(int(x) for x in u) for h,u in vs)
print("distinct u",len(us),"multiplicities",Counter(us.values()))
# now map fibers: fibidx {0:tB5,1:tPH5,2:tXV5|tX05,3:tXH5,4:tPV5}
fib={0:fibs["tB5"],1:fibs["tPH5"],2:fibs["tXV5"]|fibs["tX05"],3:fibs["tXH5"],4:fibs["tPV5"]}
print("fib sizes", {k:len(v) for k,v in fib.items()})
# For each u, union of fib[(2h)%5] over its h's
uidx=defaultdict(set)
for h,u in vs: uidx[tuple(int(x) for x in u)].add((2*int(h))%5)
print("u -> fiber index sets:")
c=Counter(tuple(sorted(s)) for s in uidx.values())
print(c)
