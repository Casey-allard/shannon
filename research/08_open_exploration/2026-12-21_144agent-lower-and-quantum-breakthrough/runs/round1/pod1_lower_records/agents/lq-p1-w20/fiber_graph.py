import os, re, json, itertools
from collections import Counter, defaultdict
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
LEAN = os.path.join(ROOT, "ShannonC7/TandonDataLower.lean")
def parse_trie7_lean(path, name):
    with open(path, encoding="utf-8") as f: txt = f.read()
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
fibs={}
for n in ["tB5","tPH5","tXV5","tX05","tXH5","tPV5"]:
    fibs[n]=sorted(parse_trie7_lean(LEAN,n))
fib=[fibs["tB5"], fibs["tPH5"], sorted(set(fibs["tXV5"])|set(fibs["tX05"])), fibs["tXH5"], fibs["tPV5"]]
with open("fibers.json","w") as f:
    json.dump({"tB5":fib[0],"tPH5":fib[1],"tXV5":fibs["tXV5"],"tX05":fibs["tX05"],"tXH5":fib[3],"tPV5":fib[4]}, f)
print("saved fibers.json sizes", [len(t) for t in fibs.values()])
def cyc(a,b):
    z=(a-b)%7; return z if z<=3 else 7-z
def close(a,b): return all(cyc(x,y)<=1 for x,y in zip(a,b))
def cross(A,B):
    # count ordered pairs (a,b) with a in A,b in B, close
    return sum(1 for a in A for b in B if close(a,b))
print("fiber sizes", [len(A) for A in fib])
print("fiber cross-conflict matrix (i,j):")
cf=[[cross(fib[i],fib[j]) for j in range(5)] for i in range(5)]
for i in range(5): print(i,cf[i])
# compatible pairs: cross conflicts zero (note self: independent set => only diagonal self-conflict = |fib| so self not zero)
compat=[[cf[i][j]==0 for j in range(5)] for i in range(5)]
print("compat (distinct pairs with zero cross conflicts):")
for i in range(5): print(i, compat[i])
# allowed subsets: all pairs compatible AND union independent (cross conflicts among distinct members zero)
allowed=[]
for mask in range(32):
    idx=[i for i in range(5) if mask>>i&1]
    ok=True
    for a in range(len(idx)):
        for b in range(a+1,len(idx)):
            if not compat[idx[a]][idx[b]]: ok=False
    if not ok: continue
    U=set()
    for i in idx: U|=set(fib[i])
    weight=len(U)
    allowed.append((mask,tuple(idx),weight))
print("allowed subsets (mask, colors, union weight):")
for m,c,w in allowed: print("  ",m,c,w)
# current solution masks
# load seed and get prefix -> union
SEED = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..","..","..","..","..","seeds","d8_M12143.txt"))
pts=[]
with open(SEED) as f:
    for line in f:
        s=line.strip()
        if s and not s.startswith('#'): pts.append(tuple(int(t) for t in s.split()))
g=defaultdict(set)
for p in pts: g[p[:3]].add(p[3:])
# identify for each prefix which fibers combination equals its tail set
sets=[set(x) for x in fib]
for idxlist in [ (0,1),]:
    pass
def find_mask(T):
    for m,c,w in allowed:
        if w==len(T):
            U=set()
            for i in c: U|=sets[i]
            if U==T: return m
    return None
cur={}
for u,T in g.items():
    cur[u]=find_mask(T)
print("current mask counts:", Counter(cur.values()))
print("current total weight:", sum(dict((m,w) for m,c,w in allowed)[m] for m in cur.values() if m is not None), "actual M", len(pts))
