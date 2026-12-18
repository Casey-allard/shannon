"""02a: enumerate exact type classes T_P of C5^{\boxtimes n} for n=2,3,4 and their basic data."""
import itertools, json, math
from collections import defaultdict

def cyc_dist(a,b):
    d = (a-b) % 5
    return min(d, 5-d)

def class_graph(n, counts):
    """vertices = words with given letter counts; adjacency = strong-product C5 adjacency."""
    letters = []
    for i,c in enumerate(counts):
        letters += [i]*c
    words = sorted(set(itertools.permutations(letters)))
    idx = {w:i for i,w in enumerate(words)}
    adj = [[False]*len(words) for _ in words]
    for i,w in enumerate(words):
        for j in range(i+1,len(words)):
            v = words[j]
            if all(cyc_dist(w[t], v[t]) <= 1 for t in range(n)):
                adj[i][j] = adj[j][i] = True
    return words, adj

def alpha_bruteforce(adj):
    N=len(adj); best=0
    # simple branch and bound (N<=6 for n<=3; for n<=4 up to 24)
    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best: return
        if cand==0:
            best=max(best,size); return
        # choose pivot
        v = (cand & -cand).bit_length()-1
        rec(cand & ~(1<<v), size)
        nb = 0
        for u in range(N):
            if adj[v][u]: nb |= 1<<u
        rec(cand & ~(1<<v) & ~nb, size+1)
    rec((1<<N)-1, 0)
    return best

out={}
for n in (2,3):
    rows=[]
    for c in itertools.product(range(n+1), repeat=5):
        if sum(c)!=n: continue
        words, adj = class_graph(n,c)
        N=len(words); E=sum(sum(r) for r in adj)//2
        a = alpha_bruteforce(adj)
        # degree sequence
        deg=sorted([sum(r) for r in adj])
        rows.append(dict(counts=list(c), size=N, edges=E, alpha=a, deg=deg))
    out[n]=rows
    print("n=",n,"num types",len(rows))
    # group by (size, edges, alpha, deg seq)
    from collections import Counter
    cnt=Counter((r["size"],r["edges"],r["alpha"],tuple(r["deg"])) for r in rows)
    for k,v in sorted(cnt.items(), key=lambda kv:(-kv[0][0],kv[0][1])):
        print("  size,edges,alpha,degseq:", k, "x",v)
    # show all non-isomorphic? print the max size class details
    for r in rows:
        if r["size"]>=4:
            print("   ", r["counts"], "size",r["size"],"edges",r["edges"],"alpha",r["alpha"],"deg",r["deg"][-5:])
with open("results/02a_typeclasses.json","w") as f: json.dump(out,f,indent=1)
