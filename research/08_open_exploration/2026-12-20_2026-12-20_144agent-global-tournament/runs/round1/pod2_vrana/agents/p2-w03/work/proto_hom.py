import numpy as np, itertools, json
import gutil as gl
G={
 'K2':gl.clique_graph(2),
 'P6':gl.path(6),
 'C5':gl.cycle(5),
 'C7':gl.cycle(7),
 'Cbar7':gl.complement(gl.cycle(7)),
 'C9':gl.cycle(9),
 'Pet':gl.petersen(),
}
def homs(A,B,limit=5):
    n=A.shape[0]; m=B.shape[0]
    nbr=[[j for j in range(m) if B[i,j]] for i in range(m)]
    # order domain by degree desc
    order=sorted(range(n), key=lambda i:-int(A[i].sum()))
    res=[]
    assign=[-1]*n
    def rec(k):
        if len(res)>=limit: return
        if k==n:
            res.append(tuple(assign)); return
        v=order[k]
        # candidate images: must be adjacent to images of neighbors assigned
        cand=range(m)
        for u in range(n):
            if A[v,u] and assign[u]>=0:
                cand=[w for w in cand if B[w,assign[u]]]
                if not cand: return
        for w in cand:
            assign[v]=w
            rec(k+1)
            assign[v]=-1
            if len(res)>=limit: return
    rec(0)
    return res
names=list(G)
print('co-hom order: T <= G iff hom(bar G -> bar T)')
comps={k:gl.complement(v) for k,v in G.items()}
for Hn in names:
    for Gn in names:
        if Hn==Gn: continue
        # T=H, G=G: check hom bar G -> bar H
        hs=homs(comps[Gn],comps[Hn],limit=3)
        if hs:
            print(f'{Hn} <= {Gn}  (hom bar {Gn} -> bar {Hn}) count>={len(hs)}', 'e.g.', hs[0])
