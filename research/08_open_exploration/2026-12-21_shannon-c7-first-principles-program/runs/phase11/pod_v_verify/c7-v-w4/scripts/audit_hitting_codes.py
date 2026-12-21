#!/usr/bin/env python3
"""Verify linear hit-property codes K<=F7^n (every nonzero codeword has coordinate in {3,4})
and the Alon-Furedi degree bound 2n>=6k => k/n<=1/3; direct sums of K0=span(1,2,3)."""
import itertools, json
P=7
def direct_sum(k):
    # n=3k; generator columns for K: in block j, columns e_j,2e_j,3e_j in F7^k
    cols=[]
    for j in range(k):
        for a in (1,2,3):
            g=[0]*k; g[j]=a; cols.append(tuple(g))
    return cols
out={}
for k in [1,2,3,4,5]:
    cols=direct_sum(k); n=len(cols); msgs=[m for m in itertools.product(range(P),repeat=k) if any(m)]
    bad=[]; hits_min=99
    for m in msgs:
        hits=sum(1 for g in cols if sum(m[t]*g[t] for t in range(k))%P in (3,4))
        if hits==0: bad.append(m)
        hits_min=min(hits_min,hits)
    # P(m)=prod((m.g)^2-9) mod7 ; on nonzero should 0, at 0 nonzero
    Pvals=[(m, __import__('math').prod(((sum(m[t]*g[t] for t in range(k))%P)**2-9)%P for g in cols)%P) for m in itertools.product(range(P),repeat=k)]
    zero_nonzero=all(v==0 for m,v in Pvals if any(m)); P0=[v for m,v in Pvals if not any(m)][0]
    out[str((k,n))]={"k":k,"n":n,"rate":k/n,"all_nonzero_hit":len(bad)==0,"bad":bad[:2],"min_hits":hits_min,
       "P_zero_on_nonzero":zero_nonzero,"P_at_0":P0,"deg_P":2*n,"deg_AF_lower":6*k,"2n_ge_6k":2*n>=6*k}
# test non-example: K spanned by columns e1? For k=2,n<6 should fail; exhaustive n=4 k=2 maybe not; skip
print(json.dumps(out,indent=2))
