#!/usr/bin/env python3
"""Exact integer verification of the d=4 sum-14 (=7d/2) construction over Q."""
from fractions import Fraction
import json

active = [(0,3,1),(0,5,1),(1,0,1),(1,4,1),(2,6,1),(2,2,1),(3,1,1),
          (3,4,1),(4,5,1),(4,6,1),(5,0,1),(5,1,1),(6,3,1),(6,2,1)]
vecs = [
 (1,0,0,0),    # 0 (msg0,col3)
 (2,0,0,1),    # 1 (msg0,col5)
 (0,2,0,1),    # 2 (msg1,col0)
 (0,1,0,0),    # 3 (msg1,col4)
 (0,0,1,0),    # 4 (msg2,col6)
 (0,1,1,0),    # 5 (msg2,col2)
 (1,1,-1,-2),  # 6 (msg3,col1)
 (0,0,1,0),    # 7 (msg3,col4)
 (1,0,0,-2),   # 8 (msg4,col5)
 (1,1,0,-2),   # 9 (msg4,col6)
 (-5,1,0,-2),  # 10 (msg5,col0)
 (-6,1,-1,-2), # 11 (msg5,col1)
 (0,0,0,1),    # 12 (msg6,col3)
 (0,1,-1,1),   # 13 (msg6,col2)
]
def dot(u,v): return sum(a*b for a,b in zip(u,v))
def rank_Q(M):
    A=[[Fraction(x) for x in row] for row in M]
    r=0; nc=len(A[0]) if A else 0
    for c in range(nc):
        piv=next((i for i in range(r,len(A)) if A[i][c]!=0),None)
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for i in range(len(A)):
            if i!=r and A[i][c]!=0:
                f=A[i][c]; A[i]=[a-f*b for a,b in zip(A[i],A[r])]
        r+=1
        if r==len(A): break
    return r
n=len(active); d=4
forbidden=[]
for a in range(n):
    i,b,_=active[a]
    for c in range(a+1,n):
        j,bp,_=active[c]
        if i==j: continue
        if min((b-bp)%7,(bp-b)%7)<=1:
            forbidden.append((a,c))
nonzeros=[(a,c,dot(vecs[a],vecs[c])) for a,c in forbidden if dot(vecs[a],vecs[c])!=0]
spans={}
for i in range(7):
    rows=[vecs[k] for k in range(n) if active[k][0]==i]
    spans[i]=rank_Q(rows)
res={
 "active":[list(x) for x in active],
 "vectors":[list(v) for v in vecs],
 "field":"Q (integer vectors in Z^4)",
 "n_forbidden_pairs":len(forbidden),
 "nonzero_forbidden_inner_products":nonzeros,
 "all_forbidden_orthogonal_exactly":len(nonzeros)==0,
 "dim_V_i":spans,
 "sum_dim_V_i":sum(spans.values()),
 "equals_7d_over_2":sum(spans.values())==14,
}
print(json.dumps(res,indent=1))
with open('outputs/exact_d4_sum14.json','w') as f:
    json.dump(res,f,indent=1)
