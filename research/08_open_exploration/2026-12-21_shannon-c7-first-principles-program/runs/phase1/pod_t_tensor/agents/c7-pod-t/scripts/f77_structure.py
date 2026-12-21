import sys, itertools, json, os
sys.dont_write_bytecode=True
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def rel(t): return (adj(t[0],t[1]), adj(t[0],t[2]), adj(t[1],t[2]))
def mask(t):
    r=rel(t); return (1 if r[0] else 0)|(2 if r[1] else 0)|(4 if r[2] else 0)
FAMS={'3,5,7':{3,5,7},'3,6,7':{3,6,7},'5,6,7':{5,6,7}}
triples=list(itertools.product(range(N),repeat=3))
for name,S in FAMS.items():
    sup=[t for t in triples if any((mask(t)&A)==A for A in S)]
    extras=[t for t in sup if mask(t) not in S]
    print(name,'size',len(sup),'masks in S counts',{A:sum(1 for t in triples if mask(t)==A) for A in S},'extra masks count',len(extras))
# check permutation isomorphism
def perm_sup(S,perm):
    # perm acts on coordinates: tuple t -> tuple(perm[t[i]])? We'll just see counts by mask only; S3 permutes pair bits
    return None
# enumerate masks of all triples counts
from collections import Counter
print('mask counts:',Counter(mask(t) for t in triples))
# Verify F77={3,5,7} formula
def F77(t):
    return adj(t[0],t[1]) and (adj(t[0],t[2]) or adj(t[1],t[2]))
s77=[t for t in triples if F77(t)]
print('F77 formula size',len(s77))
# check 3 families pairwise intersections/support differences
for n1,S1 in FAMS.items():
    for n2,S2 in FAMS.items():
        if n1<n2:
            A=[t for t in triples if any((mask(t)&a)==a for a in S1)]
            B=[t for t in triples if any((mask(t)&a)==a for a in S2)]
            print(n1,n2,'intersection',len(set(A)&set(B)),'union',len(set(A)|set(B)))
