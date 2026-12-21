"""Exact support utilities for the three maximal 77-support sound families on C7.

Pairs (12,13,23) encoded in mode indices (0,1),(0,2),(1,2) with bit values
1,2,4.  A triple t=(a,b,c) has mask m(t)= bit(closed(a,b)) | 2*bit(closed(a,c))
| 4*bit(closed(b,c)).  A family S of masks allows t iff m(t) in S.
The three inclusion-maximal graph-universal sound 77-support families are
  S0={3,5,7}, S1={3,6,7}, S2={5,6,7},
each support size 77 = 49 clique + 28 non-clique triples.
"""
import sys, os, itertools
from fractions import Fraction as F
P = 7
PHASE0 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
    '..','..','..','..','..','phase0','pod_t_tensor','agents','c7-t-w4','scripts'))
if PHASE0 not in sys.path:
    sys.path.insert(0, PHASE0)
from lib_tensors import rank_Q, rank_int_bareiss, rank_mod, flatten_matrix

def adj(u,v): return (u-v) % P in (1,6)
def closed(u,v): return u==v or adj(u,v)

def mask(t):
    a,b,c = t
    m = 0
    if closed(a,b): m |= 1
    if closed(a,c): m |= 2
    if closed(b,c): m |= 4
    return m

FAMILIES = {"F357": frozenset({3,5,7}), "F367": frozenset({3,6,7}),
            "F567": frozenset({5,6,7})}

def support(fam):
    S = FAMILIES[fam] if isinstance(fam,str) else frozenset(fam)
    return sorted(t for t in itertools.product(range(P),repeat=3) if mask(t) in S)

def offdiag(supp): return [t for t in supp if not (t[0]==t[1]==t[2])]

def is_fitting(T, supp, diag=1):
    """T dict triple->value; support subset allowed; diagonal nonzero."""
    for v in range(P):
        if T.get((v,v,v),0) == 0: return False
    for t in itertools.product(range(P),repeat=3):
        if T.get(t,0) != 0 and t not in set(supp): return False
    return True

def tensor_from_entries(entries, diag=1):
    T = {}
    for v in range(P): T[(v,v,v)] = F(diag)
    for t,v in entries.items():
        if v != 0: T[tuple(t)] = F(v)
    return T

def ranks3(T):
    # build object array
    import numpy as np
    A = np.zeros((P,P,P), dtype=object)
    for t,v in T.items(): A[t] = v
    out={}
    for m in range(3):
        M=flatten_matrix(A,3,(m,))
        q=int(rank_int_bareiss(M))
        mods={p:int(rank_mod(M,p)) for p in (2,3,5,7,101)}
        out[(m,)]={"Q":q,"mod":mods}
    return out

def matching4s(supp):
    """All unordered 4-subsets D of support with distinct coordinates in each mode."""
    supp=list(supp)
    by=[{} for _ in range(3)]
    for t in supp:
        for i in range(3): by[i].setdefault(t[i],[]).append(t)
    res=set()
    n=len(supp)
    for i1 in range(n):
        a,b,c=supp[i1]
        for i2 in range(i1+1,n):
            t2=supp[i2]
            if a in (t2[0],b in (t2[1],),c in (t2[2],)): pass
            if a==t2[0] or b==t2[1] or c==t2[2]: continue
            for i3 in range(i2+1,n):
                t3=supp[i3]
                if t3[0] in (a,t2[0]) or t3[1] in (b,t2[1]) or t3[2] in (c,t2[2]): continue
                for i4 in range(i3+1,n):
                    t4=supp[i4]
                    if t4[0] in (a,t2[0],t3[0]) or t4[1] in (b,t2[1],t3[1]) or t4[2] in (c,t2[2],t3[2]): continue
                    res.add(tuple(sorted((supp[i1],t2,t3,t4))))
    return sorted(res)

def sym_perm_family(fam):
    """Permutations of modes preserving family support."""
    from itertools import permutations
    S=FAMILIES[fam]
    out=[]
    for perm in permutations(range(3)):
        ok=True
        for t in itertools.product(range(P),repeat=3):
            tt=tuple(t[perm[i]] for i in range(3))
            if (mask(t) in S) != (mask(tt) in S): ok=False;break
        if ok: out.append(perm)
    return out

def dihedral_actions():
    # vertex maps v -> s*v+c on all modes simultaneously (s=+-1), plus mode perms
    acts=[]
    for c in range(P):
        for s in (1,-1):
            for perm in [(0,1,2),(1,0,2)]:
                acts.append((c,s,perm))
    return acts

def canon_D(D, acts):
    best=None
    for c,s,perm in acts:
        nd=[]
        for t in D:
            t2=tuple((s*t[perm[i]]+c)%P for i in range(3))
            nd.append(t2)
        key=tuple(sorted(nd))
        if best is None or key<best: best=key
    return best
