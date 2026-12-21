"""Phase-2 w4 library: sparse escape supports, exact invariants, subrank tests."""
import sys, os, json, itertools, math
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
P=7
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
PHASE0=os.path.join(ROOT,'phase0')
PHASE1=os.path.join(ROOT,'phase1')
W4P0=os.path.join(PHASE0,'pod_t_tensor','agents','c7-t-w4','scripts')
W4P1=os.path.join(PHASE1,'pod_t_tensor','agents','c7-t-w4','scripts')
for q in (W4P0,W4P1):
    if q not in sys.path: sys.path.insert(0,q)
from lib_tensors import rank_Q, rank_int_bareiss, rank_mod, flatten_matrix, all_nontrivial_cuts
from lib77 import P as P77, FAMILIES, support as support77, offdiag as offdiag77, ranks3 as ranks3_77, mask

def closed(u,v): return u==v or (u-v)%P in (1,6)
def adj(u,v): return (u-v)%P in (1,6)

def offdiag_all():
    return [t for t in itertools.product(range(P),repeat=3) if not(t[0]==t[1]==t[2])]

def p3_support():
    return [t for t in itertools.product(range(P),repeat=3)
            if closed(t[0],t[1]) and closed(t[0],t[2])]

def load_hyperedges(which='p3'):
    if which=='p3':
        p=os.path.join(PHASE0,'pod_t_tensor','agents','c7-t-w4','outputs','p3_degeneration_matchings.json')
        with open(p) as fh: d=json.load(fh)
        Ds=[[tuple(t) for t in D] for D in d['D']]
        sup=p3_support(); off=[t for t in sup if not(t[0]==t[1]==t[2])]
    elif which=='77':
        p=os.path.join(PHASE1,'pod_t_tensor','agents','c7-t-w4','outputs','enum77_F357.json')
        with open(p) as fh: d=json.load(fh)
        Ds=[tuple(tuple(t) for t in D) for D in d['feasible_D']]
        sup=support77('F357'); off=offdiag77(sup)
    else: raise ValueError
    off=set(off); he=set()
    for D in Ds:
        E=frozenset(t for t in D if not(t[0]==t[1]==t[2]))
        if E: he.add(E)
    return off, sorted(he,key=lambda e:(len(e),sorted(e))), sup

def random_max_escape(off, he, rng, target_size=None):
    """Greedy random maximal hyperedge-independent O subset of off."""
    # precompute edges containing each element
    contain={t:[] for t in off}
    for e in he:
        for t in e:
            if t in contain[t]: pass
    contain={t:[] for t in off}
    for i,e in enumerate(he):
        for t in e:
            if t in contain: contain[t].append(e)
    O=set()
    order=list(off); rng.shuffle(order)
    # prioritize elements with fewer incident hyperedges (degree)
    order.sort(key=lambda t: len(contain[t])+rng.normal()*0.5)
    for t in order:
        if t in O: continue
        bad=False
        for e in contain[t]:
            if (e-{t})<=O:
                bad=True;break
        if not bad:
            O.add(t)
            if target_size is not None and len(O)>=target_size: break
    return frozenset(O)

def escape_free(O, he):
    Os=set(O)
    return not any(set(e)<=Os for e in he)

def build_tensor(entries, diag=1):
    T={}
    for v in range(P): T[(v,v,v)]=F(int(diag))
    for t,c in entries.items():
        if c:
            T[tuple(t)]=c if isinstance(c,F) else F(int(c))
    return T

def ranks3_exact(T, primes=(2,3,5,7,11,13,29,101)):
    import numpy as np
    A=np.zeros((P,P,P),dtype=object)
    for t,v in T.items(): A[t]=v
    out={}
    for m in range(3):
        M=flatten_matrix(A,3,(m,))
        q=int(rank_int_bareiss(M))
        mods={str(p):int(rank_mod(M,p)) for p in primes}
        out[str((m,))]={"Q":q,"mod":mods}
    return out

def coordinate_cert(T, diag_ok=True):
    """Find W subset size4 such that T|_{W^3} is diagonal with nonzero entries."""
    hits=[]
    for W in itertools.combinations(range(P),4):
        W=set(W)
        ok=True
        for a,b,c in itertools.product(W,repeat=3):
            v=F(T.get((a,b,c),0))
            if a==b==c:
                if v==0: ok=False;break
            else:
                if v!=0: ok=False;break
        if ok:
            hits.append(list(W))
    return hits

def _solve_linear_mod(rows, rhs, p, nvars):
    """Return one solution x mod p or None (Gaussian elimination)."""
    m=len(rows)
    A=[[int(x)%p for x in rows[i]]+[int(rhs[i])%p] for i in range(m)]
    piv=[]; r=0
    for c in range(nvars):
        pr=None
        for i in range(r,m):
            if A[i][c]%p: pr=i;break
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]
        inv=pow(A[r][c]%p,p-2,p); A[r]=[(x*inv)%p for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]%p:
                f=A[i][c]%p; A[i]=[(A[i][j]-f*A[r][j])%p for j in range(nvars+1)]
        piv.append(c); r+=1
        if r==m: break
    for i in range(r,m):
        if all(A[i][j]%p==0 for j in range(nvars)) and A[i][nvars]%p!=0: return None
    x=[0]*nvars
    for ri,c in enumerate(piv):
        x[c]=A[ri][nvars]%p
    return x

def _solve_linear_Q(rows, rhs, nvars):
    m=len(rows)
    A=[[F(x) for x in rows[i]]+[F(rhs[i])] for i in range(m)]
    piv=[]; r=0
    for c in range(nvars):
        pr=None
        for i in range(r,m):
            if A[i][c]!=0: pr=i;break
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]
        inv=A[r][c]; A[r]=[x/inv for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]!=0:
                f=A[i][c]; A[i]=[A[i][j]-f*A[r][j] for j in range(nvars+1)]
        piv.append(c); r+=1
        if r==m: break
    for i in range(r,m):
        if all(A[i][j]==0 for j in range(nvars)) and A[i][nvars]!=0: return None
    x=[F(0)]*nvars
    for ri,c in enumerate(piv): x[c]=A[ri][nvars]
    return x

def _partitions_into_4(n=7):
    """All set partitions of range(n) into exactly 4 nonempty blocks (canonical order)."""
    from itertools import combinations
    res=[]
    def rec(i, blocks):
        if i==n:
            if len(blocks)==4: res.append([list(b) for b in blocks])
            return
        if len(blocks)>4 or len(blocks)+(n-i)<4: return
        for b in range(len(blocks)):
            blocks[b].append(i); rec(i+1,blocks); blocks[b].pop()
        if len(blocks)<4:
            blocks.append([i]); rec(i+1,blocks); blocks.pop()
    rec(0,[])
    return res

PARTITIONS4=None

def block_cert_mod(T, p=101, partitions=None):
    """Search 0/1 block ansatz A=B (partition into4 blocks), C solved mod p,
    for (A x B x C)T = D4 exactly mod p (diagonal entries 1, offdiag 0)."""
    global PARTITIONS4
    if partitions is None:
        if PARTITIONS4 is None: PARTITIONS4=_partitions_into_4()
        partitions=PARTITIONS4
    for blocks in partitions:
        # membership block of each vertex
        bid=[0]*P
        for bi,b in enumerate(blocks):
            for v in b: bid[v]=bi
        # unknowns C[k][c], 4*7=28, index k*7+c
        rows=[]; rhs=[]
        for i,j,k in itertools.product(range(4),repeat=3):
            row=[0]*28
            for a in range(P):
                if bid[a]!=i: continue
                for b in range(P):
                    if bid[b]!=j: continue
                    for c in range(P):
                        v=T.get((a,b,c),0)
                        if v:
                            row[k*P+c]+=int(v) if not isinstance(v,F) else (v.numerator*pow(v.denominator,p-2,p))
            rows.append(row)
            rhs.append(1 if i==j==k else 0)
        x=_solve_linear_mod(rows,rhs,p,28)
        if x is not None:
            return {"blocks":blocks,"C_mod_p":x,"p":p}
    return None

def verify_block_cert_Q(T, blocks, p=101):
    """Re-solve exact over Q for a given block partition and target D4."""
    bid=[0]*P
    for bi,b in enumerate(blocks):
        for v in b: bid[v]=bi
    rows=[]; rhs=[]
    for i,j,k in itertools.product(range(4),repeat=3):
        row=[F(0)]*28
        for a in range(P):
            if bid[a]!=i: continue
            for b in range(P):
                if bid[b]!=j: continue
                for c in range(P):
                    v=F(T.get((a,b,c),0))
                    if v: row[k*P+c]+=v
        rows.append(row); rhs.append(1 if i==j==k else 0)
    x=_solve_linear_Q(rows,rhs,28)
    return x

def koszul_matrix_mod(T,p): pass
