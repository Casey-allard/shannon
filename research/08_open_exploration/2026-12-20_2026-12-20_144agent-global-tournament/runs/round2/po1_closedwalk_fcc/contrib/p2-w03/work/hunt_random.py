import numpy as np, itertools, math, sys, time, warnings, random
warnings.filterwarnings('ignore')
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod2_vrana')
import graphlib as gl
from scipy.optimize import linprog

def w_of(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)); c5=np.diag(np.linalg.matrix_power(N,5))
    return (c4**3)*(c5**(-2.23))

class ConeLP:
    def __init__(self,A):
        self.A=A; self.n=A.shape[0]; self.w=w_of(A)
        self.cliques=[c for c in gl.maximal_cliques(A) if c]
        self.mis=[c for c in gl.maximal_cliques(gl.complement(A)) if c]
        self.m=len(self.cliques); self.nv=self.m+self.n
        rows=[];rhs=[]
        r=np.zeros(self.nv); r[:self.m]=1; rows.append(r); rhs.append(1.0)
        for v in range(self.n):
            r=np.zeros(self.nv); r[self.m+v]=1.0
            for j,K in enumerate(self.cliques):
                if v in K: r[j]=-self.w[v]
            rows.append(r); rhs.append(0.0)
        for I in self.mis:
            r=np.zeros(self.nv)
            for v in I: r[self.m+v]=1.0
            rows.append(r); rhs.append(1.0)
        self.A_ub=np.array(rows); self.b_ub=np.array(rhs)
    def maximize_b(self,c):
        obj=np.zeros(self.nv); obj[self.m:]=-np.array(c,float)
        res=linprog(obj,A_ub=self.A_ub,b_ub=self.b_ub,bounds=[(0,None)]*self.nv,method='highs')
        if not res.success: raise RuntimeError(res.message)
        return res.x[self.m:], -res.fun
    def vertices(self,rng,ntrials=60):
        dirs=list(np.eye(self.n))
        for I in self.mis:
            c=np.zeros(self.n)
            for v in I: c[v]=1
            dirs.append(c)
        for _ in range(ntrials):
            dirs.append(rng.exponential(size=self.n))
        pts=[]
        for c in dirs:
            b,val=self.maximize_b(c)
            if not any(np.allclose(b,p,atol=1e-8) for p in pts): pts.append(b)
        return np.array(pts)

def check(gn,A,hn,B,rng):
    Cg=ConeLP(A); Ch=ConeLP(B)
    VG=Cg.vertices(rng,60); VH=Ch.vertices(rng,60)
    P=gl.strong_product(A,B); nB=B.shape[0]
    MIS=gl.maximal_cliques(gl.complement(P))
    if len(MIS)>30000: return 1.0,None
    worst=0; best=None
    for I in MIS:
        arr=np.array(I); ii=arr//nB; jj=arr%nB
        S=VG[:,ii]@VH[:,jj].T
        m=float(S.max())
        if m>worst:
            worst=m
            if m>1+1e-7:
                ij=np.unravel_index(np.argmax(S),S.shape)
                best=(I,VG[ij[0]],VH[ij[1]])
    return worst,best

rng=np.random.default_rng(123)
graphs={}
# named graphs
for m in (2,3,4,5): graphs[f'K{m}']=gl.clique_graph(m)
for n in (3,4,5,6,7): graphs[f'C{n}']=gl.cycle(n)
for n in (4,5,6,7): graphs[f'P{n}']=gl.path(n)
# random graphs n=4..6 with random p
for n in (4,5,6):
    for s in range(12):
        A=np.zeros((n,n),dtype=bool)
        p=rng.uniform(0.2,0.9)
        for i in range(n):
            for j in range(i+1,n):
                if rng.random()<p: A[i,j]=A[j,i]=True
        graphs[f'R{n}_{s}']=A
# compute w positivity counts
for name,A in graphs.items():
    w=w_of(A)
    # print summary for named dense
    pass

# check selected pairs: all named dense with C7, K3, and random pairs
names=list(graphs)
print('total graphs',len(names))
bad=[]
# First pairs among complete and cycles and paths
cand_pairs=[]
for a in ['K2','K3','K4','K5','C7','C9','P3','P6','Cbar7']:
    if a not in graphs:
        if a=='Cbar7': graphs[a]=gl.complement(gl.cycle(7))
        elif a=='C9': graphs[a]=gl.cycle(9)
        elif a=='Cbar7': pass
for a in ['K2','K3','K4','K5','C7','P3','P6','Cbar7']:
    if a in graphs:
        for b in ['K2','K3','K4','K5','C7','P3','P6','Cbar7']:
            if b in graphs and a<=b: cand_pairs.append((a,b))
# random graph pair tests with C7 and among random
for name in names:
    if name.startswith('R'):
        cand_pairs.append((name,'C7')); cand_pairs.append((name,'K3')); cand_pairs.append((name,name))
for s in range(20):
    a=names[rng.integers(len(names))]; b=names[rng.integers(len(names))]
    cand_pairs.append((a,b))

import explore_lp
for a,b in cand_pairs:
    if a not in graphs: continue
    if b not in graphs: continue
    try:
        worst,best=check(a,graphs[a],b,graphs[b],rng)
    except Exception as e:
        print('ERR',a,b,e); continue
    if worst>1+1e-7:
        print('VIOLATION!',a,b,worst); print(' best',best); bad.append((a,b,worst,best)); break
    # print progress for new max
    if worst>1.000001: print('max>1',a,b,worst)
print('done bad',len(bad))
