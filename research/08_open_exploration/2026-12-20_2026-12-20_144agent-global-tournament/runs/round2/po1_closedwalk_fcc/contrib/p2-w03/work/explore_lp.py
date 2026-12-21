import numpy as np, itertools, math, sys, time, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod2_vrana')
import graphlib as gl

def w_of(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)); c5=np.diag(np.linalg.matrix_power(N,5))
    return (c4**3)*(c5**(-2.23))

G={'K2':gl.clique_graph(2),'P3':gl.path(3),'P4':gl.path(4),'C4':gl.cycle(4),'C5':gl.cycle(5),'P5':gl.path(5),'P6':gl.path(6),'C7':gl.cycle(7),'Cbar7':gl.complement(gl.cycle(7)),'C9':gl.cycle(9),'Pet':gl.petersen()}

class ConeLP:
    def __init__(self,A):
        self.A=A; self.n=A.shape[0]; self.w=w_of(A)
        self.cliques=[c for c in gl.maximal_cliques(A) if c]
        self.mis=[c for c in gl.maximal_cliques(gl.complement(A)) if c]
        self.m=len(self.cliques); self.nv=self.m+self.n
        rows=[];rhs=[]
        # sum lambda <=1
        r=np.zeros(self.nv); r[:self.m]=1; rows.append(r); rhs.append(1.0)
        # b_v - w_v sum_{K ni v} lam_K <=0
        for v in range(self.n):
            r=np.zeros(self.nv); r[self.m+v]=1.0
            for j,K in enumerate(self.cliques):
                if v in K: r[j]=-self.w[v]
            rows.append(r); rhs.append(0.0)
        # STAB: sum_{v in I} b_v <=1
        for I in self.mis:
            r=np.zeros(self.nv)
            for v in I: r[self.m+v]=1.0
            rows.append(r); rhs.append(1.0)
        self.A_ub=np.array(rows); self.b_ub=np.array(rhs)
        self.bounds=[(0,None)]*self.nv
    def maximize_b(self,c):
        obj=np.zeros(self.nv); obj[self.m:]=-np.array(c,float)
        res=linprog(obj,A_ub=self.A_ub,b_ub=self.b_ub,bounds=self.bounds,method='highs')
        if not res.success: raise RuntimeError(res.message)
        return res.x[self.m:], -res.fun
    def vertices(self,ntrials=300,seed=0):
        rng=np.random.default_rng(seed)
        dirs=[]
        dirs += list(np.eye(self.n))
        for I in self.mis:
            c=np.zeros(self.n)
            for v in I: c[v]=1
            dirs.append(c)
        for _ in range(ntrials):
            dirs.append(rng.exponential(size=self.n))
        pts=[]
        for c in dirs:
            b,val=self.maximize_b(c)
            if not any(np.allclose(b,p,atol=1e-8) for p in pts):
                pts.append(b)
        return np.array(pts)

def check_pair(gn,hn,ntrials=250):
    Cg=ConeLP(G[gn]); Ch=ConeLP(G[hn])
    VG=Cg.vertices(ntrials); VH=Ch.vertices(ntrials)
    P=gl.strong_product(G[gn],G[hn]); nB=G[hn].shape[0]
    MIS=gl.maximal_cliques(gl.complement(P))
    print(f'pair {gn} x {hn}: verts {len(VG)} x {len(VH)}, MIS {len(MIS)}',flush=True)
    t=time.time(); worst=0.0; best=None
    for cnt,I in enumerate(MIS):
        arr=np.array(I); ii=arr//nB; jj=arr%nB
        S=VG[:,ii]@VH[:,jj].T
        m=float(S.max())
        if m>worst:
            worst=m
            if m>1+1e-7:
                ij=np.unravel_index(np.argmax(S),S.shape)
                best=(I,VG[ij[0]],VH[ij[1]]); print(' VIOLATION',m,'I',I); print(' b',VG[ij[0]]); print(' c',VH[ij[1]]); break
    print(f' RESULT {gn} x {hn}: worst {worst} time {time.time()-t:.1f} found={best is not None}',flush=True)
    return worst,best

if __name__=='__main__':
    for gn,hn in [('C7','Cbar7'),('C7','C7'),('C7','C5'),('Cbar7','C5'),('Cbar7','Cbar7'),('P3','C5'),('P3','C7'),('P3','P3'),('P6','C5'),('P6','P6'),('C9','C5')]:
        check_pair(gn,hn)
