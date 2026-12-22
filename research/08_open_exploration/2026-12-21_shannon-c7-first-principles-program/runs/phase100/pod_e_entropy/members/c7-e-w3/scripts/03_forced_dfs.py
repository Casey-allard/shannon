#!/usr/bin/env python3
"""p100-w3: rigorous H_B bound by forced-zero branch and bound.

Proves: for every linear functional a on W=span(D_B) with a != 0,
Pr_B(a.y != 0) >= c_target, by exhaustive binary branching over +-pairs
sorted by decreasing pair mass.  At a node with nonzero set S (mass M) and
zero set F (all earlier pairs not in S), remaining budget b=c_target-M.
Any undecided pair with pair mass >= b MUST be zero, so is added to F.  If
span(F)=W then a vanishes on all W, a=0 contradiction: branch closed.
Otherwise branch next undecided pair: zero (add to F) or nonzero (add q, if <b).
"""
import sys, json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"
sys.path.insert(0, str(HERE.parents[4]/"phase99/pod_e_entropy/members/c7-e-w3/scripts"))
import w3_lib as L
import importlib.util
spec=importlib.util.spec_from_file_location("lib94_copy", str(HERE.parents[4]/"phase95/pod_e_entropy/members/c7-e-w1/scripts/lib94_copy.py"))
lib94=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib94)
K21=L.K21.copy()%7; K3=np.array([[1,2,3]],dtype=np.int64); K9=np.array(lib94.K9,dtype=np.int64)%7
TSTAR=L.TSTAR
getcontext().prec=100
C=L.dec_consts(95); uD=C["u"]

def build_pairs(name):
    cos={}
    for c in [0,1,6]:
        Dc,wtc=L.coset_rows(c); cos[c]=(Dc.astype(np.int8),wtc.astype(np.int16))
    if name=="n21":
        D,wt=cos[0]; D=D.astype(np.int8); wt=wt.astype(np.int16)
    elif name=="n24new":
        D3=np.array([[-1,-1,1],[0,0,0],[1,1,-1]],dtype=np.int64); w3=np.abs(D3).sum(1)
        chunks=[]; wts=[]
        for y,w_y in zip(D3,w3):
            Dc,wtc=cos[int(y[0])%7]
            yy=np.broadcast_to(y.astype(np.int8),(len(Dc),3)).copy()
            chunks.append(np.hstack([yy,Dc])); wts.append(wtc+w_y)
        D=np.vstack(chunks).astype(np.int8); wt=np.concatenate(wts).astype(np.int16)
    elif name=="n30new":
        D9=[]
        for x in range(3**9):
            y=np.empty(9,dtype=np.int64); xx=x
            for j in range(9): y[j]=(xx%3)-1; xx//=3
            if np.all((y@K9.T)%7==0): D9.append(y)
        D9=np.array(D9,dtype=np.int64); w9=np.abs(D9).sum(1)
        chunks=[]; wts=[]
        for y,w_y in zip(D9,w9):
            Dc,wtc=cos[int(y[5])%7]
            yy=np.broadcast_to(y.astype(np.int8),(len(Dc),9)).copy()
            chunks.append(np.hstack([yy,Dc])); wts.append(wtc+w_y)
        D=np.vstack(chunks).astype(np.int8); wt=np.concatenate(wts).astype(np.int16)
    # choose + representative: first nonzero coord in {1,2,3}
    n=D.shape[1]; Dint=D.astype(np.int64)
    # find first nonzero
    nz=(Dint!=0)
    first=np.argmax(nz,axis=1)
    val=Dint[np.arange(len(D)),first]
    keep=(val>0)
    Drep=Dint[keep].astype(np.int8); wtrep=wt[keep].astype(np.int16)
    order=np.argsort(wtrep,kind='stable')
    Drep=Drep[order]; wtrep=wtrep[order]
    return Drep,wtrep,len(D)

class Basis:
    """row-echelon basis over F7, vectors length d; maintain pivots in dict."""
    def __init__(self,rows):
        self.rows=rows.copy() if rows else None
        self.basis={}  # pivot col -> normalized row (np int64)
        self.rank=0
    def insert(self,v):
        v=np.array(v,dtype=np.int64)%7
        for p in sorted(self.basis):
            if v[p]%7:
                v=(v-int(v[p])*self.basis[p])%7
        nz=np.nonzero(v)[0]
        if len(nz)==0: return False
        p=int(nz[0]); v=(v*pow(int(v[p]),5,7))%7
        for q in self.basis:
            if self.basis[q][p]%7:
                self.basis[q]=(self.basis[q]-int(self.basis[q][p])*v)%7
        self.basis[p]=v; self.rank+=1
        return True
    def copy(self):
        b=Basis.__new__(Basis); b.rows=self.rows; b.basis={k:v.copy() for k,v in self.basis.items()}; b.rank=self.rank; return b

def run_dfs(name,cD,node_cap=2_000_000,verbose=True):
    t0=time.time()
    Drep,wtrep,nrows=build_pairs(name)
    cw=np.bincount(wtrep.astype(int),minlength=100)
    # Z from cw
    ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**w for w,cc in enumerate(cw) if cc)
    # pair masses in units 1/Z: qmass(w)=2 u^w / Z for pairs; zero row w0 mass 1/Z constant (a.0=0 ignored)
    # sorted wtrep ascending (already); mass per row (pair) = 2u^w/Z
    qcache={int(w): (Decimal(2)*uD**int(w))/ZD for w in set(wtrep.tolist()) if w>0}
    cpair=[qcache[int(w)] for w in wtrep]
    d=None
    # rank W via basis over Drep
    bW=Basis(None)
    for v in Drep: bW.insert(v.astype(np.int64))
    d=bW.rank
    # precompute weight counts to find Nlim quickly
    weights_sorted=wtrep.tolist()
    # prefix count by weight
    uniq=sorted(set(weights_sorted))
    w2N={}
    for w in uniq:
        w2N[w]=int(np.searchsorted(wtrep,w,side='right'))
    # map weight w -> N (prefix length with weight <=w); weights start possibly 0 row? weight0 row: first nonzero none, val0 keep False -> dropped! good
    # For threshold b, need all rows with q>=b -> weight <= Wlim. Find max weight with q(w)>=b.
    def Nlim(b):
        # binary/linear on uniq
        best=0
        for w in uniq:
            if qcache[w]>=b: best=w2N[w]
            else: break
        return best
    # DFS iterative recursion
    stats={"nodes":0,"max_depth":0,"closed_rank":0,"closed_end":0,"pruned":0}
    sys.setrecursionlimit(10000)
    def dfs(p,basis,M,S_count):
        stats["nodes"]+=1
        if stats["nodes"]>node_cap:
            raise RuntimeError("node cap reached at %d"%stats["nodes"])
        # force zeros greedily until stable
        while True:
            b=cD-M
            if b<=0: stats["pruned"]+=1; return
            nl=Nlim(b)
            if nl<=p: break
            for i in range(p,nl):
                basis.insert(Drep[i].astype(np.int64))
            p=nl
        if basis.rank==d:
            stats["closed_rank"]+=1; return
        b=cD-M
        if p>=len(Drep):
            stats["closed_end"]+=1; return
        # optional: at this point rank(F)<d and next row mass < b
        # branch zero
        bz=basis.copy(); bz.insert(Drep[p].astype(np.int64))
        dfs(p+1,bz,M,S_count)
        # branch nonzero
        M2=M+cpair[p]
        if M2<cD:
            dfs(p+1,basis.copy(),M2,S_count+1)
        else:
            stats["pruned"]+=1
    dfs(0,Basis(None),Decimal(0),0)
    return dict(name=name,c=str(cD),d=d,npairs=int(len(Drep)),nodes=stats["nodes"],
                closed_rank=stats["closed_rank"],closed_end=stats["closed_end"],pruned=stats["pruned"],
                proved=bool(stats["closed_rank"]>0 and stats["closed_end"]==0),elapsed=time.time()-t0)

if __name__=="__main__":
    # thresholds
    d21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
    l21=Decimal("0.05588606702367638")
    d12=Decimal("0.0035518952554371985"); l12=Decimal("0.04854721834766851")
    c21=d21/(d21+l21); c12=d12/(d12+l12)
    mode=sys.argv[1] if len(sys.argv)>1 else "n21_c21"
    mapping={"n21_c21":("n21",c21),"n24_c21":("n24new",c21),"n30_c21":("n30new",c21),
             "n21_c12":("n21",c12),"n24_c12":("n24new",c12),"n30_c12":("n30new",c12)}
    name,cc=mapping[mode]
    print("running",mode,"c=",str(cc)[:20],flush=True)
    r=run_dfs(name,cc,node_cap=int(sys.argv[2]) if len(sys.argv)>2 else 2_000_000)
    print(json.dumps(r,indent=1))
    (OUT/("03_dfs_"+mode+".json")).write_text(json.dumps(r,indent=1))
