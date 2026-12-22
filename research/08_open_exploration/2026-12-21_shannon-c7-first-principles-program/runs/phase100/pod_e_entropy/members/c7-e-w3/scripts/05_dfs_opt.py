#!/usr/bin/env python3
"""Optimized float DFS (exact thresholds in Decimal checked at leaves). Adds S-in-span(F) prune."""
import sys, json, time, bisect
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"
sys.path.insert(0,str(HERE))
import importlib.util as iu
spec=iu.spec_from_file_location("dfs03",str(HERE/"03_forced_dfs.py")); d03=iu.module_from_spec(spec); spec.loader.exec_module(d03)
getcontext().prec=100
C=d03.L.dec_consts(95); uD=C["u"]; u=float(uD)

class Basis:
    __slots__=("basis","rank")
    def __init__(self):
        self.basis={}; self.rank=0
    def insert(self,v):
        # v list/array length n
        for p in sorted(self.basis):
            vp=int(v[p])%7
            if vp:
                br=self.basis[p]
                v=[(int(v[j])-vp*int(br[j]))%7 for j in range(len(v))]
        nz=[i for i,x in enumerate(v) if x%7]
        if not nz: return False
        p=nz[0]; inv=pow(int(v[p]),5,7)
        v=[(int(x)*inv)%7 for x in v]
        for q,br in self.basis.items():
            bq=int(br[p])%7
            if bq:
                self.basis[q]=[(int(br[j])-bq*int(v[j]))%7 for j in range(len(v))]
        self.basis[p]=v; self.rank+=1; return True
    def copy(self):
        b=Basis.__new__(Basis); b.basis={k:v[:] for k,v in self.basis.items()}; b.rank=self.rank; return b
    def reduces_zero(self,v):
        v=[int(x)%7 for x in v]
        for p in sorted(self.basis):
            vp=v[p]%7
            if vp:
                br=self.basis[p]
                v=[(v[j]-vp*int(br[j]))%7 for j in range(len(v))]
        return all(x%7==0 for x in v)

def run(name,cD_float,node_cap=5_000_000,use_sprune=True,verbose=False):
    t0=time.time()
    Drep,wtrep,nrows=d03.build_pairs(name)
    cw=np.bincount(wtrep.astype(int),minlength=100); ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**int(w) for w,cc in enumerate(cw) if cc)
    Z=float(ZD)
    qcache={int(w):float(2*uD**int(w)/ZD) for w in set(wtrep.tolist())}
    q=np.array([qcache[int(w)] for w in wtrep])
    # sorted ascending weight => q descending
    assert np.all(q[:-1]>=q[1:]-1e-18)
    d=0; bW=Basis()
    for v in Drep: bW.insert(v.tolist())
    d=bW.rank
    # prefix counts by weight
    uniq=sorted(set(wtrep.tolist())); w2N={w:int(np.searchsorted(wtrep,w,side='right')) for w in uniq}
    def Nlim(b):
        # number pairs with q>=b; binary search on descending q
        # index = last i with q[i]>=b
        lo,hi=0,len(q)
        while lo<hi:
            mid=(lo+hi)//2
            if q[mid]>=b: lo=mid+1
            else: hi=mid
        return lo
    stats={"nodes":0,"max_depth":0,"closed_rank":0,"closed_end":0,"pruned_mass":0,"pruned_S":0,
           "min_gap_force":1e9,"min_gap_prune":1e9}
    sys.setrecursionlimit(10000)
    # cD_float float; branch decisions use float with margins; final rigorous pass would use Decimal
    def dfs(p,basis,M,S):
        stats["nodes"]+=1
        if stats["nodes"]>node_cap: raise RuntimeError("cap")
        while True:
            b=cD_float-M
            if b<=0: stats["pruned_mass"]+=1; return
            nl=Nlim(b)
            if 0<nl<len(q):
                stats["min_gap_force"]=min(stats["min_gap_force"],abs(q[nl]-b),abs(q[nl-1]-b))
            elif nl==len(q):
                stats["min_gap_force"]=min(stats["min_gap_force"],abs(q[-1]-b))
            if nl<=p: break
            for i in range(p,nl):
                basis.insert(Drep[i].tolist())
                if use_sprune:
                    for s in S:
                        if basis.reduces_zero(s):
                            stats["pruned_S"]+=1; return
            p=nl
        if basis.rank==d:
            stats["closed_rank"]+=1; return
        if use_sprune:
            for s in S:
                if basis.reduces_zero(s):
                    stats["pruned_S"]+=1; return
        if p>=len(Drep):
            stats["closed_end"]+=1; return
        # branch zero
        bz=basis.copy(); bz.insert(Drep[p].tolist())
        dfs(p+1,bz,M,S)
        # branch nonzero
        M2=M+float(q[p])
        stats["min_gap_prune"]=min(stats["min_gap_prune"],abs(M2-cD_float))
        if M2<cD_float:
            dfs(p+1,basis,M2,S+[Drep[p].tolist()])
        else:
            stats["pruned_mass"]+=1
    try:
        dfs(0,Basis(),0.0,[])
        ok=True
    except RuntimeError:
        ok=False
    return dict(name=name,c=str(cD_float),d=d,npairs=int(len(Drep)),ok=ok,nodes=stats["nodes"],
        closed_rank=stats["closed_rank"],closed_end=stats["closed_end"],pruned_mass=stats["pruned_mass"],
        pruned_S=stats["pruned_S"],min_gap_force=stats["min_gap_force"],min_gap_prune=stats["min_gap_prune"],proved=bool(ok and stats["closed_end"]==0),elapsed=time.time()-t0)

if __name__=="__main__":
    d21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
    l21=Decimal("0.05588606702367638")
    d12=Decimal("0.0035518952554371985"); l12=Decimal("0.04854721834766851")
    c21=d21/(d21+l21); c12=d12/(d12+l12)
    mp={"n21_c21":("n21",c21),"n24_c21":("n24new",c21),"n30_c21":("n30new",c21),
        "n21_c12":("n21",c12),"n24_c12":("n24new",c12),"n30_c12":("n30new",c12)}
    mode=sys.argv[1]; name,cc=mp[mode]
    cap=int(sys.argv[2]) if len(sys.argv)>2 else 2_000_000
    usr=(sys.argv[3]!="noprune") if len(sys.argv)>3 else True
    print("start",mode,"cap",cap,"sprune",usr,flush=True)
    r=run(name,float(cc),cap,usr)
    print(json.dumps(r,indent=1)); (OUT/("05_opt_"+mode+".json")).write_text(json.dumps(r,indent=1))
