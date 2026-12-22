#!/usr/bin/env python3
"""Coordinate-space forced-zero DFS with leaf enumeration of F^perp.
Proves min_{a nonzero on W} Pr_B(a.y!=0) >= c for B in n21,n24new,n30new.
All linear algebra is done on W-coordinates (dim d=rank span D_B).
"""
import sys, json, time, itertools
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"
sys.path.insert(0,str(HERE))
import importlib.util as iu
spec=iu.spec_from_file_location("dfs03",str(HERE/"03_forced_dfs.py")); d03=iu.module_from_spec(spec); spec.loader.exec_module(d03)
getcontext().prec=100
C=d03.L.dec_consts(95); uD=C["u"]

def rref(M):
    M=np.array(M,dtype=np.int64)%7; rows,cols=M.shape; r=0; piv=[]
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]%7: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=(M[r]*pow(int(M[r,c]),5,7))%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    return M[:r],piv

def coords_in_basis(D,basis):
    Rb,piv=rref(basis); d=basis.shape[0]; P=piv[:d]
    Bsub=basis[:,P]%7
    aug=np.hstack([Bsub,np.eye(d,dtype=np.int64)])%7
    for c in range(d):
        p=None
        for i in range(c,d):
            if aug[i,c]%7: p=i;break
        assert p is not None
        aug[[c,p]]=aug[[p,c]]; aug[c]=(aug[c]*pow(int(aug[c,c]),5,7))%7
        for i in range(d):
            if i!=c and aug[i,c]%7: aug[i]=(aug[i]-aug[i,c]*aug[c])%7
    Binv=aug[:,d:]%7
    T=(D[:,P]%7)@Binv%7
    assert np.array_equal((T@basis)%7,D%7)
    return T

def build_coords(name):
    Drep,wtrep,nrows=d03.build_pairs(name)
    # greedy W basis (stop once known target rank reached; rows sorted low weight so early)
    target={"n21":13,"n24new":14,"n30new":19}[name]
    bfull=[]; cur=np.zeros((0,Drep.shape[1]),dtype=np.int64)
    for v in Drep:
        if len(bfull)==0: rk=1
        else:
            Rr,pv=rref(np.vstack([cur,v.astype(np.int64)[None,:]])); rk=len(Rr)
        if rk>len(bfull):
            bfull.append(v.astype(np.int64)); cur=np.array(bfull,dtype=np.int64)
            if len(bfull)==target: break
    basis=np.array(bfull,dtype=np.int64); d=len(bfull)
    assert d==target
    T=coords_in_basis(Drep.astype(np.int64),basis).astype(np.int8)
    cw=np.bincount(wtrep.astype(int),minlength=100)
    ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**int(w) for w,cc in enumerate(cw) if cc)
    Z=float(ZD)
    q=np.array([2*float(uD)**int(w)/Z for w in wtrep],dtype=np.float64)
    return T,q,wtrep.astype(int),d,ZD

class Basis:
    __slots__=("basis","rank")
    def __init__(self): self.basis={}; self.rank=0
    def insert(self,v):
        v=[int(x)%7 for x in v]
        for p in sorted(self.basis):
            vp=v[p]
            if vp:
                br=self.basis[p]
                v=[(v[j]-vp*br[j])%7 for j in range(len(v))]
        nz=[i for i,x in enumerate(v) if x]
        if not nz: return False
        p=nz[0]; inv=pow(v[p],5,7); v=[(x*inv)%7 for x in v]
        for q,br in self.basis.items():
            bq=br[p]
            if bq:
                self.basis[q]=[(br[j]-bq*v[j])%7 for j in range(len(v))]
        self.basis[p]=v; self.rank+=1; return True
    def copy(self):
        b=Basis.__new__(Basis); b.basis={k:v[:] for k,v in self.basis.items()}; b.rank=self.rank; return b
    def reduce(self,v):
        v=[int(x)%7 for x in v]
        for p in sorted(self.basis):
            vp=v[p]
            if vp:
                br=self.basis[p]
                v=[(v[j]-vp*br[j])%7 for j in range(len(v))]
        return v

def nullspace(basis,d):
    # basis RREF rows (pivot p has 1 at p, 0 at other pivots)
    pivs=set(basis.basis.keys())
    free=[j for j in range(d) if j not in pivs]
    nv=[]
    for j in free:
        v=[0]*d; v[j]=1
        for p,row in basis.basis.items():
            v[p]=(-row[j])%7
        nv.append(v)
    return nv

def run(name,cD,node_cap=5_000_000,emax=None):
    t0=time.time()
    T,q,wtrep,d,ZD=build_coords(name)
    m=len(T)
    Tf=T.astype(np.float32)
    # sorted by weight ascending already from build_pairs; q descending
    assert np.all(q[:-1]>=q[1:]-1e-18)
    if emax is None: emax=3 if m<50000 else 2
    # precompute basis-free nullspace eval: U_alpha = T @ nv. For emax we do lazily
    cDf=float(cD)
    stats={"nodes":0,"closed_rank":0,"closed_leaf":0,"closed_end":0,"pruned_mass":0,"pruned_S":0,
           "min_gap_force":1e9,"min_gap_prune":1e9,"leaf_checks":0,"counterexample":None,
           "min_mass_leaf":1e9}
    sys.setrecursionlimit(200000)
    # helper Nlim via q descending
    def Nlim(b):
        lo,hi=0,m
        while lo<hi:
            mid=(lo+hi)//2
            if q[mid]>=b: lo=mid+1
            else: hi=mid
        return lo
    def leaf_check(basis,S,M):
        # enumerate projective functionals c in F^perp and test mass (incl S constraints)
        e=d-basis.rank
        nv=nullspace(basis,d)  # e vectors
        # enumerate alpha in F7^e nonzero, representatives mod scaling: fix first nonzero coord =1
        alphas=[]
        def rec(i,prefix):
            if i==e:
                if any(prefix): alphas.append(prefix[:])
                return
            if any(prefix):
                for val in range(7):
                    prefix.append(val); rec(i+1,prefix); prefix.pop()
            else:
                # first nonzero must be 1; also allow 0 prefix (a=0) skip final
                prefix.append(1); rec(i+1,prefix); prefix.pop()
                # keep zero possibility for earlier coords handled by outer: actually first nonzero can be at i
                # We'll handle by recursion below simpler: all nonzero alpha / scaling omit; generate all nonzero for now
                pass
        # simpler: enumerate all alpha in F7^e nonzero (343 for e=3), divide not needed; 336 max
        allA=np.array(list(itertools.product(range(7),repeat=e)),dtype=np.int16)
        nz=np.any(allA!=0,axis=1); allA=allA[nz]
        # project out scaling duplicates: keep canonical first nonzero==1
        scaled=allA.copy(); first=np.zeros(len(allA),dtype=bool); keep=np.zeros(len(allA),dtype=bool)
        for idx,a in enumerate(allA):
            j=int(np.argmax(a!=0)); keep[idx]=(a[j]==1)
        allA=allA[keep]
        # T @ nv_i  (float32 BLAS; integer sums exact < 1024)
        nvarr=np.array(nv,dtype=np.float32).T  # d x e
        U=np.rint(Tf@nvarr).astype(np.int32)%7  # m x e
        Sarr=[np.array(s,dtype=np.int64) for s in S]
        NV=np.array(nv,dtype=np.int64)  # e x d
        Af=allA.astype(np.float32)
        V=np.rint(U.astype(np.float32)@Af.T).astype(np.int32)%7  # m x #alpha
        for ai in range(len(allA)):
            alpha=allA[ai]
            vals=V[:,ai]
            mass=float(q[vals!=0].sum())
            if mass < stats["min_mass_leaf"]: stats["min_mass_leaf"]=mass
            if mass < cDf:
                # check consistency with S (nonzero): c = nv basis coords @ alpha, evaluate c.s
                cvec=(alpha.astype(np.int64)@NV)%7
                ok=True
                for s in Sarr:
                    if int(np.dot(cvec,s)%7)==0: ok=False;break
                if ok:
                    stats["counterexample"]={"alpha":alpha.tolist(),"mass":mass,"rankF":basis.rank,"Slen":len(S)}
                    return False
        stats["leaf_checks"]+=1
        return True
    def dfs(p,basis,M,S):
        stats["nodes"]+=1
        if stats["nodes"]>node_cap: raise RuntimeError("cap")
        # force zeros
        while True:
            b=cDf-M
            if b<=0: stats["pruned_mass"]+=1; return
            nl=Nlim(b)
            if 0<nl<m:
                stats["min_gap_force"]=min(stats["min_gap_force"],abs(q[nl]-b),abs(q[nl-1]-b))
            if nl<=p: break
            for i in range(p,nl):
                increased=basis.insert(T[i].tolist())
                if increased and S:
                    for s in S:
                        if not any(basis.reduce(s)): stats["pruned_S"]+=1; return
            p=nl
        if basis.rank==d: stats["closed_rank"]+=1; return
        for s in S:
            if not any(basis.reduce(s)): stats["pruned_S"]+=1; return
        e=d-basis.rank
        if e<=emax:
            ok=leaf_check(basis,S,M)
            if ok: stats["closed_leaf"]+=1
            return
        if p>=m: stats["closed_end"]+=1; return
        # branch zero
        bz=basis.copy(); bz.insert(T[p].tolist())
        dfs(p+1,bz,M,S)
        # branch nonzero
        M2=M+float(q[p])
        stats["min_gap_prune"]=min(stats["min_gap_prune"],abs(M2-cDf))
        if M2<cDf:
            tp=T[p].tolist()
            if any(basis.reduce(tp)):
                dfs(p+1,basis,M2,S+[tp])
            else:
                stats["pruned_S"]+=1
        else: stats["pruned_mass"]+=1
    try:
        dfs(0,Basis(),0.0,[]); ok=True
    except RuntimeError as ex:
        ok=False; stats["error"]=str(ex)
    return dict(name=name,c=str(cD),d=d,npairs=m,emax=emax,ok=ok,nodes=stats["nodes"],
        closed_rank=stats["closed_rank"],closed_leaf=stats["closed_leaf"],closed_end=stats["closed_end"],
        pruned_mass=stats["pruned_mass"],pruned_S=stats["pruned_S"],leaf_checks=stats["leaf_checks"],
        min_gap_force=stats["min_gap_force"],min_gap_prune=stats["min_gap_prune"],
        counterexample=stats["counterexample"],min_mass_leaf=stats["min_mass_leaf"],proved=bool(ok and stats["closed_end"]==0 and stats["counterexample"] is None),elapsed=time.time()-t0)

if __name__=="__main__":
    d21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
    l21=Decimal("0.05588606702367638")
    d12=Decimal("0.0035518952554371985"); l12=Decimal("0.04854721834766851")
    c21=d21/(d21+l21); c12=d12/(d12+l12)
    mp={"n21_c21":("n21",c21),"n24_c21":("n24new",c21),"n30_c21":("n30new",c21),
        "n21_c12":("n21",c12),"n24_c12":("n24new",c12),"n30_c12":("n30new",c12),
        "n21_c12p":("n21",Decimal("0.07")),"n24_c12p":("n24new",Decimal("0.07")),"n30_c12p":("n30new",Decimal("0.07")),
        "n21_c21p":("n21",Decimal("0.02")),"n24_c21p":("n24new",Decimal("0.02")),"n30_c21p":("n30new",Decimal("0.02"))}
    mode=sys.argv[1]; name,cc=mp[mode]
    cap=int(sys.argv[2]) if len(sys.argv)>2 else 5_000_000
    em=int(sys.argv[3]) if len(sys.argv)>3 else None
    r=run(name,cc,cap,em)
    print(json.dumps(r,indent=1)); (OUT/("06_coord_"+mode+".json")).write_text(json.dumps(r,indent=1))
