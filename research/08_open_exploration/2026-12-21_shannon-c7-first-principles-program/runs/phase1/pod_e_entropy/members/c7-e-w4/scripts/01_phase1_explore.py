#!/usr/bin/env python3
"""Phase-1 exploration for c7-e-w4:
  (A) n=2 at s in [0.60,0.70] via FISTA (+ exact rational KKT of the 9K1+K4 crystal
      phase found at s=0.70..0.95, certified global in Stage 30; test EOH outside
      the phase-0 window).
  (B) n=3 at s=0.56,0.57,0.58,0.59 numerically (FISTA seeded by phase-0 p* and
      products) to see whether Delta/sqrt(Lambda) dips below 0.45 inside the window.
  (C) n=4 at s=0.56,0.60: FISTA from product p2 x p2 and other structured starts;
      report best candidate energies and ratios (no global certificate).
All float results are lab data; exact rational checks are marked.
"""
import json, math, itertools, sys, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
def find_root(p):
    for par in [p]+list(p.parents):
        if (par/'PLAN.md').exists() and (par/'research/07_mechanism_campaigns').exists(): return par
ROOT=find_root(HERE)
N=7
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); c0=0.45
A=np.zeros((N,N))
for i in range(N):
    A[i,(i+1)%N]=1; A[i,(i-1)%N]=1
I7=np.eye(N)
def W1(s): return I7+s*A
def applyW(p,s,n):
    x=np.asarray(p).reshape((N,)*n)
    W=W1(s)
    for ax in range(n):
        x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]
    css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    cond=u-(css-1.0)/ind>0
    rho=np.nonzero(cond)[0][-1]
    tau=(css[rho]-1.0)/(rho+1)
    return np.maximum(v-tau,0.0)
def fista(p0,s,n,iters=6000,tol=1e-13,verbose=False):
    L=(1+2*s)**n
    x=np.asarray(p0,float).copy(); x=x/x.sum()
    y=x.copy(); t=1.0; prev=None
    for it in range(iters):
        Wp=applyW(y,s,n); g=2*Wp
        xn=proj_simplex(y-g/L)
        tn=0.5*(1+math.sqrt(1+4*t*t))
        # adaptive restart (O'Donoghue-Candes)
        if np.dot(y-xn,xn-x)>0:
            tn=1.0; y=xn.copy()
        else:
            y=xn+((t-1)/tn)*(xn-x)
        if it%500==0:
            en=float(xn@applyW(xn,s,n))
            if prev is not None and abs(prev-en)<tol*max(1,prev):
                x=xn; break
            prev=en
        x=xn; t=tn
    m=float(x@applyW(x,s,n))
    return x,m
def stats(p,s,n):
    p=np.asarray(p,float); m=float(p@applyW(p,s,n))
    arr=p.reshape((N,)*n)
    E=0.0; E2=0.0
    for delta in itertools.product((-1,0,1),repeat=n):
        a=sum(1 for d in delta if d!=0)
        shp=arr
        for ax,d in enumerate(delta):
            if d: shp=np.roll(shp,d,axis=ax)
        prod=arr*shp
        w=s**a
        if a==0: E0=prod.sum()
        E+=w*a*prod.sum(); E2+=w*a*a*prod.sum()
    E/=m; E2/=m
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    Delta=(H+math.log(m))/n; Lam=E/n; VarA=E2-E*E
    return {"m":m,"H":H,"Delta":Delta,"Lambda":Lam,"E":E,"VarA":VarA,
            "ratio":(Delta/math.sqrt(Lam) if Lam>0 else None)}
def load_phase0():
    out={}
    with open(PH0/"n1_exact.json") as f: d=json.load(f)
    # pick the 3/5 minimizer
    for r in d["results"]:
        if abs(r["s_float"]-0.6)<1e-12:
            sup=r["minimizers"][0]["support"]; ws=[float(x) for x in r["minimizers"][0]["weights_float"]]
    p1=np.zeros(7); p1[sup]=ws; out["p1_06"]=p1
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    for o in d["results"]:
        if o["name"]=="n2_s_3over5":
            p2=np.zeros(49)
            for idx,w in zip(o["support"],o["weights_float"]): p2[idx]=w
            out["p2_06"]=p2
    with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
    p3=np.zeros(343)
    for idx,w in zip(d["support"],d["weights"]): p3[idx]=float(F(w))
    out["p3_06"]=p3
    return out

if __name__=="__main__":
    t0=time.time(); rng=np.random.default_rng(12345); res={"c0":c0,"u1":u1,"theta":theta}
    P=load_phase0()
    # ---------- (A) n=2 branch map: FISTA from S20 warm-start and random starts ----------
    # S20 support from phase0 json
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    S20=None
    for o in d["results"]:
        if o["name"]=="n2_s_3over5": S20=o["support"]
    x0=np.zeros(49)
    for i in S20: x0[i]=1/len(S20)
    n2rows=[]
    for s in [0.60,0.61,0.62,0.63,0.64,0.65,0.66,0.67,0.68,0.69,0.70,0.75,0.80,0.85,0.90,0.95,1.0]:
        starts=[("S20",x0)]
        if s in (0.70,0.75):
            for k in range(8):
                starts.append(("rand%d"%k, rng.dirichlet(np.ones(49))))
        best=None
        for name,p0 in starts:
            x,m=fista(p0,s,2,iters=8000)
            if best is None or m<best[1]: best=(x,m,name)
        x,m,name=best; st=stats(x,s,2)
        nnz=int((x>1e-9).sum())
        row={"s":s,"best_start":name,"support_size":nnz,"m":m,"inv_m":1/m,
             "Delta":st["Delta"],"Lambda":st["Lambda"],"ratio":st["ratio"],
             "support":np.nonzero(x>1e-9)[0].tolist()}
        n2rows.append(row)
        print("n=2 s=%.2f m=%.9f inv=%.6f supp=%d Lam=%.6f Delta=%.6f ratio=%s"%(
            s,m,1/m,nnz,st["Lambda"],st["Delta"],"%.5f"%st["ratio"] if st["ratio"] else "nan"))
    res["n2_branch"]=n2rows
    # exact check of crystal phase support at s=0.75 if found size 13
    crystal=None
    for row in n2rows:
        if abs(row["s"]-0.75)<1e-12 and row["support_size"]==13:
            crystal=row["support"]
    if crystal:
        S=crystal; kr=len(S); pos={v:t for t,v in enumerate(S)}
        states=[(i,j) for i in range(7) for j in range(7)]
        def a_of(x,y):
            a=0
            for u,v in zip(x,y):
                d=(u-v)%7
                if d in (1,6): a+=1
                elif d==0: pass
                else: return None
            return a
        NBR=[[(j,a_of(states[i],states[j])) for j in range(49) if a_of(states[i],states[j]) is not None] for i in range(49)]
        def solve_lin(M,b):
            n=len(M); AA=[row[:]+[b[i]] for i,row in enumerate(M)]
            for cc in range(n):
                piv=next((r for r in range(cc,n) if AA[r][cc]!=0),None)
                if piv is None: return None
                AA[cc],AA[piv]=AA[piv],AA[cc]; pv=AA[cc][cc]
                for r in range(n):
                    if r!=cc and AA[r][cc]!=0:
                        fac=AA[r][cc]/pv
                        for kk in range(cc,n+1): AA[r][kk]-=fac*AA[cc][kk]
            return [AA[i][n]/AA[i][i] for i in range(n)]
        crystal_exact=[]
        for sv in [F(7,10),F(3,4),F(4,5),F(17,20),F(9,10),F(19,20)]:
            rows=[]; b=[]
            for i in S:
                row=[F(0)]*kr
                for j,a in NBR[i]:
                    if j in pos: row[pos[j]]=sv**a
                rows.append(row+[F(-1)]); b.append(F(0))
            rows.append([F(1)]*kr+[F(0)]); b.append(F(1))
            sol=solve_lin(rows,b); p={S[t]:sol[t] for t in range(kr)}; m=sol[kr]
            assert all(v>0 for v in p.values())
            E=sum(p[x]*p[y]*(sv**a)*a for x in S for y,a in NBR[x] if y in p)/m
            H=-sum(float(v)*math.log(float(v)) for v in p.values())
            Delta=(H+math.log(float(m)))/2; Lam=float(E)/2
            crystal_exact.append({"s":[sv.numerator,sv.denominator],"s_float":float(sv),"support":S,
                "m":str(m),"m_float":float(m),"inv_m":1/float(m),"H":H,"Delta":Delta,"Lambda":Lam,
                "ratio":Delta/math.sqrt(Lam),
                "delta_ge_c045":bool(Delta>=0.45*math.sqrt(Lam))})
            print("CRYSTAL exact s=%s inv_m=%.9f supp=%d Delta=%.6f Lam=%.6f ratio=%.5f pass=%s"%(
                sv,1/float(m),kr,Delta,Lam,Delta/math.sqrt(Lam),Delta>=0.45*math.sqrt(Lam)))
        res["n2_crystal_exact"]=crystal_exact
    # ---------- (B) n=3 numeric continuation ----------
    p3_06=P["p3_06"]; p1=P["p1_06"]; p2=P["p2_06"]
    p3prod=np.kron(p2,p1) # index convention: tensor order? states index base7 last coord fastest; kron(p2,p1) gives coord1*7+... need match applyW axis conventions: replace with outer reshape
    # build tensor product p2 (coords 1,2) x p1 (coord3): index = 49*i2 +? Our states order itertools.product -> first coord slowest; np.kron(p2,p1) gives exactly (i,j,k)->p2[i,j]*p1[k]
    n3rows=[]
    for s in [0.56,0.57,0.58,0.59,0.60]:
        starts=[("p3_06",p3_06),("p2xp1",np.kron(p2,p1)),("p1xp2",np.kron(p1,p2))]
        if s in (0.56,0.58,0.60):
            for k in range(4): starts.append(("rand%d"%k,rng.dirichlet(np.ones(343))))
        best=None
        for name,p0 in starts:
            x,m=fista(p0,s,3,iters=5000)
            if best is None or m<best[1]: best=(x,m,name)
        x,m,name=best; st=stats(x,s,3); nnz=int((x>1e-7).sum())
        n3rows.append({"s":s,"best_start":name,"support_size":nnz,"m":m,"inv_m":1/m,
                       "Delta":st["Delta"],"Lambda":st["Lambda"],"ratio":st["ratio"]})
        print("n=3 s=%.2f m=%.9f inv=%.6f supp=%d Lam=%.6f Delta=%.6f ratio=%s"%(
            s,m,1/m,nnz,st["Lambda"],st["Delta"],"%.5f"%st["ratio"] if st["ratio"] else "nan"))
    res["n3_numeric"]=n3rows
    # ---------- (C) n=4 FISTA from p2xp2 and structured products ----------
    p4prod=np.kron(p2,p2)  # state (i,j,k,l) = p2(i,j)p2(k,l)
    p4=p4prod.reshape((7,)*4).ravel()
    n4rows=[]
    for s in [0.56,0.60]:
        starts=[("p2xp2",p4)]
        if s==0.60:
            # structured nonproduct: p3(p*) x p1
            starts.append(("pstarxp1",np.kron(p3_06,p1)))
            starts.append(("p1xpstar",np.kron(p1,p3_06)))
            for k in range(3): starts.append(("rand%d"%k,rng.dirichlet(np.ones(2401))))
        best=None
        for name,p0 in starts:
            x,m=fista(p0,s,4,iters=2500)
            if best is None or m<best[1]: best=(x,m,name)
        x,m,name=best; st=stats(x,s,4); nnz=int((x>1e-7).sum())
        n4rows.append({"s":s,"best_start":name,"support_size":nnz,"m":m,"inv_m":1/m,
                       "Delta":st["Delta"],"Lambda":st["Lambda"],"ratio":st["ratio"]})
        print("n=4 s=%.2f best=%s m=%.10f inv=%.6f supp=%d Lam=%.6f Delta=%.6f ratio=%s"%(
            s,name,m,1/m,nnz,st["Lambda"],st["Delta"],"%.5f"%st["ratio"] if st["ratio"] else "nan"))
    res["n4_numeric"]=n4rows
    res["elapsed_s"]=time.time()-t0
    with open(OUT/"phase1_explore.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
    print("elapsed",res["elapsed_s"])
