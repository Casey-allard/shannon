#!/usr/bin/env python3
"""p101-w3 :: D_B-specific exact/float evaluation, coordinate scan and hill search.

IMPORTANT SCOPE.  Y is distributed on D_B = {y in {-1,0,1}^n : K_B y = 0 mod 7}
(the signed-ternary set, 7721 / 22755 / 355543 rows), NOT on the F7-subspace
W=span(D_B).  z = 1 + 2 sum_{pairs in D_B} u^{wt(y)}, u=1/(2cos(pi/7));
each +-pair carries mass 2 u^{wt}/z.  For a linear functional L on W (class
t in F7^d on a basis of W), P_c = mass{L(y)=c}.  This script evaluates the
TRUE D_B probabilities (float64) and exact Decimal for the selected optima.
It is a SEARCH (negative evidence), not a proof over all t.
"""
import sys, json, time, itertools
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"; OUT.mkdir(parents=True,exist_ok=True)
P100=HERE.parents[4]/"phase100/pod_e_entropy/members/c7-e-w3/scripts"
sys.path.insert(0,str(P100))
import importlib.util as iu
spec=iu.spec_from_file_location("d03",str(P100/"03_forced_dfs.py")); d03=iu.module_from_spec(spec); spec.loader.exec_module(d03)
L=d03.L
getcontext().prec=100
C=l2=L.dec_consts(95); uD=C["u"]; u=float(uD)
PSTAR=Decimal("0.52604754180084351532382738598965980407686699685761751725992123971346079495580994")
THRESH={"A21":{"delta":Decimal("0.00059533625990383919424988673576695596624062731074385044533918971000410328649933"),
                "l2":Decimal("0.07895234525637141183531201398021402208971064990424461719356362820993839600049685"),
                "l3":Decimal("0.12407636167605773744221341326883832338631585832736321012794753005076216952824300")},
         "A12":{"delta":Decimal("0.0035518952554371985"),
                "l2":Decimal("0.09552743160466567079466809048295166641777262571074492112988567785208767547678270"),
                "l3":Decimal("0.12033793581884994783282211553340667422601779187990609919667791779756569348299467")}}
for k,v in THRESH.items():
    v["dA_pstar"]=v["delta"]*PSTAR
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
def build(name):
    Drep,wtrep,nrows=d03.build_pairs(name)  # reps of +-pairs, sorted by weight
    target={"n21":13,"n24new":14,"n30new":19}[name]
    b=[]; cur=np.zeros((0,Drep.shape[1]),dtype=np.int64)
    for v in Drep:
        if not b: rk=1
        else:
            _R,_=rref(np.vstack([cur,v.astype(np.int64)[None,:]])); rk=_R.shape[0]
        if rk>len(b):
            b.append(v.astype(np.int64)); cur=np.array(b,dtype=np.int64)
            if len(b)==target: break
    basis=np.array(b,dtype=np.int64); d=len(b)
    _Rb,piv=rref(basis); P=piv[:d]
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
    T=((Drep[:,P]%7)@Binv%7).astype(np.int16)
    assert np.array_equal((T.astype(np.int64)@basis)%7,Drep%7)
    wt=wtrep.astype(int)
    cw=np.bincount(wt,minlength=200)
    ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**int(w) for w,cc in enumerate(cw) if cc)
    Zf=float(ZD)
    q=(2.0*u**wt)/Zf
    # sum q should be 1-1/Z
    tot=float(q.sum())
    assert abs(tot-(1-1/Zf))<1e-12,(tot,1-1/Zf)
    return dict(Drep=Drep,T=T,basis=basis,wt=wt,cw=cw,ZD=ZD,Zf=Zf,q=q,d=d,m=len(wt),nrows=nrows)

def dist(vals,q):
    p1=float(q[(vals==1)|(vals==6)].sum()); p2=float(q[(vals==2)|(vals==5)].sum()); p3=float(q[(vals==3)|(vals==4)].sum())
    return p1,p2,p3,1.0-p1-p2-p3
def exact_dist(counts,uD,ZD):
    # counts: dict w -> count of pairs in each class
    def mass(cls):
        return (Decimal(2)*sum(Decimal(int(c))*uD**int(w) for (w,cl),c in counts.items() if cl==cls))/ZD
    return mass(1),mass(2),mass(3)
def classify(name,dat,t,obj="p1",A=None):
    vals=(dat["T"].astype(np.int64)@(np.asarray(t,dtype=np.int64)%7))%7
    p1,p2,p3,p0=dist(vals,dat["q"])
    if obj=="p1": return p1,p1,p2,p3,p0
    th=THRESH[A]; g=float(th["delta"])*p1-float(th["l2"])*p2-float(th["l3"])*p3
    return g,p1,p2,p3,p0
def hill(dat,t0,obj="p1",A=None,max_iter=100,eps=1e-14):
    T=dat["T"].astype(np.int16); d=dat["d"]; q=dat["q"]
    t=np.asarray(t0,dtype=np.int16)%7
    if not np.any(t): t[0]=1
    def f(vals):
        p1=float(q[(vals==1)|(vals==6)].sum()); p2=float(q[(vals==2)|(vals==5)].sum()); p3=float(q[(vals==3)|(vals==4)].sum())
        if obj=="p1": return p1,p1,p2,p3,1-p1-p2-p3
        th=THRESH[A]; return float(th["delta"])*p1-float(th["l2"])*p2-float(th["l3"])*p3,p1,p2,p3,1-p1-p2-p3
    vals=((T.astype(np.int64)@t.astype(np.int64))%7).astype(np.int16)
    cur=f(vals); it=0
    while it<max_iter:
        it+=1; best=None; bg=cur[0]+eps
        for j in range(d):
            Tj=T[:,j]
            for delta in range(1,7):
                nv=((vals.astype(np.int16)+delta*Tj)%7).astype(np.int16)
                r=f(nv)
                if r[0]>bg: bg=r[0]; best=(j,delta,nv,r)
        if best is None: break
        j,delta,vals,cur=best; t[j]=(int(t[j])+delta)%7
    return t,cur,it

t0=time.time(); ALL={}
for name in ["n21","n24new","n30new"]:
    dat=build(name); d=dat["d"]; q=dat["q"]; T=dat["T"].astype(np.int64)
    print("==",name,"d",d,"pairs",dat["m"],"Z",dat["Zf"],"shape",dat["Drep"].shape,flush=True)
    coord_rows=[]
    for j in range(dat["Drep"].shape[1]):
        tj=np.array([dat["basis"][k,j] for k in range(d)])%7
        vals=(T@tj)%7
        p1,p2,p3,p0=dist(vals,q)
        # independent direct column check (values on D_B are ternary)
        col=dat["Drep"][:,j].astype(int)
        assert abs(p1-float(q[col!=0].sum()))<1e-13
        coord_rows.append({"j":j,"p1":p1,"p2":p2,"p3":p3,"p0":p0,"t":[int(x) for x in tj]})
    solo=sorted(coord_rows,key=lambda r:(-r["p1"]))[0]
    # exhaustive support 1 and 2 in basis coordinates (canonical first nonzero in 1..3 = mod +-)
    best_supp=[{"supp":0,"p1":None}]
    cands=[]
    for k in (1,2):
        if k==1:
            for j in range(d):
                for a in (1,2,3):
                    t=np.zeros(d,dtype=np.int16); t[j]=a; cands.append(t)
        else:
            for j in range(d):
                for a in (1,2,3):
                    for l in range(j+1,d):
                        for b in range(1,7):
                            t=np.zeros(d,dtype=np.int16); t[j]=a; t[l]=b; cands.append(t)
    best2=None
    for t in cands:
        vals=(T@t.astype(np.int64))%7
        p1=float(q[(vals==1)|(vals==6)].sum())
        if best2 is None or p1>best2[0]: best2=(p1,t.copy())
    # hill starts: best support<=2 candidates (top 6), best coord, random starts
    scored=[]
    for t in cands:
        vals=(T@t.astype(np.int64))%7; scored.append((float(q[(vals==1)|(vals==6)].sum()),t.copy()))
    scored.sort(key=lambda x:-x[0])
    starts=[t for _,t in scored[:6]]+[np.array(solo["t"],dtype=np.int16)]
    rng=np.random.default_rng(10103+len(name))
    if name=="n30new": starts+= [rng.integers(0,7,d,dtype=np.int16).astype(np.int16) for _ in range(2)]
    else: starts+= [rng.integers(0,7,d,dtype=np.int16).astype(np.int16) for _ in range(10)]
    best=None
    for st in starts:
        t,cur,it=hill(dat,st,"p1")
        if best is None or cur[0]>best[0][0]: best=(cur,t.copy(),it)
    # hill on G for each A from best P1 and best coordinate
    Gres={}
    for A in ("A21","A12"):
        # evaluate G on coordinate + top support2 + best p1, then hill G
        gstarts=[np.array(solo["t"],dtype=np.int16),best[1].copy()]+[t for _,t in scored[:5]]
        gb=None
        for st in gstarts:
            t,cur,it=hill(dat,st,"G",A)
            if gb is None or cur[0]>gb[0][0]: gb=(cur,t.copy(),it)
        # also G at all coordinates and best P1
        gcoord=max((float(THRESH[A]["delta"])*r["p1"] for r in coord_rows))
        Gres[A]={"g_max":gb[0][0],"p1":gb[0][1],"p2":gb[0][2],"p3":gb[0][3],"p0":gb[0][4],
                 "t":[int(x) for x in gb[1]],"g_coord_max":gcoord,
                 "delta_pstar":str(THRESH[A]["dA_pstar"]),
                 "margin_to_delta_pstar":float(THRESH[A]["dA_pstar"])-gb[0][0]}
    # exact Decimal for best p1 and best coord and best G21
    def exact_for(t):
        vals=(T@np.asarray(t,dtype=np.int64))%7
        counts={}
        for w,val in zip(dat["wt"],vals):
            cl=int(val)
            if cl in (1,6): c=1
            elif cl in (2,5): c=2
            elif cl in (3,4): c=3
            else: continue
            counts[(int(w),c)]=counts.get((int(w),c),0)+1
        m1,m2,m3=exact_dist(counts,uD,dat["ZD"])
        return {"p1":str(m1),"p2":str(m2),"p3":str(m3),"p0":str(Decimal(1)-m1-m2-m3)}
    ex_best=exact_for(best[1]); ex_coord=exact_for(solo["t"])
    res={"name":name,"n":int(dat["Drep"].shape[1]),"d":d,"pairs":dat["m"],"nrows":dat["nrows"],
         "Z":str(dat["ZD"])[:110],"Z_float":dat["Zf"],
         "cw":[int(x) for x in dat["cw"]],"basis_weights":[int(dat["wt"][i]) for i in range(0)],
         "best_coord":solo,"coord_rows":coord_rows,
         "support2_best":{"p1":best2[0],"t":[int(x) for x in best2[1]]},
         "search_best":{"p1":best[0][1],"p2":best[0][2],"p3":best[0][3],"p0":best[0][4],"t":[int(x) for x in best[1]],
                        "exact":ex_best,"iters":best[2],"n_starts":len(starts),"method":"support<=2 exhaustive + hill(single-coordinate)"},
         "exact_best_coord":ex_coord,
         "max_coord_p1":max(r["p1"] for r in coord_rows),
         "G":Gres,
         "all_p1_below_pstar":bool(best[0][1]<float(PSTAR)),
         "margin_pstar_minus_bestp1":float(PSTAR)-best[0][1],
         "max_G_minus_delta_pstar":max(Gres[A]["g_max"]-float(THRESH[A]["dA_pstar"]) for A in Gres)}
    ALL[name]=res
    print(" best coord j",solo["j"],"p1",solo["p1"],"| support2",best2[0],"| hill best p1",best[0][1],best[0][2:], "iters",best[2],flush=True)
    for A in Gres: print("  G",A,Gres[A]["g_max"],"p1",Gres[A]["p1"],"delta*p*",Gres[A]["delta_pstar"],flush=True)
    print("  exact best",ex_best["p1"][:40],flush=True)

out={"script":"02_dB_distributions.py","scope":"D_B signed-ternary set, NOT full subspace W. Search only (no exhaustive proof over all t).",
     "pstar":str(PSTAR),"pstar_float":float(PSTAR),"u":str(uD)[:80],
     "thresholds":{A:{k:(str(v) if isinstance(v,Decimal) else v) for k,v in THRESH[A].items()} for A in THRESH},
     "results":ALL,"elapsed_s":time.time()-t0}
(OUT/"02_dB_distributions.json").write_text(json.dumps(out,indent=1))
print("elapsed",time.time()-t0)
