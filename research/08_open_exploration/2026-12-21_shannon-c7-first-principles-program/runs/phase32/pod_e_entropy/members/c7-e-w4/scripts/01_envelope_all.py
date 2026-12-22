#!/usr/bin/env python3
"""Phase-32: per-level Y=-ln C_i moments, support sizes, sharp mean+variance
envelope G(mu,v;L) L=ln3 and support-aware L=ln(max support); all crystals."""
import json, math, itertools, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); L3=math.log(3)
def G(mu,v,L):
    d=L-mu
    if d<=1e-14:
        return mu-math.log(mu) if mu>0 else 0.0 # Y=L deterministic -> g=0
    if v<=0: return mu-d # =2mu-L? wait g at deterministic =0; formula limit
    # formula ln[(d^2 e^{v/d}+ v e^{-d})/(d^2+v)]
    val=(d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v)
    return math.log(val)
def G_safe(mu,v,L):
    # deterministic limit returns 0
    if v<1e-14: return 0.0
    if mu>=L-1e-13: return 0.0
    return G(mu,v,L)
def enum_diffs(k):
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
_ED={}
def diffs(k):
    if k not in _ED: _ED[k]=enum_diffs(k)
    return _ED[k]
def D_from_basis_mitm(basis,n):
    B=np.array(basis,dtype=int)%7; d=len(basis); a=n//2; b=n-a
    L,wl=diffs(a); R,wr=diffs(b); sL=(L@B[:,:a].T)%7; sR=(R@B[:,a:].T)%7
    idx={}
    for j in range(len(R)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([L[i],R[j]])); outw.append(int(wl[i]+wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def eval_basis(basis,n,label):
    Df,wf=D_from_basis_mitm(basis,n); Kp=7**(n-len(basis)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum())
    E=float(np.sum(wf*Wf))/Z; target=E*math.log(1/u1); EC=[]; EY=[]; EY2=[]; maxsupp=[]; supphist=[]; detmass=[]; gcond_list=[]; cond_list=[]
    for i in range(n):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        ec=0.0; ey=0.0; ey2=0.0; ms=0; sh={}; dm=0.0
        class_mass={}; class_sy={}; class_sy2={}
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            ec+=prob*C
            y=-math.log(C); ey+=prob*y; ey2+=prob*y*y
            sup=int(np.sum(q>1e-12)); ms=max(ms,sup); sh[sup]=sh.get(sup,0.0)+prob
            class_mass[sup]=class_mass.get(sup,0.0)+prob; class_sy[sup]=class_sy.get(sup,0.0)+prob*y; class_sy2[sup]=class_sy2.get(sup,0.0)+prob*y*y
            if sup==1: dm+=prob
        # support-conditioned envelope Gcond = mu + ln sum_s mass_s exp(G(mu_s,v_s;ln s)-mu_s)
        cond=[]; sumexp=0.0
        for sup in sorted(class_mass):
            mss=class_mass[sup]; mu_s=class_sy[sup]/mss if mss>0 else 0.0; v_s=max(0.0,class_sy2[sup]/mss-mu_s*mu_s)
            Ls=math.log(max(1,sup)); Gs=G_safe(mu_s,v_s,Ls)
            cond.append({"s":sup,"mass":mss,"mu":mu_s,"var":v_s,"G":Gs}); sumexp+=mss*math.exp(Gs-mu_s)
        Gcond=ey+math.log(sumexp) if sumexp>0 else 0.0
        EC.append(ec); EY.append(ey); EY2.append(ey2); maxsupp.append(ms); supphist.append({str(k):v for k,v in sh.items()}); detmass.append(dm)
        gcond_list.append(Gcond); cond_list.append(cond)
    V=[EY2[i]-EY[i]**2 for i in range(n)]; g=[EY[i]+math.log(EC[i]) for i in range(n)]
    G3=[G_safe(EY[i],V[i],L3) for i in range(n)]
    GL=[G_safe(EY[i],V[i],math.log(max(1,maxsupp[i]))) for i in range(n)]
    R_J=sum(-math.log(EC[i]) for i in range(n))-target; R2=sum(EY)-target; gap=R2-R_J
    return {"label":label,"n":n,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"target":target,
            "EC":EC,"EY":EY,"VarY":V,"g":g,"G_Lln3":G3,"sumG_Lln3":sum(G3),"G_support":GL,"sumG_support":sum(GL),
            "R_J":R_J,"R2":R2,"gap":gap,"R_J_plus_sumG":R_J+sum(G3),"gap_shortfall":gap-sum(G3),
            "shortfall_to_zero":max(0.0,-R_J-sum(G3)),"max_support":maxsupp,"support_hist":supphist,"deterministic_mass":detmass,"Gcond":gcond_list,"sumGcond":sum(gcond_list),"cond_classes":cond_list,"R_J_plus_sumGcond":R_J+sum(gcond_list),"shortfall_Gcond":max(0.0,-R_J-sum(gcond_list)),"any_Gcond_gt_g":bool(any(gcond_list[i]>g[i]+1e-9 for i in range(n)))}
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L=[[1,2,3]]
n9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
def direct_sum_basis(bs):
    n=sum(len(b[0]) for b in bs); rows=[]; off=0
    for b in bs:
        l=len(b[0])
        for r in b:
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
        off+=l
    return rows
bases=[("n9best",n9best,9),("n9 K6+line",direct_sum_basis([L,K]),9),("n9 K*+line",direct_sum_basis([L,Ks]),9),
       ("n6 K",K,6),("n6 K*",Ks,6),("n9 3lines",direct_sum_basis([L,L,L]),9),
       ("n12 K*+K*",direct_sum_basis([Ks,Ks]),12),("n12 K6+K6",direct_sum_basis([K,K]),12),("n12 K6+K*",direct_sum_basis([K,Ks]),12),
       ("n15 K*+n9best",direct_sum_basis([Ks,n9best]),15),("n15 K6+n9best",direct_sum_basis([K,n9best]),15),("n15 K*+K*+line",direct_sum_basis([Ks,Ks,L]),15)]
rows=[]; t0=time.time()
for lab,b,n in bases:
    r=eval_basis(b,n,lab); rows.append(r); print(lab,"n",n,"R_J",round(r["R_J"],8),"gap",round(r["gap"],8),"sumG",round(r["sumG_Lln3"],8),"R_J+sumG",round(r["R_J_plus_sumG"],8),"maxsup",r["max_support"],flush=True)
# H n3 analytic deterministic C=[.58784718,1,1]
C1=0.5878471827791362; EC=[C1,1.0,1.0]; EY=[-math.log(c) for c in EC]; Var=[0,0,0]; g=[EY[i]+math.log(EC[i]) for i in range(3)]
target=sum(EY)+0.08125121108865263 # R_J=sum -lnEC - target; target=sumEY-R_J
R_Jh=0.08125121108865263; targeth=sum(EY)-R_Jh
rows.append({"label":"H n3 analytic","n":3,"EC":EC,"EY":EY,"VarY":Var,"g":g,"G_Lln3":[0,0,0],"sumG_Lln3":0,"G_support":[0,0,0],"sumG_support":0,"R_J":R_Jh,"R2":sum(EY)-targeth,"gap":0.0,"R_J_plus_sumG":R_Jh,"gap_shortfall":0.0,"shortfall_to_zero":0,"max_support":[1,1,1],"D_size":0,"Gcond":[0,0,0],"sumGcond":0.0,"cond_classes":[[{"s":1,"mass":1.0,"mu":0.0,"var":0.0,"G":0.0}]]*3,"R_J_plus_sumGcond":R_Jh,"shortfall_Gcond":0.0,"any_Gcond_gt_g":False})
out={"rows":rows,"L":L3,"elapsed":time.time()-t0,
     "min_shortfall_to_zero":min((r for r in rows if r["R_J"]<0),key=lambda r:r["shortfall_to_zero"]),
     "worst_shortfall_to_zero":max((r for r in rows if r["R_J"]<0),key=lambda r:r["shortfall_to_zero"]),
     "negative_RJ_plus_sumG":[r["label"] for r in rows if r["R_J_plus_sumG"]<=0],
     "any_G_gt_g":[r["label"] for r in rows for i in range(r["n"]) if r["G_Lln3"][i]>r["g"][i]+1e-9],
     "any_Gcond_gt_g":{r["label"]:r["any_Gcond_gt_g"] for r in rows},
     "negative_RJ_plus_sumGcond":[r["label"] for r in rows if r["R_J_plus_sumGcond"]<=0],
     "min_RJ_plus_sumGcond":min(rows,key=lambda r:r["R_J_plus_sumGcond"])["label"],
     "note":"G formula from brief/Phase31 used; support-aware L_i=ln(max support at level); numeric/lab."}
with open(OUT/"envelope_all.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("elapsed",time.time()-t0)
for r in rows:
    print("%-18s n=%d RJ=%+.8f gap=%.8f sumG=%.8f RJ+sumG=%+.8f Gcond=%.8f RJ+sumGcond=%+.8f short=%.8f"%(r["label"],r["n"],r["R_J"],r["gap"],r["sumG_Lln3"],r["R_J_plus_sumG"],r["sumGcond"],r["R_J_plus_sumGcond"],r["shortfall_Gcond"]))
