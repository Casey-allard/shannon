#!/usr/bin/env python3
"""Phase-49: conditional support-shape/probability pattern extraction and
four-shape closure check across available crystals; per-type Rphi contributions."""
import json,math,itertools,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); N=7
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(2,8):
        mu=1/m; V=C-1/m
        if V<-1e-14: continue
        for k in range(1,m):
            db=math.sqrt(max(0,V)*(m-k)/(k*m)); da=math.sqrt(max(0,V)*k/((m-k)*m)); b=mu+db; a=mu-da
            if a<-1e-9: continue
            a=max(1e-300,a); b=max(1e-300,b); ent=-k*b*math.log(b)-(m-k)*a*math.log(a); best=min(best,ent)
    return best
def enumd(k):
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
_ED={}
def diffs(k):
    if k not in _ED: _ED[k]=enumd(k)
    return _ED[k]
def D_mitm(K,n):
    K=np.array(K,dtype=int)%7; a=n//2; b=n-a; L,wl=diffs(a); R,wr=diffs(b)
    sL=(L@K[:,:a].T)%7; sR=(R@K[:,a:].T)%7; idx={}
    for j in range(len(R)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([L[i],R[j]])); outw.append(int(wl[i]+wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def shape(sy):
    s=sorted(int(x) for x in sy if x in (0,1,6))
    # actual symbol differences values 0,1,6
    if len(s)==1: return "singleton"
    if len(s)==2:
        d=(s[1]-s[0])%7
        if d in (1,6): return "pair_adjacent"
        if d in (2,5): return "pair_gap2"
        return "pair_other"
    if len(s)==3 and set(s)=={0,1,6}: return "triple"
    return "other_%s"%s
def analyze(label,K,n):
    Df,wf=D_mitm(K,n); Kp=7**(n-len(K)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); E=float(np.sum(wf*Wf))/Z; target=E*math.log(1/u1)
    byshape={}; contrib={}; patterns=set(); trans={}; levels={}
    for i in range(n):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        levelcontrib={}; levelcount={}
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z; support=tuple(int(a) for a in np.where(q>1e-12)[0]); sh=shape(support)
            contrib[sh]=contrib.get(sh,0.0)+prob*phi(round(C,15)); byshape[sh]=byshape.get(sh,0)+1; patterns.add((sh,round(float(np.max(q)),6),round(C,6)))
            levelcontrib[sh]=levelcontrib.get(sh,0.0)+prob*phi(round(C,15)); levelcount[sh]=levelcount.get(sh,0)+1
            # children shapes if i<n-1
            if i<n-1:
                childgroups={}
                for a in support:
                    # mass for prefix+(a) is weight at that child; use arr mass directly as proxy for child total? Need actual child support; compute from D groups next level
                    pass
        levels[str(i+1)]={"shape_counts":levelcount,"phi_contrib":levelcontrib}
        # transitions from this level to next: recompute child groups shapes
        if i<n-1:
            childgroups={}
            for dd,w in zip(Df,Wf):
                pref=tuple(int(x) for x in dd[:i+1]); arr=childgroups.get(pref)
                if arr is None: arr=np.zeros(7); childgroups[pref]=arr
                arr[int(dd[i+1])]+=w
            # parent prefix mapping
            parent_shape={}
            for pref,mass in groups.items():
                mm=float(mass.sum()); q=mass/mm; support=tuple(int(a) for a in np.where(q>1e-12)[0]); parent_shape[pref]=shape(support)
            for pref,mass in childgroups.items():
                if pref[:-1] in parent_shape:
                    mm=float(mass.sum()); q=mass/mm; ch=shape(tuple(int(a) for a in np.where(q>1e-12)[0])); ps=parent_shape[pref[:-1]]; key=ps+"->"+ch; trans[key]=trans.get(key,0)+1
    Rphi=sum(contrib.values())-target; R2sum=sum(contrib.values()) # phi only
    out={"label":label,"n":n,"D":len(Df),"Z":Z,"E":E,"target":target,"R_phi_phi_sum_minus_target":Rphi,"shape_counts":byshape,"per_type_Rphi_contrib":contrib,"levels":levels,"transitions":trans,"n_unique_patterns_rounded":len(patterns),"patterns_sample":[list(x) for x in sorted(patterns)[:20]]}
    return out
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L=[[1,2,3]]
n9best=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
n9rphi=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
WA=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
def ds(bs):
    n=sum(len(b[0]) for b in bs); rows=[]; off=0
    for b in bs:
        l=len(b[0])
        for r in b:
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
        off+=l
    return rows
cryst=[("n6 K",K,6),("n6 K*",Ks,6),("n9 C1 Rphi-min",n9rphi,9),("n9best R2-min",n9best,9),("n12 WitnessA D171",WA,12),("n15 K*+n9best",ds([Ks,n9best]),15)]
rows=[]; t0=time.time()
for lab,Km,n in cryst:
    r=analyze(lab,Km,n); rows.append(r); print(lab,"n",n,"D",r["D"],"Rphi",r["R_phi_phi_sum_minus_target"],"shapes",r["shape_counts"],"patterns",r["n_unique_patterns_rounded"],"t",round(time.time()-t0,1),flush=True)
# closure: all observed shapes are within four
targets={"singleton","pair_adjacent","pair_gap2","triple"}
out={"rows":rows,"four_shapes":sorted(targets),"closure_shapes":all(set(r["shape_counts"])<=targets for r in rows),
     "outgoing_shapes":sorted(set(s for r in rows for s in r["shape_counts"] if s not in targets)),
     "missing_minimizers":"n12 Rphi-best D141 rows not loaded; n18/n21 Rphi minimizers not extracted here; n6 Rphi-min orbit rows not loaded (used n6 K/K*). Only available crystals tested.",
     "elapsed":time.time()-t0,"note":"D-trie support shapes; probability patterns rounded6; transitions level counts; numeric."}
with open(OUT/"support_trie.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("closure",out["closure_shapes"],"outgoing",out["outgoing_shapes"])
