#!/usr/bin/env python3
"""Phase-37: collect n9 crystal endpoints, exact D-trie R2/Rphi verification.
Exact mixture evaluator/MC not completed before deadline; no mixture minima claimed."""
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
            a=max(1e-300,a); b=max(1e-300,b); ent=-k*b*math.log(b)-(m-k)*a*math.log(a)
            best=min(best,ent)
    return best
# precompute diffs
T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); wt=np.sum((T==1)|(T==6),axis=1).astype(np.int16); W=np.array([u1**int(w) for w in wt]); P3=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int16); P3=P3[np.any(P3!=0,axis=1)]
def rref(B):
    M=np.array(B,dtype=int)%7; r=0
    for c in range(9):
        pr=next((i for i in range(r,3) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(3):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        r+=1
        if r==3: break
    return M if r==3 else None
def evalB(B,label):
    B=rref(B); K=(P3@B)%7; hit=bool(np.all(np.any((K==3)|(K==4),axis=1)))
    syn=(T@B.T)%7; mask=np.all(syn==0,axis=1); wf=wt[mask]; Wf=W[mask]; Z=float(Wf.sum()); E=float(np.sum(wf*Wf))/Z; target=E*math.log(1/u1)
    R2=0; Rp=0; EC=[]
    for i in range(9):
        groups={}
        for dd,w in zip(T[mask],Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z
            er-=p*math.log(C); erp+=p*phi(round(C,15)); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"label":label,"basis":B.tolist(),"hitting":hit,"D_size":int(mask.sum()),"E":E,"target":target,"R2":R2-target,"R_phi":Rp-target,"EC":EC}
crystals=[
 ("n9best",[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]),
 ("n9_Rphi_min",[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]),
 ("n9_phi_local_444148",[[1,0,0,4,5,2,4,4,6],[0,1,0,2,4,0,6,0,6],[0,0,1,0,0,0,4,0,5]]),
 ("n9_R2_improved_118952",[[1,0,0,0,4,2,5,5,4],[0,1,0,0,5,6,2,3,6],[0,0,1,4,0,0,5,0,5]])]
rows=[]; t0=time.time()
for lab,b in crystals:
    r=evalB(b,lab); rows.append(r); print(lab,"hit",r["hitting"],"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],flush=True)
out={"crystal_endpoints":rows,"n":len(rows),"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "mixture_status":"exact mixture evaluator not completed; no pairwise/triple/Dirichlet/SLSQP mixture evaluations; endpoints only",
     "note":"Phase37 partial: verified crystal endpoints; no mixture minima claimed. Baselines n9 R2 .006290758767/Rphi .429682791149."}
with open(OUT/"mix_endpoints.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("min R2",out["min_R2"]["label"],out["min_R2"]["R2"],"min Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"])
