#!/usr/bin/env python3
"""Phase-47: optimize Rphi around n12 Witness A/B via all66 swaps, all288
single-entry edits, greedy combined hillclimb and random SA."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
_CG=np.linspace(1/7,1,30001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1.0/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1.0/_m+_db; _a=1.0/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None)
        _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
P4=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16); P4=P4[np.any(P4!=0,axis=1)]
T6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int16); wt6=np.sum((T6==1)|(T6==6),axis=1).astype(np.int16)
def D_mitm(K):
    K=np.array(K,dtype=int)%7; sL=(T6@K[:,:6].T)%7; sR=(T6@K[:,6:].T)%7
    idx={}
    for j in range(len(T6)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(T6)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([T6[i],T6[j]])); outw.append(int(wt6[i]+wt6[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def hitting(K):
    K=np.array(K,dtype=int)%7; V=(P4@K)%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def rank4(K): return bool(np.linalg.matrix_rank(np.array(K,dtype=float))==4)
def evalK(K):
    Df,wf=D_mitm(K); Kp=7**8; Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; m=Z/Kp; Cfull=Z2/(Z*Z); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    R2=0.0; Rp=0.0; EC=[]
    for i in range(12):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z
            er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0]); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"D":len(Df),"E":E,"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":Rfull}
WA=np.array([[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]],dtype=int)%7
WB=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]],dtype=int)%7
t0=time.time(); out={"witnesses":{},"swaps":{},"edits":{},"hill":{},"sa":{}}
for name,K0 in [("A",WA),("B",WB)]:
    r0=evalK(K0); rec={"rank4":rank4(K0),"hitbad":hitting(K0),"D":r0["D"],"E":r0["E"],"R2":r0["R2"],"R_phi":r0["R_phi"],"R_J":r0["R_J"],"R_full":r0["R_full"],"K":K0.tolist()}; out["witnesses"][name]=rec; print("witness",name,rec,flush=True)
    swaps=[]
    for i in range(12):
        for j in range(i+1,12):
            K=K0.copy(); K[:,[i,j]]=K[:,[j,i]]; r=evalK(K); swaps.append({"swap":[i,j],"R2":r["R2"],"R_phi":r["R_phi"],"R_J":r["R_J"],"R_full":r["R_full"],"D":r["D"],"K":K.tolist()})
    minsw=min(swaps,key=lambda x:x["R_phi"]); out["swaps"][name]={"min_Rphi":minsw}; print("swaps",name,"minRphi",minsw["R_phi"],"swap",minsw["swap"],"R2",minsw["R2"],flush=True)
    edits=[]; rf=hf=0
    for i in range(4):
        for j in range(12):
            for val in range(7):
                if val==int(K0[i,j]): continue
                K=K0.copy(); K[i,j]=val
                if not rank4(K): rf+=1; continue
                if hitting(K)!=0: hf+=1; continue
                r=evalK(K); edits.append({"edit":[i,j,int(K0[i,j]),val],"R2":r["R2"],"R_phi":r["R_phi"],"R_J":r["R_J"],"R_full":r["R_full"],"D":r["D"],"K":K.tolist()})
    mine=min(edits,key=lambda x:x["R_phi"]); out["edits"][name]={"count":len(edits),"rankfail":rf,"hitfail":hf,"min_Rphi":mine}; print("edits",name,"count",len(edits),"minRphi",mine["R_phi"],"edit",mine["edit"],"R2",mine["R2"],flush=True)
# greedy Rphi hillclimb each
def neighbors(K):
    for i in range(12):
        for j in range(i+1,12):
            Kn=K.copy(); Kn[:,[i,j]]=Kn[:,[j,i]]; yield "swap",(i,j),Kn
    for i in range(4):
        for j in range(12):
            for val in range(7):
                if val==int(K[i,j]): continue
                Kn=K.copy(); Kn[i,j]=val
                if rank4(Kn) and hitting(Kn)==0: yield "edit",(i,j,int(K[i,j]),val),Kn
for name,K0 in [("A",WA),("B",WB)]:
    K=K0.copy(); cur=evalK(K); path=[{"K":K.tolist(),"R_phi":cur["R_phi"],"R2":cur["R2"]}]; it=0
    while it<8:
        best=None; bv=cur["R_phi"]
        for typ,mv,Kn in neighbors(K):
            rr=evalK(Kn)
            if rr["R_phi"]<bv-1e-12: bv=rr["R_phi"]; best=(typ,mv,Kn,rr)
        if best is None: break
        K=best[2]; cur=best[3]; it+=1; path.append({"K":K.tolist(),"R_phi":cur["R_phi"],"R2":cur["R2"],"move":[best[0],list(best[1])]}); print("hill",name,it,cur["R_phi"],best[0],best[1],flush=True)
    out["hill"][name]={"best":cur,"K":K.tolist(),"iters":it,"path":path}
# random SA/multistart swaps+edits for Rphi from A and B
rng=random.Random(20271101)
for name,K0 in [("A",WA),("B",WB)]:
    best={"K":K0.tolist(),"R_phi":evalK(K0)["R_phi"]}; bestv=best["R_phi"]
    for restart in range(6):
        K=K0.copy(); curv=evalK(K)["R_phi"]
        for it in range(350):
            r=rng.random(); Kn=K.copy()
            if r<.6:
                i,j=rng.sample(range(12),2); Kn[:,[i,j]]=Kn[:,[j,i]]
            else:
                i=rng.randrange(4); j=rng.randrange(12); val=rng.randrange(7)
                if val==int(K[i,j]): continue
                Kn[i,j]=val
                if not rank4(Kn) or hitting(Kn)!=0: continue
            v=evalK(Kn)["R_phi"]; temp=max(.001,.03*(1-it/350))
            if v<curv or rng.random()<math.exp(-(v-curv)/temp):
                K=Kn; curv=v
                if v<bestv: bestv=v; best={"K":K.tolist(),"R_phi":v}
    out["sa"][name]=best; print("SA",name,"bestRphi",bestv,flush=True)
out["elapsed"]=time.time()-t0
out["targets"]={"n9_Rphi":0.429682791149131,"n12_prior_best":0.573899143626}
out["note"]="Rphi optimization around n12 witnesses A/B; all66 swaps and all288 edits each; greedy hillclimb; SA swaps/edits 6x350; numeric."
with open(OUT/"Rphi_search.json","w") as f: f.write(json.dumps(out,indent=2,default=lambda o: bool(o) if isinstance(o,np.bool_) else (int(o) if isinstance(o,np.integer) else float(o)))+"\n")
print("DONE",out["elapsed"],"target",out["targets"],flush=True)
