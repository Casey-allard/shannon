#!/usr/bin/env python3
"""Phase-46: verify n12 D171 witness; all66 swaps, all288 single-entry edits;
greedy combined swap/edit hillclimb for R2/Rphi; D-trie numeric."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# phi grid
_CG=np.linspace(1/7,1,30001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1.0/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1.0/_m+_db; _a=1.0/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None)
        _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
P3=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16); P3=P3[np.any(P3!=0,axis=1)]
# all 3^6 offsets and weights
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
    K=np.array(K,dtype=int)%7; V=(P3@K)%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def rank4(K): return bool(np.linalg.matrix_rank(np.array(K,dtype=float))==4)
def evalK(K):
    Df,wf=D_mitm(K); Kp=7**8; Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; m=Z/Kp; Cfull=Z2/(Z*Z); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    R2=0; Rp=0; EC=[]
    for i in range(12):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z
            er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0]); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"D":len(Df),"E":E,"Z":Z,"C_full":Cfull,"target":target,"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":Rfull,"EC":EC}
K0=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
K0=np.array(K0,dtype=int)%7; t0=time.time(); bit=hitting(K0); r0=evalK(K0); print("orig rank",rank4(K0),"hitbad",bit,"D",r0["D"],"E",r0["E"],"R2",r0["R2"],"Rphi",r0["R_phi"],"RJ",r0["R_J"],"Rfull",r0["R_full"],flush=True)
# all66 swaps
swaps=[]
for i in range(12):
    for j in range(i+1,12):
        K=K0.copy(); K[:,[i,j]]=K[:,[j,i]]; r=evalK(K); swaps.append({"swap":[i,j],"K":K.tolist(),**{k:r[k] for k in ["D","R2","R_phi","R_J","R_full"]}})
print("swaps done t",round(time.time()-t0,2),"minR2",min(swaps,key=lambda x:x["R2"]),"minRphi",min(swaps,key=lambda x:x["R_phi"]),flush=True)
# all288 single-entry edits
edits=[]; n_hits=0; rankfail=0; hitfail=0
for i in range(4):
    for j in range(12):
        for val in range(7):
            if val==int(K0[i,j]): continue
            K=K0.copy(); K[i,j]=val
            if not rank4(K): rankfail+=1; continue
            if hitting(K)!=0: hitfail+=1; continue
            n_hits+=1; r=evalK(K); edits.append({"edit":[i,j,int(K0[i,j]),val],"K":K.tolist(),**{k:r[k] for k in ["D","R2","R_phi","R_J","R_full"]}})
print("edits done",len(edits),"rankfail",rankfail,"hitfail",hitfail,"minR2",min(edits,key=lambda x:x["R2"]),"minRphi",min(edits,key=lambda x:x["R_phi"]),"t",round(time.time()-t0,2),flush=True)
# combined greedy hillclimb for R2 and Rphi from original
def neighbors(K):
    out=[]
    for i in range(12):
        for j in range(i+1,12):
            Kn=K.copy(); Kn[:,[i,j]]=Kn[:,[j,i]]; out.append(("swap",(i,j),Kn))
    for i in range(4):
        for j in range(12):
            for val in range(7):
                if val==int(K[i,j]): continue
                Kn=K.copy(); Kn[i,j]=val; out.append(("edit",(i,j,int(K[i,j]),val),Kn))
    return out
hill={}
for obj in ["R2","R_phi"]:
    K=K0.copy(); cur=evalK(K); path=[{"K":K.tolist(),obj:cur[obj]}] ; it=0
    while it<6:
        best=None; bestv=cur[obj]
        for typ,mv,Kn in neighbors(K):
            if typ=="edit" and (not rank4(Kn) or hitting(Kn)!=0): continue
            rr=evalK(Kn)
            if rr[obj]<bestv-1e-12: bestv=rr[obj]; best=(typ,mv,Kn,rr)
        if best is None: break
        K=best[2]; cur=best[3]; it+=1; path.append({"K":K.tolist(),obj:cur[obj],"move":[best[0],list(best[1])]});
        print("hill",obj,"iter",it,"val",cur[obj],"move",best[0],best[1],flush=True)
    hill[obj]={"best":cur,"K":K.tolist(),"iters":it,"path":path}
allvals=[]
for x in swaps+edits: allvals.append({"R2":x["R2"],"R_phi":x["R_phi"],"kind":("swap" if "swap" in x else "edit"),"detail":x.get("swap",x.get("edit"))})
allvals.append({"R2":r0["R2"],"R_phi":r0["R_phi"],"kind":"original"})
allvals.append({"R2":hill["R2"]["best"]["R2"],"R_phi":hill["R2"]["best"]["R_phi"],"kind":"hill_R2"})
allvals.append({"R2":hill["R_phi"]["best"]["R2"],"R_phi":hill["R_phi"]["best"]["R_phi"],"kind":"hill_Rphi"})
out={"original":{"D":r0["D"],"E":r0["E"],"Z":r0["Z"],"C_full":r0["C_full"],"target":r0["target"],"R2":r0["R2"],"R_phi":r0["R_phi"],"R_J":r0["R_J"],"R_full":r0["R_full"],"hit_bad":bit,"rank4":rank4(K0)},
     "swaps":swaps,"edits":edits,"edit_counts":{"hits":len(edits),"rankfail":rankfail,"hitfail":hitfail},"hill":hill,
     "best_R2":min(allvals,key=lambda x:x["R2"]),"best_Rphi":min(allvals,key=lambda x:x["R_phi"]),
     "negative_R2":[x for x in allvals if x["R2"]<=0],"negative_Rphi":[x for x in allvals if x["R_phi"]<=0],
     "below_n9_R2":[x for x in allvals if x["R2"]<0.006290758767103943],"below_n9_Rphi":[x for x in allvals if x["R_phi"]<0.429682791149131],
     "elapsed":time.time()-t0,"note":"all66 swaps, all288 edits, combined greedy hillclimb up to6 steps; numeric."}
with open(OUT/"D171_search.json","w") as f: f.write(json.dumps(out,indent=2,default=lambda o: bool(o) if isinstance(o,(np.bool_,)) else (int(o) if isinstance(o,(np.integer,)) else float(o)))+"\n")
print("BEST R2",out["best_R2"],"BEST Rphi",out["best_Rphi"],"elapsed",round(time.time()-t0,1),flush=True)
