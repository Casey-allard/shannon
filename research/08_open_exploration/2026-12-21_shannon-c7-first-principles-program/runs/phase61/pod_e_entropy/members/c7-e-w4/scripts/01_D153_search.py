#!/usr/bin/env python3
"""Phase-61: D153 baseline, all66 swaps, all288 single edits, permutation
hillclimb/SA; exact scalar Rphi validation of best."""
import json,math,itertools,random,time,functools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); LN=math.log(1/u1)
@functools.lru_cache(maxsize=None)
def phi_exact(C):
    if C>=1-1e-15: return 0.0
    if C<=1/7+1e-15: return math.log(7)
    best=1e9
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-9 or b>1+1e-9: continue
            a=max(0,min(1,a)); b=max(0,min(1,b)); H=0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=(m-k)*a*math.log(a)
            if H<best: best=H
    return best
_CG=np.linspace(1/7,1,10001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1/_m+_db; _a=1/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None); _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,math.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
P4=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16); P4=P4[np.any(P4!=0,axis=1)]
T6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int16); wt6=np.sum((T6==1)|(T6==6),axis=1).astype(np.int16)
def rref(B):
    M=np.array(B,dtype=int)%7; rows=4; r=0
    for c in range(12):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        r+=1
        if r==rows: break
    return M if r==rows else None
def hitting(B):
    B=np.array(B,dtype=int)%7; V=(P4@B)%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def D_mitm(K):
    K=np.array(K,dtype=int)%7; sL=(T6@K[:,:6].T)%7; sR=(T6@K[:,6:].T)%7; idx={}
    for j in range(len(T6)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(T6)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([T6[i],T6[j]])); outw.append(int(wt6[i]+wt6[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
Df_cache=None
def evalK(B,exact=False):
    global Df_cache
    Br=rref(B); K=np.array(Br,dtype=int)%7
    # recompute D every call; D may differ for edits
    Df,wf=D_mitm(K); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; Cfull=Z2/(Z*Z); target=E*LN
    R2=0; Rp=0; EC=[]
    for i in range(12):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C)
            erp+=p*(phi_exact(round(C,15)) if exact else float(phi_arr(np.array([round(C,15)]))[0])); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"K":Br.tolist(),"D":len(Df),"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":-math.log(Cfull)-target,"E":E}
K0=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=int)%7
t0=time.time(); r0=evalK(K0,exact=True); hit=hitting(K0); print("BASE",r0,"hitbad",hit,"t",round(time.time()-t0,1),flush=True)
out={"baseline":r0,"hitbad":hit,"rank4":True,"swaps":[],"edits":[],"edit_counts":{},"hill":{},"sa":{},"notes":""}
# all66 swaps
sw=[]
for i in range(12):
    for j in range(i+1,12):
        K=K0.copy(); K[:,[i,j]]=K[:,[j,i]]; r=evalK(K); r["perm"]=list(range(12)); r["perm"][i],r["perm"][j]=j,i; sw.append(r)
out["swaps"]=sw; print("swaps done min Rphi",min(r["R_phi"] for r in sw),"t",round(time.time()-t0,1),flush=True)
# all288 edits
ed=[]; rf=hf=0
for i in range(4):
    for j in range(12):
        for val in range(7):
            if val==int(K0[i,j]): continue
            K=K0.copy(); K[i,j]=val
            if rref(K) is None: rf+=1; continue
            if hitting(K)!=0: hf+=1; continue
            r=evalK(K); r["edit"]=[i,j,int(K0[i,j]),val]; ed.append(r)
out["edits"]=ed; out["edit_counts"]={"feasible":len(ed),"rankfail":rf,"hitfail":hf}; print("edits done",len(ed),"rf",rf,"hf",hf,"min Rphi",min(r["R_phi"] for r in ed),"t",round(time.time()-t0,1),flush=True)
# permutation hillclimb: best improvement over all swaps, up to 30
def evalperm(perm): return evalK(K0[:,perm],exact=False)
perm0=list(range(12)); basep=evalperm(perm0); cur=perm0.copy(); curv=basep["R_phi"]; path=[{"perm":perm0,"R_phi":curv}]
for it in range(30):
    bestv=curv; bestp=None
    for i in range(12):
        for j in range(i+1,12):
            p=cur.copy(); p[i],p[j]=p[j],p[i]; rp=evalperm(p)["R_phi"]
            if rp<bestv-1e-12: bestv=rp; bestp=p.copy()
    if bestp is None: break
    cur=bestp; curv=bestv; path.append({"perm":cur,"R_phi":curv})
out["hill"]={"best_perm":cur,"best_Rphi":curv,"iters":len(path)-1,"path":path}; print("hill done",curv,"it",len(path)-1,"t",round(time.time()-t0,1),flush=True)
# SA/multistart over permutations
rng=random.Random(20272001); bestSA=(curv,cur.copy(),None); trials=0
for restart in range(10):
    p=list(range(12)); rng.shuffle(p); curv2=evalperm(p)["R_phi"]; trials+=1
    for it in range(120):
        i,j=rng.sample(range(12),2); q=p.copy(); q[i],q[j]=q[j],q[i]; v=evalperm(q)["R_phi"]; trials+=1
        temp=max(.0002,.005*(1-it/120))
        if v<curv2 or rng.random()<math.exp(-(v-curv2)/temp): p=q; curv2=v
        if v<bestSA[0]: bestSA=(v,q.copy(),"restart%d_it%d"%(restart,it))
out["sa"]={"best_Rphi":bestSA[0],"best_perm":bestSA[1],"trials":trials}; print("SA done",bestSA[0],bestSA[1],"trials",trials,"t",round(time.time()-t0,1),flush=True)
# exact validation of best from all: compare grid minima record
cands=[("base",r0)]+[("swap",r) for r in sw]+[("edit",r) for r in ed]+[("hill",{"R_phi":curv,"K":K0[:,cur].tolist()}),("sa",{"R_phi":bestSA[0],"K":K0[:,bestSA[1]].tolist()})]
best=min(cands,key=lambda x:x[1]["R_phi"]); print("BEST",best[0],best[1]["R_phi"],"D",best[1].get("D"),"t",round(time.time()-t0,1),flush=True)
# exact scalar validation of best grid candidate and baseline
if "K" in best[1]:
    ex=evalK(best[1]["K"],exact=True); out["best_exact"]=ex; out["best_kind"]=best[0]
out["best_grid"]=best[1]; out["elapsed"]=time.time()-t0; out["targets"]={"n12_Rphi_record":0.565016543052,"n9_Rphi":0.429682791149}
out["negative_Rphi"]=[x for x in sw+ed if x["R_phi"]<=0]; out["below_record"]=[x for x in sw+ed if x["R_phi"]<0.5645]
with open(OUT/"D153_search.json","w") as f: f.write(json.dumps(out,indent=2,default=lambda o: bool(o) if isinstance(o,np.bool_) else (int(o) if isinstance(o,np.integer) else float(o)))+"\n")
print("DONE",out["elapsed"],flush=True)
