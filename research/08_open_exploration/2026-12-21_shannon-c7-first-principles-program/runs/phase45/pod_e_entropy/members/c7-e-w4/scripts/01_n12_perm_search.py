#!/usr/bin/env python3
"""Phase-45: coordinate-permutation order search of n12 witness K12 (D149);
all66 swaps, greedy hillclimb, SA/tabu/multistart; R2/Rphi/RJ/Rfull."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); N=7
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
Wfile=HERE.parents[4]/"phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/02_verify_witness.json"
d=json.loads(Wfile.read_text()); K0=np.array(d["K12"],dtype=int)%7
print("K0 shape",K0.shape,"D witness",d["D_size"],flush=True)
# enumerate D all 3^12 differences filter K0 d=0
T=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16); wt=np.sum((T==1)|(T==6),axis=1).astype(np.int16)
syn=(T@K0.T)%7; mask=np.all(syn==0,axis=1); D=T[mask]; wf=wt[mask]; W=np.array([u1**int(w) for w in wf]); Z=float(W.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*W))/Z; target=E*math.log(1/u1); Cfull=Z2/(Z*Z)
print("D",len(D),"Z",Z,"E",E,"Cfull",Cfull,"target",target,flush=True)
def eval_perm(perm):
    # perm array: new coordinate order; Dp[:,i]=D[:,perm[i]]
    Dp=D[:,perm]; R2=0.0; Rp=0.0; EC=[]
    for i in range(12):
        groups={}
        for dd,w in zip(Dp,W):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z
            er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0]); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    R2-=target; Rp-=target; RJ=sum(-math.log(x) for x in EC)-target; Rfull=-math.log(Cfull)-target
    return {"R2":R2,"R_phi":Rp,"R_J":RJ,"R_full":Rfull}
perm0=list(range(12)); v0=eval_perm(perm0); print("orig",v0,flush=True)
# all 66 swaps
sw=[]
for i in range(12):
    for j in range(i+1,12):
        p=perm0.copy(); p[i],p[j]=p[j],p[i]; v=eval_perm(p); sw.append({"swap":[i,j],"perm":p,**v})
print("all swaps minR2",min(sw,key=lambda x:x["R2"]),"minRphi",min(sw,key=lambda x:x["R_phi"]),flush=True)
# greedy hillclimb best improvement
def hill(perm,obj,maxit=30):
    cur=eval_perm(perm); path=[{"perm":list(perm),"val":cur[obj]}]
    for it in range(maxit):
        bestv=cur[obj]; bestp=None
        for i in range(12):
            for j in range(i+1,12):
                p=perm.copy(); p[i],p[j]=p[j],p[i]; v=eval_perm(p)
                if v[obj]<bestv-1e-12: bestv=v[obj]; bestp=p
        if bestp is None: break
        perm=bestp; cur=eval_perm(perm); path.append({"perm":list(perm),"val":cur[obj]})
    return perm,cur,path
res={}
for obj in ["R2","R_phi"]:
    p,c,path=hill(perm0,obj); res[obj]={"perm":p,"values":c,"iters":len(path),"path":path}
    print("hill",obj,"best",c[obj],"perm",p,"iters",len(path),flush=True)
# random restarts hillclimb (limited iterations) and SA
rng=random.Random(20271001); restarts=[]; t0=time.time()
for r in range(24):
    p=list(range(12)); rng.shuffle(p); obj="R2" if r%2==0 else "R_phi"
    pp,cc,path=hill(p,obj,maxit=12); restarts.append({"obj":obj,"start":p,"perm":pp,"values":cc,"iters":len(path)})
print("restarts done",len(restarts),"time",time.time()-t0,flush=True)
# SA random swaps 6000 iterations tracking global best
cur=list(range(12)); curv=eval_perm(cur); best={"perm":cur.copy(),**curv}; bestR2=curv["R2"]; bestRp=curv["R_phi"]; T0=.05
for it in range(6000):
    i,j=rng.sample(range(12),2); p=cur.copy(); p[i],p[j]=p[j],p[i]; v=eval_perm(p)
    temp=max(.001,T0*(1-it/6000))
    if v["R2"]<curv["R2"] or rng.random()<math.exp(-(v["R2"]-curv["R2"])/temp):
        cur=p; curv=v
        if v["R2"]<bestR2: bestR2=v["R2"]; best={"perm":p.copy(),**v}
    if v["R_phi"]<bestRp: bestRp=v["R_phi"]; best["bestRphi_perm"]=p.copy(); best["bestRphi"]=v["R_phi"]
print("SA done time",time.time()-t0,"bestR2",bestR2,"bestRp",bestRp,flush=True)
# aggregate best candidates
allvals=[{"perm":perm0,**v0}]+sw+[x for x in restarts]+[{"perm":best["perm"],**{k:best[k] for k in ["R2","R_phi","R_J","R_full"]}}]
# add SA best Rphi separately
allvals.append({"perm":best.get("bestRphi_perm",best["perm"]),"R2":float('nan'),"R_phi":best["bestRphi"]})
out={"original":v0,"n_swaps":len(sw),"swaps":sw,"hill_R2":res["R2"],"hill_Rphi":res["R_phi"],"restarts":restarts,
     "sa":{"best_R2":bestR2,"best_Rphi":bestRp,"perm_R2":best["perm"],"values_R2":{k:best[k] for k in ["R2","R_phi","R_J","R_full"]},"perm_Rphi":best.get("bestRphi_perm")},
     "best_R2":min([x for x in allvals if not (isinstance(x.get("R2"),float) and math.isnan(x["R2"]))],key=lambda x:x["R2"]),
     "best_Rphi":min(allvals,key=lambda x:x["R_phi"]),
     "targets":{"n9_R2":0.006290758767103943,"n9_Rphi":0.429682791149131},
     "elapsed":time.time()-t0}
with open(OUT/"n12_perm_search.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("BEST R2",out["best_R2"]["R2"],out["best_R2"]["perm"],"BEST Rphi",out["best_Rphi"]["R_phi"],out["best_Rphi"]["perm"],flush=True)
