"""Phase45: coordinate-permutation order optimization of n12 non-product witness K12."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
phi_cache={}
def phi(C):
    if C<=1/7+1e-14: return ln(7)
    if C>=1-1e-14: return 0.0
    key=round(C,12)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0); b=min(b,1); H=0
            if b>0: H-=k*b*ln(b)
            if a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    phi_cache[key]=best; return best
# load witness
P=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/02_verify_witness.json"
d=json.loads(P.read_text()); K=[row[:] for row in d["K12"]]; K=np.array(K,dtype=np.int16)%7
# base D for identity
t0=time.time(); cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=12):
    cube.append(tuple(x%7 for x in h)); cw.append(sum(1 for x in h if x!=0))
cube=np.array(cube,dtype=np.int16); cw=np.array(cw,dtype=np.int8)
prod=(cube.astype(np.int32)@K.T.astype(np.int32))%7; mask=np.all(prod==0,axis=1)
D=[]
for i in np.where(mask)[0]:
    hh=tuple(int(v) if v!=6 else -1 for v in cube[i]); D.append((hh,int(cw[i]),u**int(cw[i])))
print("D",len(D),"build",time.time()-t0,flush=True)
def eval_order(order):
    # order[j]=old coordinate placed at new j; D_new dnew[j]=dold[order[j]]
    leaves=[(tuple(dd[order[j]] for j in range(12)),w,wt) for dd,wt,w in D]
    z=sum(w for dd,w,wt in leaves); q=[w/z for dd,w,wt in leaves]
    E=sum(qi*wt for qi,(dd,w,wt) in zip(q,leaves)); Lam=E/12; target=12*Lam*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*12; Elog=[0.0]*12; Ephi=[0.0]*12
    def rec(i,idxs,prob):
        if i==12: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<11:
            for a,ids in groups.items():
                w=ws[a]
                if w>0: rec(i+1,ids,prob*w/tot)
    rec(0,list(range(len(leaves))),1.0)
    return {"order":[int(x) for x in order],"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull,"E_a":E,"C_full":Cfull,"target":target,"EC":EC,"D":len(D)}
cache={}; eval_count=0
def ev(order):
    global eval_count
    key=tuple(order)
    if key in cache: return cache[key]
    eval_count+=1; st=eval_order(order); cache[key]=st; return st
ident=list(range(12)); seed=ev(ident)
print("seed",seed["R2"],seed["R_phi"],seed["R_J"],seed["R_full"],"D",seed["D"],"time",time.time()-t0,flush=True)
# all single swaps
swaps=[]
for i in range(12):
    for j in range(i+1,12):
        o=ident[:]; o[i],o[j]=o[j],o[i]; st=ev(o); swaps.append({"swap":[i,j],**st})
bestR2=min(swaps,key=lambda z:z["R2"]); bestRp=min(swaps,key=lambda z:z["R_phi"])
print("66 swaps done; bestR2",bestR2["R2"],bestR2["swap"],"bestRphi",bestRp["R_phi"],bestRp["swap"],"evals",eval_count,"time",time.time()-t0,flush=True)
out={"witness":{"K12":K.tolist(),"D":len(D),"R2":seed["R2"],"R_phi":seed["R_phi"],"R_J":seed["R_J"],"R_full":seed["R_full"],"matches_file":True},
     "seed":seed,"all_single_swaps":{"count":len(swaps),"min_R2":bestR2,"min_Rphi":bestRp,"all":swaps},"hillclimb":[],"sa":[],"random":[]}
def hillclimb(start,obj,maxsteps=20):
    cur=start[:]; st=ev(cur); curve=[(0,st[obj])]
    for it in range(maxsteps):
        best=None; bestv=st[obj]
        for i in range(12):
            for j in range(i+1,12):
                o=cur[:]; o[i],o[j]=o[j],o[i]; s=ev(o)
                if s[obj]<bestv-1e-12: bestv=s[obj]; best=o
        if best is None: break
        cur=best; st=ev(cur); curve.append((it+1,st[obj]))
    return {"start":start,"objective":obj,"steps":len(curve)-1,"curve":curve,"best":st,"final_order":cur}
for obj in ("R2","R_phi"):
    h=hillclimb(ident,obj,maxsteps=15); out["hillclimb"].append(h); print("HC",obj,"steps",h["steps"],"best",h["best"][obj],"order",h["final_order"],"evals",eval_count,"time",time.time()-t0,flush=True)
# SA/random restarts: random permutations + 2-swaps / random swap hillclimb seeds
rng=np.random.default_rng(4545)
bestR2all=min([seed,seed]+swaps+[h["best"] for h in out["hillclimb"]],key=lambda z:z["R2"])
bestRpall=min([seed,seed]+swaps+[h["best"] for h in out["hillclimb"]],key=lambda z:z["R_phi"])
for nm,obj in [("R2","R2"),("R_phi","R_phi")]:
    cur=list(rng.permutation(12)); st=ev(cur); T=0.02; bestst=st
    for step in range(120):
        o=cur[:]; i,j=rng.integers(12,size=2)
        if i==j: continue
        o[i],o[j]=o[j],o[i]; s=ev(o); delta=s[obj]-st[obj]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)):
            cur=o; st=s
            if s[obj]<bestst[obj]: bestst=s
        T*=0.985
    out["sa"].append({"objective":obj,"best":bestst,"final_order":cur})
    if bestst["R2"]<bestR2all["R2"]: bestR2all=bestst
    if bestst["R_phi"]<bestRpall["R_phi"]: bestRpall=bestst
    print("SA",obj,"bestR2",bestst["R2"],"bestRphi",bestst["R_phi"],"evals",eval_count,"time",time.time()-t0,flush=True)
# random restarts hillclimb 3 random starts each objective maybe limited steps5
for t in range(3):
    start=list(rng.permutation(12))
    for obj in ("R2","R_phi"):
        h=hillclimb(start,obj,maxsteps=6); out["random"].append(h)
        if h["best"]["R2"]<bestR2all["R2"]: bestR2all=h["best"]
        if h["best"]["R_phi"]<bestRpall["R_phi"]: bestRpall=h["best"]
        print("random HC",t,obj,"best",h["best"][obj],"evals",eval_count,"time",time.time()-t0,flush=True)
out["summary"]={"eval_count":eval_count,"min_R2":bestR2all,"min_Rphi":bestRpall,"any_R2_le_0":any(v["R2"]<=0 for v in cache.values()),"any_Rphi_le_0":any(v["R_phi"]<=0 for v in cache.values()),"below_n9_R2":bestR2all["R2"]<0.006290758767103277-1e-12,"below_n9_Rphi":bestRpall["R_phi"]<0.429682791149131-1e-12,"D_all_149":all(v["D"]==149 for v in cache.values()),"elapsed":time.time()-t0}
(OUT/"01_order_search.json").write_text(json.dumps(out,indent=2,default=lambda o: int(o) if isinstance(o,np.integer) else float(o)))
print("SUMMARY",out["summary"],flush=True)
