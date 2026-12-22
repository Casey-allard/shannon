#!/usr/bin/env python3
"""Phase-35: Grassmannian local search n9 3D hitting K; RREF, entry edits,
generator replacement, column shears/permutations, annealing/multistart;
D-trie R2/Rphi numeric."""
import json, math, itertools, random, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# phi grid
_CG=np.linspace(1/7,1,100001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1.0/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1.0/_m+_db; _a=1.0/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None)
        _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); WT=np.sum((T==1)|(T==6),axis=1).astype(np.int16); W=np.array([u1**int(w) for w in WT])
PTS=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int16); PTS=PTS[np.any(PTS!=0,axis=1)]
A=np.array([[1,2,3]])
def rref(B):
    M=np.array(B,dtype=int)%7; rows=M.shape[0]; r=0
    for c in range(9):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        r+=1
        if r==rows: break
    if r<rows: return None
    return M.astype(int)
def hitting(B):
    K=(PTS@B)%7
    return bool(np.all(np.any((K==3)|(K==4),axis=1)))
def evalB(B,label="",cache=None):
    B=rref(B)
    if B is None: return None
    key=tuple(B.reshape(-1).tolist())
    if cache is not None and key in cache: return cache[key]
    if not hitting(B): return None
    syn=(T@B.T)%7; mask=np.all(syn==0,axis=1); wf=WT[mask]; Wf=W[mask]; Z=float(Wf.sum()); E=float(np.sum(wf*Wf))/Z
    target=E*math.log(1/u1); R2=0.0; Rp=0.0; EC=[]
    for i in range(9):
        groups={}
        for dd,w in zip(T[mask],Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            er-=prob*math.log(C); erp+=prob*float(phi_arr(np.array([round(C,15)]))[0]); ec+=prob*C
        R2+=er; Rp+=erp; EC.append(ec)
    out={"label":label,"basis":B.tolist(),"D_size":int(mask.sum()),"E":E,"target":target,"R2":R2-target,"R_phi":Rp-target,"EC":EC,"hitting":True}
    if cache is not None: cache[key]=out
    return out
# random hitting seeds via set cover forms on F7^3
def random_hitting_seed(rng):
    npts=len(PTS); nforms=npts; masks=[]
    vals=(PTS@PTS.T)%7; cov=(vals==3)|(vals==4)
    for j in range(nforms): masks.append(int.from_bytes(np.packbits(cov[:,j]).tobytes(),'little'))
    full=(1<<npts)-1
    for tr in range(100):
        unc=full; chosen=[]
        for step in range(9):
            best=None; bs=-1
            cand=list(range(nforms)); rng.shuffle(cand)
            for fi in cand[:80]:
                if fi in chosen: continue
                sc=(masks[fi]&unc).bit_count()
                if sc>bs: bs=sc; best=fi
            chosen.append(best); unc&=~masks[best]
            if unc==0: break
        if unc==0:
            M=np.array([PTS[i] for i in chosen]); B=np.array([M[:,j]%7 for j in range(3)]).T # rows? columns of forms
            # K image: basis rows = rows of M? forms list l_i; K basis columns of M (9x3); need 3x9 rows = columns
            B=M.T
            B=rref(B)
            if B is not None and hitting(B): return B
    return None
n9best=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
rphibest=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
cache={}; rng=random.Random(20270501); t0=time.time(); stats={"proposed":0,"rankfail":0,"hittingfail":0,"evaluated":0}
def propose(B,strong=False):
    B=B.copy(); typ=rng.random()
    if typ<.35: # free entry edits
        nops=rng.choice([1,1,2,3])
        for _ in range(nops):
            i=rng.randrange(3); j=rng.randrange(9); B[i,j]=(B[i,j]+rng.choice([-2,-1,1,2]))%7
    elif typ<.50: # random generator replacement
        i=rng.randrange(3); B[i]=np.array([rng.randrange(7) for _ in range(9)])
        if rng.random()<.5: B[i]=(B[i]+B[(i+1)%3])%7
    elif typ<.68: # column shear
        j=rng.randrange(9); k=rng.randrange(9)
        if j!=k:
            c=rng.randrange(1,7); B[:,j]=(B[:,j]+c*B[:,k])%7
    elif typ<.80: # column permutation/sign
        j=rng.randrange(9); k=rng.randrange(9)
        if j!=k: B[:,[j,k]]=B[:,[k,j]]
        B[:,rng.randrange(9)]=(rng.choice([1,6])*B[:,rng.randrange(9)])%7
    elif typ<.92: # add random vector to row (generator replacement)
        i=rng.randrange(3); w=np.array([rng.randrange(7) for _ in range(9)]); c=rng.choice([1,2]); B[i]=(B[i]+c*w)%7
    else: # multiple free entries
        for _ in range(rng.randint(2,6)):
            B[rng.randrange(3),rng.randrange(9)]=(B[rng.randrange(3),rng.randrange(9)]+rng.choice([-2,-1,1,2]))%7
    return B
# hillclimb/anneal function
def search(start,objective="R2",iters=700,seed_temp=.02):
    global stats
    B=start.copy(); res=evalB(B,"start",cache)
    if res is None: return None
    cur=res; curval=res[objective]; best=res; bestval=curval; path=[]
    for it in range(iters):
        stats["proposed"]+=1
        cand=propose(B); Br=rref(cand)
        if Br is None: stats["rankfail"]+=1; continue
        if not hitting(Br): stats["hittingfail"]+=1; continue
        stats["evaluated"]+=1
        rr=evalB(Br,"",cache)
        val=rr[objective]
        temp=max(0.0005,seed_temp*(1-it/iters))
        if val<curval or rng.random()<math.exp(-(val-curval)/temp):
            B=Br; cur=rr; curval=val
            if val<bestval:
                best=rr; bestval=val; path.append({"it":it,"val":bestval,"D":rr["D_size"]})
    return {"start":res,"best":best,"bestval":bestval,"path":path}
results=[]
# search R2 from n9best and Rphi-best; search Rphi from both; plus random seeds
for name,seed in [("n9best",n9best),("Rphibest",rphibest)]:
    for obj in ["R2","R_phi"]:
        out=search(seed,obj,iters=750,seed_temp=.05 if obj=="R_phi" else .02)
        results.append({"run":"%s_%s"%(name,obj),"objective":obj,"start":out["start"],"best":out["best"],"improvement":out["start"][obj]-out["bestval"],"path":out["path"]})
        print("RUN",name,obj,"start",out["start"][obj],"best",out["bestval"],"D",out["best"]["D_size"],"rows",out["best"]["basis"],"elapsed",round(time.time()-t0,1),flush=True)
# random seeds
for k in range(3):
    seed=random_hitting_seed(rng)
    if seed is None: continue
    out=search(seed,"R2",iters=500,seed_temp=.03); results.append({"run":"rand%d_R2"%k,"objective":"R2","start":out["start"],"best":out["best"],"improvement":out["start"]["R2"]-out["bestval"],"path":out["path"]})
    out2=search(seed,"R_phi",iters=500,seed_temp=.06); results.append({"run":"rand%d_Rphi"%k,"objective":"R_phi","start":out2["start"],"best":out2["best"],"improvement":out2["start"]["R_phi"]-out2["bestval"],"path":out2["path"]})
allbest=[r["best"] for r in results]
out={"results":results,"stats":stats,"elapsed":time.time()-t0,
     "best_R2":min(allbest,key=lambda r:r["R2"]),"best_Rphi":min(allbest,key=lambda r:r["R_phi"]),
     "best_R2_value":min(r["R2"] for r in allbest),"best_Rphi_value":min(r["R_phi"] for r in allbest),
     "nth_baseline_R2":0.006290758767103943,"nth_global_Rphi":0.42968279113892316,
     "below_baseline_R2":[r["run"] for r in results if r["best"]["R2"]<0.006290758767103943],
     "below_global_Rphi":[r["run"] for r in results if r["best"]["R_phi"]<0.42968279113892316],
     "negative_R2":[r["run"] for r in results if r["best"]["R2"]<=0],"negative_Rphi":[r["run"] for r in results if r["best"]["R_phi"]<=0],
     "note":"RREF/hitting/D-trie numeric; RREF local search + annealing from two seeds + random hitting seeds; not exhaustive."}
with open(OUT/"grassmann_search.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("BEST R2",out["best_R2"]["label"],out["best_R2_value"],"rows",out["best_R2"]["basis"])
print("BEST Rphi",out["best_Rphi"]["label"],out["best_Rphi_value"],"rows",out["best_Rphi"]["basis"])
print("stats",stats,"belowR2",out["below_baseline_R2"],"belowRphi",out["below_global_Rphi"],"neg",out["negative_R2"],out["negative_Rphi"])
