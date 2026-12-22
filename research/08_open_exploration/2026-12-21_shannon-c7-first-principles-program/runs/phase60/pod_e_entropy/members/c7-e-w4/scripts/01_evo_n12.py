#!/usr/bin/env python3
"""Phase-60: evolutionary + targeted local search over general rank4 hitting
K<=F7^12; exact MITM6+6 D-trie Rphi/R2; record best/coverage."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); LN=math.log(1/u1)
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
cache={}; stats={"proposed":0,"rankfail":0,"hitfail":0,"evaluated":0,"cache_hits":0}
def evalK(B,record=True):
    Br=rref(B)
    if Br is None:
        stats["rankfail"]+=1; return None
    key=tuple(Br.reshape(-1).tolist())
    if key in cache:
        stats["cache_hits"]+=1; return cache[key]
    if not hitting(Br)==0:
        stats["hitfail"]+=1; return None
    Df,wf=D_mitm(Br); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; Cfull=Z2/(Z*Z); target=E*LN
    R2=0.0; Rp=0.0; EC=[]
    for i in range(12):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0]); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    out={"K":Br.tolist(),"D":len(Df),"E":E,"C_full":Cfull,"target":target,"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":-math.log(Cfull)-target,"hit_bad":0,"rank4":True}
    cache[key]=out; stats["evaluated"]+=1; return out
seeds_raw=[
 [[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]],
 [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]],
 [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]]
seeds=[evalK(s) for s in seeds_raw]; seeds=[s for s in seeds if s]; print("seeds",[(s["D"],s["R_phi"],s["R2"]) for s in seeds],flush=True)
def mutate(K,rng,parents=None):
    B=np.array(K,dtype=int).copy(); r=rng.random()
    if r<.35:
        for _ in range(rng.choice([1,1,2,3])): B[rng.randrange(4),rng.randrange(12)]=(B[rng.randrange(4),rng.randrange(12)]+rng.choice([-2,-1,1,2]))%7
    elif r<.55:
        i=rng.randrange(4)
        if rng.random()<.5: B[i]=np.array([rng.randrange(7) for _ in range(12)])
        else: B[i]=(B[i]+rng.choice([1,2])*np.array([rng.randrange(7) for _ in range(12)]))%7
    elif r<.72:
        if rng.random()<.5:
            i,j=rng.sample(range(12),2); B[:,[i,j]]=B[:,[j,i]]
        else:
            i,j=rng.sample(range(12),2); c=rng.randrange(1,7); B[:,i]=(B[:,i]+c*B[:,j])%7
    elif r<.87 and parents:
        P=np.array(rng.choice(parents)["K"]) if isinstance(rng.choice(parents),dict) else np.array(rng.choice(parents),dtype=int)
        for i in range(4):
            if rng.random()<.5: B[i]=P[rng.randrange(4)]
        if rng.random()<.5:
            i=rng.randrange(4); B[i]=(B[i]+P[rng.randrange(4)])%7
    else:
        perm=list(range(12)); rng.shuffle(perm); B=B[:,perm]
    return B
rng=random.Random(20271901); t0=time.time(); pop=seeds[:]; attempts=0; budget=40.0
while len(pop)<28 and attempts<500:
    attempts+=1; p=rng.choice(pop); m=mutate(p["K"],rng,pop); rr=evalK(m); stats["proposed"]+=1
    if rr: pop.append(rr)
print("initial pop",len(pop),"elapsed",round(time.time()-t0,1),flush=True)
best_hist=[]; gen=0
while gen<80 and time.time()-t0<budget:
    pop.sort(key=lambda x:x["R_phi"]); best_hist.append({"gen":gen,"best_Rphi":pop[0]["R_phi"],"best_D":pop[0]["D"]})
    newpop=pop[:6]
    tries=0
    while len(newpop)<28 and tries<200: 
        tries+=1; p1=rng.choice(pop[:16]); p2=rng.choice(pop[:20]) if rng.random()<.35 else None
        m=mutate(p1["K"],rng,[p2] if p2 else pop[:8]); rr=evalK(m); stats["proposed"]+=1
        if rr: newpop.append(rr)
    pop=newpop; gen+=1
    if gen%10==0: print("gen",gen,"best",min(p["R_phi"] for p in pop),"evals",stats["evaluated"],"t",round(time.time()-t0,1),flush=True)
pop.sort(key=lambda x:x["R_phi"]); best=pop[0]
# targeted greedy hillclimb from best for Rphi: all swaps+single edits if time
cur=best; path=[{"R_phi":cur["R_phi"],"R2":cur["R2"],"D":cur["D"],"K":cur["K"]}]; it=0
while it<3 and time.time()-t0<budget+25:
    K=np.array(cur["K"]); candbest=None; tries=0
    for i in range(12):
        for j in range(i+1,12):
            Kn=K.copy(); Kn[:,[i,j]]=Kn[:,[j,i]]; rr=evalK(Kn); stats["proposed"]+=1; tries+=1
            if rr and rr["R_phi"]<cur["R_phi"]-1e-12 and (candbest is None or rr["R_phi"]<candbest["R_phi"]): candbest=rr
    for i in range(4):
        for j in range(12):
            for val in range(7):
                if val==int(K[i,j]): continue
                Kn=K.copy(); Kn[i,j]=val; rr=evalK(Kn); stats["proposed"]+=1; tries+=1
                if rr and rr["R_phi"]<cur["R_phi"]-1e-12 and (candbest is None or rr["R_phi"]<candbest["R_phi"]): candbest=rr
    if candbest is None: break
    cur=candbest; it+=1; path.append({"R_phi":cur["R_phi"],"R2":cur["R2"],"D":cur["D"],"K":cur["K"]}); print("hill",it,cur["R_phi"],flush=True)
out={"seeds":seeds,"best_evo":best,"best_final":cur,"hill_iters":it,"hill_path":path,"best_history":best_hist,"generations":gen,"population":len(pop),"stats":stats,"elapsed":time.time()-t0,"targets":{"n12_Rphi_record":0.569253308209,"n9_Rphi":0.429682791149}}
print("BEST",cur["R_phi"],"D",cur["D"],"R2",cur["R2"],"elapsed",round(time.time()-t0,1),"stats",stats,flush=True)
with open(OUT/"evo_n12.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
