#!/usr/bin/env python3
"""Phase-62: newest D153 record verify; all swaps/edits; permutation SA;
multi-start evolution/anneal general rank4 hitting K<=F7^12; exact Rphi."""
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
cache={}; stats={"proposed":0,"rankfail":0,"hitfail":0,"evaluated":0,"cache_hits":0}
def evalK(B,exact=False):
    Br=rref(B)
    if Br is None: stats["rankfail"]+=1; return None
    key=tuple(Br.reshape(-1).tolist())
    if not exact and key in cache: stats["cache_hits"]+=1; return cache[key]
    if hitting(Br)!=0: stats["hitfail"]+=1; return None
    Df,wf=D_mitm(Br); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; Cfull=Z2/(Z*Z); target=E*LN; R2=0; Rp=0; EC=[]
    for i in range(12):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*(phi_exact(round(C,15)) if exact else float(phi_arr(np.array([round(C,15)]))[0])); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    out={"K":Br.tolist(),"D":len(Df),"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":-math.log(Cfull)-target,"E":E}
    if not exact: cache[key]=out; stats["evaluated"]+=1
    return out
K0=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)%7
t0=time.time(); base=evalK(K0,exact=True); print("BASE exact",base,"hit",hitting(K0),flush=True)
out={"baseline":base,"hitbad":hitting(K0),"targets":{"n12_new_record":0.5590882802896,"n9_Rphi":0.429682791149},"swaps":{},"edits":{},"hill":{},"sa":{},"evo":{},"notes":""}
# all66 swaps + all288 edits
sw=[]
for i in range(12):
    for j in range(i+1,12):
        K=K0.copy(); K[:,[i,j]]=K[:,[j,i]]; r=evalK(K); sw.append(r)
out["swaps"]={"min_Rphi":min(r["R_phi"] for r in sw),"min_R2":min(r["R_2"] if "R_2" in r else r["R2"] for r in sw)}
ed=[]; rf=hf=0
for i in range(4):
    for j in range(12):
        for val in range(7):
            if val==int(K0[i,j]): continue
            K=K0.copy(); K[i,j]=val; Br=rref(K)
            if Br is None: rf+=1; continue
            rr=evalK(Br); 
            if rr is None: hf+=1; continue
            rr["edit"]=[i,j,int(K0[i,j]),val]; ed.append(rr)
out["edits"]={"feasible":len(ed),"rankfail":rf,"hitfail":hf,"min_Rphi":min(r["R_phi"] for r in ed),"min_R2":min(r["R2"] for r in ed)}; print("swaps/edits",out["swaps"],out["edits"],"t",round(time.time()-t0,1),flush=True)
# permutation hillclimb + SA
def evalperm(perm): return evalK(K0[:,perm])
perm0=list(range(12)); cur=perm0.copy(); curv=evalperm(cur)["R_phi"]; path=[curv]
for it in range(20):
    bv=curv; bp=None
    for i in range(12):
        for j in range(i+1,12):
            p=cur.copy(); p[i],p[j]=p[j],p[i]; v=evalperm(p)["R_phi"]
            if v<bv-1e-12: bv=v; bp=p.copy()
    if bp is None: break
    cur=bp; curv=bv; path.append(curv)
out["hill"]={"best_Rphi":curv,"iters":len(path)-1,"best_perm":cur,"path":path}; print("hill",curv,len(path)-1,"t",round(time.time()-t0,1),flush=True)
rng=random.Random(20272101); bestSA=(curv,cur)
for rs in range(8):
    p=list(range(12)); rng.shuffle(p); cv=evalperm(p)["R_phi"]
    for it in range(120):
        i,j=rng.sample(range(12),2); q=p.copy(); q[i],q[j]=q[j],q[i]; v=evalperm(q)["R_phi"]
        temp=max(.0002,.004*(1-it/120))
        if v<cv or rng.random()<math.exp(-(v-cv)/temp): p=q; cv=v
        if v<bestSA[0]: bestSA=(v,q.copy())
out["sa"]={"best_Rphi":bestSA[0],"best_perm":bestSA[1],"trials":8*120}; print("SA",bestSA,"t",round(time.time()-t0,1),flush=True)
# evolutionary from baseline + older seeds
seeds=[]
for rows in [K0.tolist(), [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]], [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]], [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]]:
    rr=evalK(rows); 
    if rr: seeds.append(rr)
print("seeds",[(r["D"],round(r["R_phi"],6)) for r in seeds],flush=True)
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
        P0=np.array(rng.choice(parents)["K"],dtype=int)
        for i in range(4):
            if rng.random()<.5: B[i]=P0[rng.randrange(4)]
        if rng.random()<.5:
            i=rng.randrange(4); B[i]=(B[i]+P0[rng.randrange(4)])%7
    else:
        perm=list(range(12)); rng.shuffle(perm); B=B[:,perm]
    return B
pop=seeds[:]; attempts=0
while len(pop)<28 and attempts<500:
    attempts+=1; p=rng.choice(pop); rr=evalK(mutate(p["K"],rng,pop)); stats["proposed"]+=1
    if rr: pop.append(rr)
best_hist=[]; gen=0; budget=42.0
while gen<100 and time.time()-t0<budget:
    pop.sort(key=lambda x:x["R_phi"]); best_hist.append({"gen":gen,"best_Rphi":pop[0]["R_phi"],"D":pop[0]["D"]})
    new=pop[:6]; tries=0
    while len(new)<28 and tries<250:
        tries+=1; p=rng.choice(pop[:18]); p2=rng.choice(pop[:20]) if rng.random()<.35 else None; rr=evalK(mutate(p["K"],rng,[p2] if p2 else pop[:8])); stats["proposed"]+=1
        if rr: new.append(rr)
    pop=new; gen+=1
    if gen%10==0: print("gen",gen,"best",min(x["R_phi"] for x in pop),"evals",stats["evaluated"],"t",round(time.time()-t0,1),flush=True)
pop.sort(key=lambda x:x["R_phi"]); best=pop[0]
# exact validate best if grid lower than base grid
base_grid=evalK(K0)["R_phi"]; ex=evalK(best["K"],exact=True)
out["evo"]={"generations":gen,"population":len(pop),"best_grid":best,"best_exact":ex,"best_history":best_hist}
out["stats"]=stats; out["elapsed"]=time.time()-t0; out["base_grid"]=base_grid
print("BEST grid",best["R_phi"],"D",best["D"],"exact",ex["R_phi"],"gen",gen,"stats",stats,"elapsed",round(out["elapsed"],1),flush=True)
with open(OUT/"deep_search.json","w") as f: f.write(json.dumps(out,indent=2,default=lambda o: bool(o) if isinstance(o,np.bool_) else (int(o) if isinstance(o,np.integer) else float(o)))+"\n")
