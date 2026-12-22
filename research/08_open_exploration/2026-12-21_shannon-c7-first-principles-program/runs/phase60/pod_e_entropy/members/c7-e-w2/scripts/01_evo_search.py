"""Phase60 w2: independent stochastic/evolutionary search over general rank4 hitting K<=F7^12 for Rphi."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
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
def rref(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); r=0; piv=[]
    for c in range(12):
        pr=next((i for i in range(r,m) if R[i][c]%7),None)
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; iv=pow(int(R[r][c]),-1,7); R[r]=[(x*iv)%7 for x in R[r]]
        for i in range(m):
            if i!=r and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(12)]
        piv.append(c); r+=1
        if r==m: break
    if r!=4: return None
    return tuple(tuple(row) for row in R[:4]),tuple(piv)
combos=[]
for a in range(7):
    for b in range(7):
        for c in range(7):
            for d in range(7):
                if a==b==c==d==0: continue
                combos.append((a,b,c,d))
combos=np.array(combos,dtype=np.int16); combos_T=combos
def hitting(K):
    vals=(combos@np.array(K,dtype=np.int16))%7
    return bool(np.any((vals==3)|(vals==4),axis=1).all())
cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=12):
    cube.append(tuple(x%7 for x in h)); cw.append(sum(1 for x in h if x!=0))
cube=np.array(cube,dtype=np.int16); cw=np.array(cw,dtype=np.int8)
def D_from_K(K):
    Karr=np.array(K,dtype=np.int16); prod=(cube.astype(np.int32)@Karr.T.astype(np.int32))%7; mask=np.all(prod==0,axis=1)
    out=[]
    for i in np.where(mask)[0]:
        hh=tuple(int(v) if v!=6 else -1 for v in cube[i]); wt=int(cw[i]); out.append((hh,wt,u**wt))
    return out
def stats(D,n):
    w=np.array([x[2] for x in D]); z=w.sum(); q=w/z
    E=float((q*np.array([x[1] for x in D])).sum()); target=E*ln(1/u); Cfull=float((q*q).sum()); Rfull=-ln(Cfull)-target
    leaves=[(x[0],float(w[i]),int(x[1])) for i,x in enumerate(D)]
    EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n
    def rec(i,idxs,prob):
        if i==n: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((x/tot)**2 for x in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<n-1:
            for a,ids in groups.items():
                x=ws[a]
                if x>0: rec(i+1,ids,prob*x/tot)
    rec(0,list(range(len(leaves))),1.0)
    return {"D":len(D),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull}
cache={}; eval_count=0; attempts=0; hit_count=0; t0=time.time()
def evalK(K):
    global eval_count
    rr=rref(K)
    if rr is None: return None
    R,piv=rr; key=R
    if key in cache: return cache[key]
    if not hitting(R): return None
    eval_count+=1; D=D_from_K(R); st=stats(D,12); st["K"]=[list(r) for r in R]; st["pivots"]=list(piv); cache[key]=st; return st
def try_candidate(K):
    global attempts,hit_count
    attempts+=1; rr=rref(K)
    if rr is None: return None
    R,piv=rr
    if R in cache: return cache[R]
    if not hitting(R): return None
    hit_count+=1
    return evalK(R)
# seeds
seeds={"D141_best":[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]],
       "D149_B":[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]],
       "D171_A":[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]}
bestR2=(1e9,None); bestRp=(1e9,None)
for nm,K in seeds.items():
    rr=rref(K); st=evalK(K); print("seed",nm,"D",st["D"],"Rphi",st["R_phi"],"R2",st["R2"],"time",time.time()-t0,flush=True)
    if st["R_phi"]<bestRp[0]: bestRp=(st["R_phi"],st)
    if st["R2"]<bestR2[0]: bestR2=(st["R2"],st)
rng=np.random.default_rng(6060)
def mutate(K,kind):
    R,piv=rref(K); K=[list(row) for row in R]; free=[c for c in range(12) if c not in piv]
    if kind=="swap":
        i,j=rng.integers(12,size=2)
        if i==j: return K
        for r in range(4): K[r][i],K[r][j]=K[r][j],K[r][i]
        return K
    if kind=="edit1":
        r=int(rng.integers(4)); c=int(free[int(rng.integers(len(free)))]); delta=int(rng.choice([1,-1,2,-2,3,-3])); K[r][c]=(K[r][c]+delta)%7; return K
    if kind=="editk":
        k=int(rng.integers(2,5))
        for _ in range(k):
            r=int(rng.integers(4)); c=int(free[int(rng.integers(len(free)))]); K[r][c]=(K[r][c]+int(rng.choice([1,-1,2,-2,3,-3])))%7
        return K
    if kind=="rowreplace":
        r=int(rng.integers(4)); K[r]=[int(x) for x in rng.integers(0,7,size=12)]; return K
    if kind=="colshear":
        # coordinate column shear on K columns (c_i <- c_i + lam c_j) then rref; arbitrary candidate
        i,j=rng.integers(12,size=2)
        if i==j: return K
        lam=int(rng.integers(1,7))
        for r in range(4): K[r][i]=(K[r][i]+lam*K[r][j])%7
        return K
    return K
# SA / stochastic hillclimb with restarts; fixed attempt budget to be substantial
BUDGET=2200; steps=0; restart=0; best_archive=[]
while eval_count<BUDGET and attempts<30000 and time.time()-t0<150:
    # choose start: current best with 70%; random seed/archive sometimes; alternate restarts
    if restart==0 or restart%3!=0: start=bestRp[1]["K"]
    else:
        start=list(seeds.values())[int(rng.integers(len(seeds)))]; start=rref(start)[0]
    cur=[list(r) for r in start]; st=evalK(cur); T=0.02; restart+=1
    for it in range(120):
        if eval_count>=BUDGET: break
        kind=rng.choice(["swap","edit1","editk","rowreplace","colshear"],p=[0.42,0.25,0.15,0.10,0.08])
        K2=mutate(cur,kind); s2=try_candidate(K2)
        if s2 is None: continue
        delta=s2["R_phi"]-st["R_phi"]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)):
            cur=[list(r) for r in s2["K"]]; st=s2
        if s2["R_phi"]<bestRp[0]: bestRp=(s2["R_phi"],s2); print("NEW BEST Rphi",s2["R_phi"],"D",s2["D"],"eval",eval_count,"attempts",attempts,"time",time.time()-t0,flush=True)
        if s2["R2"]<bestR2[0]: bestR2=(s2["R2"],s2)
        T*=0.985
        if eval_count%100==0: print("eval",eval_count,"attempts",attempts,"hit",hit_count,"bestRphi",bestRp[0],"bestR2",bestR2[0],"time",time.time()-t0,flush=True)
print("DONE eval",eval_count,"attempts",attempts,"hit",hit_count,"time",time.time()-t0,flush=True)
# evolutionary crossover polish: population top20, produce children crossover free entries + mutate, 300 attempts
pop=sorted(cache.values(),key=lambda s:s["R_phi"])[:20]
crossover_count=0
for gen in range(15):
    for rep in range(12):
        if eval_count>=BUDGET+300 or time.time()-t0>180: break
        A=rref(pop[int(rng.integers(len(pop)))]["K"])[0]; B=rref(pop[int(rng.integers(len(pop)))]["K"])[0]
        pivA=rref(A)[1]; pivB=rref(B)[1]
        if pivA==pivB:
            free=[c for c in range(12) if c not in pivA]; K=[list(r) for r in A]
            for c in free:
                if rng.random()<0.5:
                    for r in range(4): K[r][c]=B[r][c]
        else:
            K=[list(r) for r in A]; K[int(rng.integers(4))]=list(B[int(rng.integers(4))])
        # mutate 0-2 edits
        if rng.random()<0.7: K=mutate(K,"edit1")
        s2=try_candidate(K); crossover_count+=1
        if s2 is not None:
            if s2["R_phi"]<bestRp[0]: bestRp=(s2["R_phi"],s2); print("NEW BEST Rphi crossover",s2["R_phi"],"D",s2["D"],flush=True)
            if s2["R2"]<bestR2[0]: bestR2=(s2["R2"],s2)
    pop=sorted(cache.values(),key=lambda s:s["R_phi"])[:20]
    print("generation",gen,"eval",eval_count,"bestRphi",bestRp[0],"time",time.time()-t0,flush=True)
out={"search_budget":{"eval_budget":BUDGET,"crossover_extra":300,"attempts":attempts,"hit_feasible":hit_count,"evaluated_unique":eval_count,"restarts":restart,"elapsed_s":time.time()-t0,"moves":["coordinate swap (hitting invariant)","single free-entry edit","multi free-entry edit 2-4","row replacement","column shear","crossover free-entry mix/row mix + mutation"]},"seeds":{"D141_best":{"R_phi":cache[next(k for k in cache if True)]["R_phi"] if False else None},"note":"seeds evaluated; see best archive"},"best_Rphi":{"value":bestRp[0],"D":bestRp[1]["D"],"R2":bestRp[1]["R2"],"R_J":bestRp[1]["R_J"],"R_full":bestRp[1]["R_full"],"K":bestRp[1]["K"]},"best_R2":{"value":bestR2[0],"D":bestR2[1]["D"],"R_phi":bestR2[1]["R_phi"],"K":bestR2[1]["K"]},"top20":[{"R_phi":s["R_phi"],"R2":s["R2"],"D":s["D"],"K":s["K"]} for s in sorted(cache.values(),key=lambda s:s["R_phi"])[:20]],"below_record":bestRp[0]<0.5692533082091198-1e-12,"any_Rphi_le_0":any(s["R_phi"]<=0 for s in cache.values()),"new_record_rows":bestRp[1]["K"] if bestRp[0]<0.5692533082091198-1e-12 else None}
(OUT/"01_evo_search.json").write_text(json.dumps(out,indent=2))
print("SUMMARY eval",eval_count,"attempts",attempts,"hit",hit_count,"bestRphi",bestRp[0],"D",bestRp[1]["D"],"below",out["below_record"],"elapsed",out["search_budget"]["elapsed_s"],flush=True)
