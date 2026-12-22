"""Phase62: longer multi-start SA/evolution/order search from newest D153 record .559088280290; exact n12 evaluator."""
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
combos=np.array([(a,b,c,d) for a in range(7) for b in range(7) for c in range(7) for d in range(7) if (a,b,c,d)!=(0,0,0,0)],dtype=np.int16)
def hitting(K):
    vals=(combos@np.array(K,dtype=np.int16))%7
    return bool(np.any((vals==3)|(vals==4),axis=1).all())
cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=12):
    cube.append(tuple(x%7 for x in h)); cw.append(sum(1 for x in h if x!=0))
cube=np.array(cube,dtype=np.int16); cw=np.array(cw,dtype=np.int8)
def D_from_K(K):
    Karr=np.array(K,dtype=np.int16); prod=(cube.astype(np.int32)@Karr.T.astype(np.int32))%7; mask=np.all(prod==0,axis=1)
    return [(tuple(int(v) if v!=6 else -1 for v in cube[i]),int(cw[i]),u**int(cw[i])) for i in np.where(mask)[0]]
def stats_from_leaves(inp,n):
    leaves=[(d,w,wt) for d,wt,w in inp]
    w=np.array([x[1] for x in leaves]); z=w.sum(); q=w/z
    E=float((q*np.array([x[2] for x in leaves])).sum()); target=E*ln(1/u); Cfull=float((q*q).sum()); Rfull=-ln(Cfull)-target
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
    return {"D":len(leaves),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull}
t0=time.time()
K0=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
R0,piv0=rref(K0); D0=D_from_K(R0); base=stats_from_leaves(D0,12)
print("BASELINE D",base["D"],"R2",base["R2"],"Rphi",base["R_phi"],"RJ",base["R_J"],"Rfull",base["R_full"],"rank",len(R0),"hitting",hitting(R0),flush=True)
cache={tuple(tuple(r) for r in R0):{**base,"K":[list(r) for r in R0]}}
Dbase=D0; ocache={}
def eval_order(order):
    key=tuple(order)
    if key in ocache: return ocache[key]
    leaves=[(tuple(dd[order[j]] for j in range(12)),wt,w) for dd,wt,w in Dbase]
    st=stats_from_leaves(leaves,12); st["order"]=[int(x) for x in order]; ocache[key]=st; return st
# neighborhoods all66 swaps + all288 edits
swaps=[]
for i in range(12):
    for j in range(i+1,12):
        o=list(range(12)); o[i],o[j]=o[j],o[i]; st=eval_order(o); swaps.append({"swap":[i,j],"order":o,"D":st["D"],"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"]})
bSw=min(swaps,key=lambda z:z["R_phi"]); print("66 swaps bestRphi",bSw["R_phi"],bSw["swap"],"time",time.time()-t0,flush=True)
edits=[]; cnt={"total":0,"rank_fail":0,"hit_fail":0,"feasible":0}; seen=set()
for r in range(4):
    for c in range(12):
        old=R0[r][c]
        for v in range(7):
            if v==old: continue
            cnt["total"]+=1; K=[list(row) for row in R0]; K[r][c]=v; rr=rref(K)
            if rr is None: cnt["rank_fail"]+=1; continue
            R,piv=rr
            if not hitting(R): cnt["hit_fail"]+=1; continue
            cnt["feasible"]+=1
            if R in seen: continue
            seen.add(R); D=D_from_K(R); st=stats_from_leaves(D,12); cache[R]={**st,"K":[list(row) for row in R]}; edits.append({"edit":[r,c,v],"D":st["D"],"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"K":[list(row) for row in R]})
bEd=min(edits,key=lambda z:z["R_phi"]) if edits else None; print("edits",cnt,"unique",len(edits),"bestRphi",bEd["R_phi"] if bEd else None,"time",time.time()-t0,flush=True)
# order SA restarts around baseline (fast via Dbase)
rng=np.random.default_rng(6262); sa=[]
for run in range(8):
    cur=list(range(12)) if run==0 else list(rng.permutation(12)); st=eval_order(cur); best=st; T=0.02
    for step in range(140):
        o=cur[:]
        if rng.random()<0.75:
            i,j=rng.integers(12,size=2)
            if i==j: continue
            o[i],o[j]=o[j],o[i]
        else:
            i,j=rng.integers(12,size=2)
            if i==j: continue
            x=o.pop(i); o.insert(j,x)
        s=eval_order(o); delta=s["R_phi"]-st["R_phi"]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)): cur=o; st=s
        if s["R_phi"]<best["R_phi"]: best=s
        T*=0.987
    sa.append({"run":run,"best":best,"order":best["order"]})
bestOrd=min([base,bSw]+[x["best"] for x in sa],key=lambda z:z["R_phi"]); print("order SA best",bestOrd["R_phi"],bestOrd.get("order"),"time",time.time()-t0,flush=True)
# general subspace SA/evolution
attempts=0; hit_count=0; eval_unique_spaces=len(cache); tsearch=time.time(); BUDGET=1600; gen=0; best=[base,"baseline","baseline"]; history=[]
def tryK(K,label):
    global attempts,hit_count,eval_unique_spaces,best
    attempts+=1; rr=rref(K)
    if rr is None: return None
    R,piv=rr
    if R in cache: return cache[R]
    if not hitting(R): return None
    hit_count+=1
    if eval_unique_spaces>=len(cache): pass
    D=D_from_K(R); st=stats_from_leaves(D,12); st["K"]=[list(r) for r in R]; st["pivots"]=list(piv); cache[R]=st; eval_unique_spaces+=1
    if st["R_phi"]<best[0]["R_phi"]-1e-12:
        best=[st,"general_"+str(label),label]; print("NEW BEST",st["R_phi"],"D",st["D"],"R2",st["R2"],"label",label,"eval",eval_unique_spaces,"time",time.time()-t0,flush=True)
    return st
# build initial population top20 from cache
def mutate(K,kind):
    R,piv=rref(K); K=[list(r) for r in R]; free=[c for c in range(12) if c not in piv]
    if kind=="swap":
        i,j=rng.integers(12,size=2)
        if i==j: return K
        for r in range(4): K[r][i],K[r][j]=K[r][j],K[r][i]
    elif kind=="edit1":
        r=int(rng.integers(4)); c=int(free[int(rng.integers(len(free)))]); K[r][c]=(K[r][c]+int(rng.choice([1,-1,2,-2,3,-3])))%7
    elif kind=="editk":
        for _ in range(int(rng.integers(2,5))):
            r=int(rng.integers(4)); c=int(free[int(rng.integers(len(free)))]); K[r][c]=(K[r][c]+int(rng.choice([1,-1,2,-2,3,-3])))%7
    elif kind=="rowreplace":
        r=int(rng.integers(4)); K[r]=[int(x) for x in rng.integers(0,7,size=12)]
    elif kind=="colshear":
        i,j=rng.integers(12,size=2)
        if i!=j:
            lam=int(rng.integers(1,7))
            for r in range(4): K[r][i]=(K[r][i]+lam*K[r][j])%7
    return K
def free_mix(A,B):
    rrA=rref(A); rrB=rref(B); A=rrA[0]; B=rrB[0]; pivA=rrA[1]; pivB=rrB[1]; K=[list(r) for r in A]
    if pivA==pivB:
        free=[c for c in range(12) if c not in pivA]
        for c in free:
            if rng.random()<0.5:
                for r in range(4): K[r][c]=B[r][c]
    else:
        K[int(rng.integers(4))]=list(B[int(rng.integers(4))])
    return K
# seed archive general from cache top
for restart in range(30):
    if eval_unique_spaces>=BUDGET+len(seen)+66 or time.time()-tsearch>120: break
    pop=sorted(cache.values(),key=lambda s:s["R_phi"])[:20]
    start=pop[int(rng.integers(min(len(pop),6)))]["K"] if restart%3 else [list(r) for r in R0]
    cur=[list(r) for r in start]; st=eval_order(list(range(12))) if False else cache[tuple(tuple(r) for r in rref(cur)[0])]
    T=0.03
    for step in range(80):
        if eval_unique_spaces>=BUDGET+len(seen)+66 or time.time()-tsearch>120: break
        kind=rng.choice(["swap","edit1","editk","rowreplace","colshear"],p=[0.32,0.30,0.16,0.12,0.10])
        K2=mutate(cur,kind); s2=tryK(K2,f"r{restart}s{step}")
        if s2 is None: continue
        delta=s2["R_phi"]-st["R_phi"]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)): cur=[list(r) for r in s2["K"]]; st=s2
        T*=0.985
        if eval_unique_spaces%100==0: print("general eval",eval_unique_spaces,"attempts",attempts,"best",best[0]["R_phi"],"time",time.time()-t0,flush=True)
    # mutation-only hillclimb from this restart best: small
    if eval_unique_spaces>=BUDGET+len(seen)+66 or time.time()-tsearch>120: break
    pop=sorted(cache.values(),key=lambda s:s["R_phi"])[:20]
    for rep in range(25):
        if eval_unique_spaces>=BUDGET+len(seen)+66 or time.time()-tsearch>120: break
        A=pop[int(rng.integers(len(pop)))]["K"]; B=pop[int(rng.integers(len(pop)))]["K"]; K=free_mix(A,B)
        if rng.random()<0.8: K=mutate(K,"edit1")
        tryK(K,f"cx{rng.integers(100000)}")
    gen+=1
print("search done general eval",eval_unique_spaces,"attempts",attempts,"hit",hit_count,"generations",gen,"time",time.time()-t0,flush=True)
# compile best across baseline/swaps/edits/orderSA/general
# general best stored in best[0] only if improved else baseline; find actual min cache values and order best
allvals=[{"R_phi":v["R_phi"],"R2":v["R2"],"D":v["D"],"R_J":v["R_J"],"R_full":v["R_full"],"K":v["K"]} for v in cache.values()]
bestGen=min(allvals,key=lambda z:z["R_phi"])
bestcand=bestGen if bestGen["R_phi"]<bestOrd["R_phi"] else {"R_phi":bestOrd["R_phi"],"R2":bestOrd["R2"],"D":bestOrd["D"],"R_J":bestOrd["R_J"],"R_full":bestOrd["R_full"],"K":[list(r) for r in R0],"order":bestOrd.get("order")}
out={"baseline":{"K":[list(r) for r in R0],"D":base["D"],"R2":base["R2"],"R_phi":base["R_phi"],"R_J":base["R_J"],"R_full":base["R_full"],"rank":4,"hitting_bad":0},"all66_swaps":{"count":66,"min_Rphi":bSw,"min_R2":min(swaps,key=lambda z:z["R2"]),"rows":swaps},"single_edits":{"raw_counts":cnt,"unique":len(edits),"best_Rphi":bEd,"best_R2":min(edits,key=lambda z:z["R2"]) if edits else None,"rows":edits},"order_sa":{"runs":len(sa),"best_Rphi":bestOrd["R_phi"],"best_order":bestOrd.get("order"),"runs_data":[{"run":x["run"],"best_Rphi":x["best"]["R_phi"],"order":x["order"]} for x in sa]},"general_search":{"unique_spaces":len(cache),"attempts":attempts,"hit_feasible":hit_count,"generations":gen,"budget_target":BUDGET,"elapsed_s":time.time()-tsearch},"best":{"R_phi":bestcand["R_phi"],"R2":bestcand["R2"],"R_J":bestcand["R_J"],"R_full":bestcand["R_full"],"D":bestcand["D"],"K":bestcand["K"],"order":bestcand.get("order")},"top20":[{"R_phi":v["R_phi"],"R2":v["R2"],"D":v["D"],"K":v["K"]} for v in sorted(cache.values(),key=lambda s:s["R_phi"])[:20]],"below_baseline":bestcand["R_phi"]<0.559088280290-1e-12,"any_Rphi_le_0":any(v["R_phi"]<=0 for v in cache.values()),"timing_s":time.time()-t0,"unique_orders":len(ocache)}
(OUT/"01_long_search.json").write_text(json.dumps(out,indent=2,default=lambda o:int(o) if isinstance(o,np.integer) else float(o)))
print("FINAL bestRphi",bestcand["R_phi"],"D",bestcand["D"],"R2",bestcand["R2"],"below",out["below_baseline"],"uniqueSpaces",len(cache),"orders",len(ocache),"time",time.time()-t0,flush=True)
