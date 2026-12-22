"""Phase61: independent D153 baseline verify; all66 swaps; all288 single-entry edits; permutation hillclimb/SA restarts."""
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
    out=[]
    for i in np.where(mask)[0]:
        hh=tuple(int(v) if v!=6 else -1 for v in cube[i]); wt=int(cw[i]); out.append((hh,wt,u**wt))
    return out
def stats_from_leaves(inp,n):
    # input tuples (d,wt,w); internal (d,weight,wt)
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
K0=[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]
R0,piv0=rref(K0); print("rank",len(R0),"hitting",hitting(R0),"time",time.time()-t0,flush=True)
D0=D_from_K(R0); base=stats_from_leaves(D0,12)
print("BASELINE",base["D"],base["R2"],base["R_phi"],base["R_J"],base["R_full"],flush=True)
# order evaluator via permuting base D
Dbase=[(d,wt,w) for d,wt,w in D0]; ocache={}
def eval_order(order):
    key=tuple(order)
    if key in ocache: return ocache[key]
    leaves=[(tuple(dd[order[j]] for j in range(12)),wt,w) for dd,wt,w in Dbase]
    st=stats_from_leaves(leaves,12); st["order"]=[int(x) for x in order]; ocache[key]=st; return st
# all66 swaps
swaps=[]
for i in range(12):
    for j in range(i+1,12):
        o=list(range(12)); o[i],o[j]=o[j],o[i]; st=eval_order(o)
        swaps.append({"swap":[i,j],"order":o,"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"D":st["D"]})
bR=min(swaps,key=lambda z:z["R_phi"]); b2=min(swaps,key=lambda z:z["R2"])
print("66 swaps done bestRphi",bR["R_phi"],bR["swap"],"bestR2",b2["R2"],"time",time.time()-t0,flush=True)
# all288 single-entry edits
edits=[]; counts={"total":0,"rank_fail":0,"hit_fail":0,"feasible":0}; seen={}
for r in range(4):
    for c in range(12):
        old=R0[r][c]
        for v in range(7):
            if v==old: continue
            counts["total"]+=1; K=[list(row) for row in R0]; K[r][c]=v
            rr=rref(K)
            if rr is None: counts["rank_fail"]+=1; continue
            R,piv=rr; key=R
            if not hitting(R): counts["hit_fail"]+=1; continue
            counts["feasible"]+=1
            if key in seen: continue
            D=D_from_K(R); st=stats_from_leaves(D,12); seen[key]=st
            edits.append({"edit":[r,c,v],"D":st["D"],"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"K":[list(row) for row in R]})
beR=min(edits,key=lambda z:z["R_phi"]) if edits else None; be2=min(edits,key=lambda z:z["R2"]) if edits else None
print("edits",counts,"unique",len(edits),"bestRphi",beR["R_phi"] if beR else None,beR["edit"] if beR else None,"time",time.time()-t0,flush=True)
# permutation hillclimb baseline best-improvement
def hillclimb(start,first=False,maxsteps=15):
    cur=list(start); st=eval_order(cur); curve=[float(st["R_phi"])]; evals=0
    for it in range(maxsteps):
        bestst=None; besto=None; bestv=st["R_phi"]
        cand=[]
        for i in range(12):
            for j in range(i+1,12):
                o=cur[:]; o[i],o[j]=o[j],o[i]; s=eval_order(o); evals+=1
                if first and s["R_phi"]<bestv-1e-12: bestv=s["R_phi"]; besto=o; bestst=s; break
                if s["R_phi"]<bestv-1e-12: bestv=s["R_phi"]; besto=o; bestst=s
            if first and bestst is not None: break
        if bestst is None: break
        cur=besto; st=bestst; curve.append(float(st["R_phi"]))
    return {"start":list(start),"steps":len(curve)-1,"curve":curve,"best":st,"order":cur,"evals":evals}
hc_base=hillclimb(list(range(12))); print("HC base steps",hc_base["steps"],"best",hc_base["best"]["R_phi"],hc_base["order"],"time",time.time()-t0,flush=True)
rng=np.random.default_rng(6161); restarts=[]
# first-improvement random restarts (random neighbor search until local via random sampling)
for k in range(12):
    start=list(rng.permutation(12)); cur=start[:]; st=eval_order(cur); curve=[float(st["R_phi"])]
    for it in range(25):
        # sample all swaps? random subset 15 swaps and take best improvement
        best=None; bestv=st["R_phi"]
        orderlist=list(itertools.combinations(range(12),2)); rng.shuffle(orderlist)
        for i,j in orderlist[:20]:
            o=cur[:]; o[i],o[j]=o[j],o[i]; s=eval_order(o)
            if s["R_phi"]<bestv-1e-12: bestv=s["R_phi"]; best=o
        if best is None: break
        cur=best; st=eval_order(cur); curve.append(float(st["R_phi"]))
    restarts.append({"start":start,"steps":len(curve)-1,"curve":curve,"best":st,"order":cur})
print("HC restarts done best",min(r["best"]["R_phi"] for r in restarts),"time",time.time()-t0,flush=True)
# SA multiple restarts swap/insertion moves
sa=[]
for run in range(10):
    if run==0: cur=list(range(12))
    else: cur=list(rng.permutation(12))
    st=eval_order(cur); best=st; T=0.02; hist=[]
    for step in range(180):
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
        T*=0.987; hist.append(float(best["R_phi"]))
    sa.append({"run":run,"start":list(range(12)) if run==0 else None,"steps":180,"best":best,"final_order":cur,"best_history_last":hist[-1]})
print("SA done best",min(x["best"]["R_phi"] for x in sa),"time",time.time()-t0,flush=True)
# polish new best with full swap hillclimb (best improvement) up to 8 steps
bestSA=min((x["best"] for x in sa),key=lambda s:s["R_phi"])
polish=hillclimb(bestSA["order"],first=False,maxsteps=8)
print("POLISH from SA best steps",polish["steps"],"best",polish["best"]["R_phi"],polish["order"],"time",time.time()-t0,flush=True)
allorders={}
for s in swaps: allorders[tuple(s["order"])]=s
allorders[tuple(polish["order"])]=polish["best"]
for h in [hc_base]+restarts:
    allorders[tuple(h["order"])]=h["best"]
for x in sa: allorders[tuple(x["best"]["order"])]=x["best"]
bestP=min(allorders.values(),key=lambda s:s["R_phi"]); bestR=min(allorders.values(),key=lambda s:s["R2"])
out={"baseline":{"K":[list(r) for r in R0],"D":base["D"],"R2":base["R2"],"R_phi":base["R_phi"],"R_J":base["R_J"],"R_full":base["R_full"],"rank":4,"hitting_bad":0},"all66_swaps":{"count":66,"min_Rphi":{"swap":bR["swap"],"R_phi":bR["R_phi"],"order":bR["order"],"D":bR["D"],"R2":bR["R2"]},"min_R2":{"swap":b2["swap"],"R2":b2["R2"]},"rows":swaps},"single_edits":{"raw_counts":counts,"unique_feasible":len(edits),"best_Rphi":beR,"best_R2":be2,"rows":edits},"permutation_hillclimb":{"baseline":hc_base,"random_restarts":restarts},"polish":{"steps":polish["steps"],"order":polish["order"],"best":polish["best"],"curve":polish["curve"]},"sa":{"runs":len(sa),"steps_per_run":180,"best_Rphi":min(x["best"]["R_phi"] for x in sa),"best":min((x["best"] for x in sa),key=lambda s:s["R_phi"]),"runs_data":sa},"best_Rphi":{"value":bestP["R_phi"],"order":bestP["order"],"D":bestP["D"],"R2":bestP["R2"],"R_J":bestP["R_J"],"R_full":bestP["R_full"]},"best_R2":{"value":bestR["R2"],"order":bestR["order"],"R_phi":bestR["R_phi"],"D":bestR["D"]},"below_record":bestP["R_phi"]<0.565016543052-1e-12,"any_Rphi_le_0":any(s["R_phi"]<=0 for s in allorders.values()),"unique_orders_evaluated":len(ocache),"unique_subspaces_d153_edits":len(seen),"timing_s":time.time()-t0}
(OUT/"01_d153_search.json").write_text(json.dumps(out,indent=2,default=lambda o:int(o) if isinstance(o,np.integer) else float(o)))
print("SUMMARY",{k:out[k] for k in ("below_record","any_Rphi_le_0","unique_orders_evaluated","unique_subspaces_d153_edits","timing_s")},"bestRphi",bestP["R_phi"],bestP["order"],"bestR2",bestR["R2"],"time",time.time()-t0,flush=True)
