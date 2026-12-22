"""Phase47: Rphi optimization over permutations/edits/swaps around n12 Witness A/B and D171 base."""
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
t0=time.time()
def rref(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); r=0
    for c in range(12):
        pr=next((i for i in range(r,m) if R[i][c]%7),None)
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; iv=pow(int(R[r][c]),-1,7); R[r]=[(x*iv)%7 for x in R[r]]
        for i in range(m):
            if i!=r and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(12)]
        r+=1
        if r==m: break
    return R[:r]
def rank_mod(K): return len(rref(K))
combos=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if a==b==c==d==0: continue
    combos.append((a,b,c,d))
combos=np.array(combos,dtype=np.int16)
def hitting_fast(K):
    vals=(combos@np.array(K,dtype=np.int16))%7
    hit=np.any((vals==3)|(vals==4),axis=1)
    return bool(hit.all())
cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=12):
    cube.append(tuple(x%7 for x in h)); cw.append(sum(1 for x in h if x!=0))
cube=np.array(cube,dtype=np.int16); cw=np.array(cw,dtype=np.int8)
def D_from_K(K):
    Karr=np.array(K,dtype=np.int16); prod=(cube.astype(np.int32)@Karr.T.astype(np.int32))%7; mask=np.all(prod==0,axis=1)
    D=[]
    for i in np.where(mask)[0]:
        hh=tuple(int(v) if v!=6 else -1 for v in cube[i]); wt=int(cw[i]); D.append((hh,wt,u**wt))
    return D
def stats_D(D):
    leaves=[(dd,w,wt) for dd,wt,w in D]; z=sum(w for dd,w,wt in leaves); q=[w/z for dd,w,wt in leaves]
    E=sum(qi*wt for qi,(dd,w,wt) in zip(q,leaves)); target=E*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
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
    return {"D":len(D),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull,"EC":EC}
cache={}; eval_count=0
def evalK(K):
    global eval_count
    K=rref(K); key=tuple(tuple(r) for r in K)
    if key in cache: return cache[key]
    eval_count+=1; D=D_from_K(K); st=stats_D(D); st["K"]=[list(r) for r in K]; st["rank"]=len(K); cache[key]=st; return st
def eval_order(baseD,order):
    D=[(tuple(dd[order[j]] for j in range(12)),wt,w) for dd,wt,w in baseD]
    st=stats_D(D); st["order"]=[int(x) for x in order]; return st
# witnesses
A=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
B=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
D171=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
seeds={"A":A,"B":B,"D171":D171}
outs={}; baseDs={}
for nm,K in seeds.items():
    K=rref(K); st=evalK(K); baseDs[nm]=D_from_K(K); outs[nm]={"K":K,"stats":st}
    print("seed",nm,"D",st["D"],"rank",st["rank"],"hitting",hitting_fast(K),"R2",st["R2"],"Rphi",st["R_phi"],"RJ",st["R_J"],"time",time.time()-t0,flush=True)
# per seed all66 swaps + hillclimb Rphi (swap) + SA swaps; plus edit all288 & edit hillclimb for A,B
out={"seeds":{},"all_swaps":{},"swap_hillclimb":{},"swap_sa":{},"edits":{},"edit_hillclimb":{},"combined_sa":{},"summary":{}}
for nm in seeds:
    K=seeds[nm]; baseD=baseDs[nm]; swaps=[]
    for i in range(12):
        for j in range(i+1,12):
            o=list(range(12)); o[i],o[j]=o[j],o[i]; st=eval_order(baseD,o); swaps.append({"swap":[i,j],"order":o,"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"D":st["D"]})
    bs=min(swaps,key=lambda z:z["R_phi"]); out["all_swaps"][nm]={"count":66,"best_Rphi":bs,"min_R2":min(swaps,key=lambda z:z["R2"])}
    print("swaps",nm,"bestRphi",bs["R_phi"],bs["swap"],"time",time.time()-t0,flush=True)
    # hillclimb swaps for Rphi
    cur=list(range(12)); st=eval_order(baseD,cur); curve=[st["R_phi"]]
    for it in range(10):
        best=None; bestv=st["R_phi"]; besto=None
        for i in range(12):
            for j in range(i+1,12):
                o=cur[:]; o[i],o[j]=o[j],o[i]; s=eval_order(baseD,o)
                if s["R_phi"]<bestv-1e-12: bestv=s["R_phi"]; best=o; besto=s
        if best is None: break
        cur=best; st=besto; curve.append(st["R_phi"])
    out["swap_hillclimb"][nm]={"steps":len(curve)-1,"order":cur,"best":{"order":cur,"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"D":st["D"]},"curve":curve}
    print("swap HC",nm,"steps",len(curve)-1,"best",st["R_phi"],cur,"time",time.time()-t0,flush=True)
    # SA swaps
    rng=np.random.default_rng(4747+len(nm)); cur=list(rng.permutation(12)); st=eval_order(baseD,list(cur)); best=st; T=0.03
    for step in range(150):
        o=cur[:]; i,j=rng.integers(12,size=2)
        if i==j: continue
        o[i],o[j]=o[j],o[i]; s=eval_order(baseD,list(o)); delta=s["R_phi"]-st["R_phi"]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)): cur=list(o); st=s
        if s["R_phi"]<best["R_phi"]: best=s
        T*=0.985
    out["swap_sa"][nm]={"best":best}; print("swap SA",nm,"best",best["R_phi"],"R2",best["R2"],"time",time.time()-t0,flush=True)
# edits for A,B: all288 + greedy hillclimb
for nm in ("A","B"):
    K=seeds[nm]; edits=[]; hits=0
    for r in range(4):
        for j in range(12):
            old=K[r][j]
            for v in range(7):
                if v==old: continue
                K2=[row[:] for row in K]; K2[r][j]=v
                if rank_mod(K2)<4 or not hitting_fast(K2): continue
                hits+=1; st=evalK(K2); edits.append({"edit":[r,j,v],"D":st["D"],"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"K":st["K"]})
    ne=min(edits,key=lambda z:z["R_phi"]) if edits else None
    out["edits"][nm]={"hitting_edits":hits,"min_Rphi":ne}
    print("edits",nm,"hits",hits,"bestRphi",ne["R_phi"] if ne else None,"time",time.time()-t0,flush=True)
    # greedy edit hillclimb Rphi
    cur=K; st=evalK(cur); curve=[st["R_phi"]]
    for it in range(4):
        best=None; bestv=st["R_phi"]; bests=None
        for r in range(4):
            for j in range(12):
                old=cur[r][j]
                for v in range(7):
                    if v==old: continue
                    K2=[row[:] for row in cur]; K2[r][j]=v
                    if rank_mod(K2)<4 or not hitting_fast(K2): continue
                    s=evalK(K2)
                    if s["R_phi"]<bestv-1e-12: bestv=s["R_phi"]; best=K2; bests=s
        if best is None: break
        cur=best; st=bests; curve.append(st["R_phi"])
    out["edit_hillclimb"][nm]={"steps":len(curve)-1,"curve":curve,"best":{"K":st["K"],"D":st["D"],"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"]}}
    print("edit HC",nm,"steps",len(curve)-1,"best",st["R_phi"],"time",time.time()-t0,flush=True)
# combined SA edits+swaps around A and B (Rphi), 150 steps
for nm in ("A","B"):
    K=seeds[nm]; cur=rref(K); st=evalK(cur); best=st; rng=np.random.default_rng(4848+ord(nm[0])); T=0.03
    for step in range(120):
        if rng.random()<0.45:
            K2=[row[:] for row in cur]; i,j=rng.integers(12,size=2)
            if i==j: continue
            for r in range(4): K2[r][i],K2[r][j]=K2[r][j],K2[r][i]
        else:
            K2=[row[:] for row in cur]; r=int(rng.integers(4)); j=int(rng.integers(12)); v=(cur[r][j]+int(rng.integers(1,7)))%7; K2[r][j]=v
        if rank_mod(K2)<4 or not hitting_fast(K2): continue
        s=evalK(K2); delta=s["R_phi"]-st["R_phi"]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)): cur=K2; st=s
        if s["R_phi"]<best["R_phi"]: best=s
        T*=0.985
    out["combined_sa"][nm]={"best":best}; print("combined SA",nm,"bestRphi",best["R_phi"],"R2",best["R2"],"time",time.time()-t0,flush=True)
# final best Rphi across all structures
allcand=[]
for nm in ("A","B","D171"):
    allcand.append({"src":nm,"R_phi":out["swap_hillclimb"][nm]["best"]["R_phi"],**out["swap_hillclimb"][nm]["best"]})
    allcand.append({"src":nm+"_swapSA","R_phi":out["swap_sa"][nm]["best"]["R_phi"],"R2":out["swap_sa"][nm]["best"]["R2"],"order":out["swap_sa"][nm]["best"]["order"]})
for nm in ("A","B"):
    allcand.append({"src":nm+"_editHC","R_phi":out["edit_hillclimb"][nm]["best"]["R_phi"],**out["edit_hillclimb"][nm]["best"]})
    allcand.append({"src":nm+"_combinedSA","R_phi":out["combined_sa"][nm]["best"]["R_phi"],"R2":out["combined_sa"][nm]["best"]["R2"],"K":out["combined_sa"][nm]["best"]["K"],"D":out["combined_sa"][nm]["best"]["D"]})
bestall=min(allcand,key=lambda z:z["R_phi"])
out["summary"]={"eval_count":eval_count,"unique_subspaces":len(cache),"best_Rphi":bestall,"min_Rphi_all":bestall["R_phi"],"best_R2_among":min(allcand,key=lambda z:z.get("R2",1e9)).get("R2"),"below_n9_Rphi":bestall["R_phi"]<0.429682791149131-1e-12,"any_Rphi_le_0":any(z["R_phi"]<=0 for z in allcand),"elapsed":time.time()-t0}
# reduce output size: don't include all edits lists? include best only; outputs already small except edits not stored all in out? out["edits"][nm] only best; good
(OUT/"01_rphi_search.json").write_text(json.dumps(out,indent=2,default=lambda o:int(o) if isinstance(o,np.integer) else float(o)))
print("SUMMARY",out["summary"],flush=True)
