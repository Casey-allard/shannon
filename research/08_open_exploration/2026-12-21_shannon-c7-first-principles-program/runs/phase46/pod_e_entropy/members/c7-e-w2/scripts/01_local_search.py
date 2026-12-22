"""Phase46: permutation + single-entry edit local search around n12 D171 witness; D-trie R2/Rphi."""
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
# witness rows
K0=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
def rref(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); n=12; r=0
    for c in range(n):
        pr=next((i for i in range(r,m) if R[i][c]%7),None)
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; iv=pow(int(R[r][c]),-1,7); R[r]=[(x*iv)%7 for x in R[r]]
        for i in range(m):
            if i!=r and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(n)]
        r+=1; 
        if r==m: break
    return R[:r]
def rank_mod(rows):
    if not rows: return 0
    return len(rref(rows))
def hitting(K):
    combos=[]; 
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if a==b==c==d==0: continue
                    if any((a*K[0][i]+b*K[1][i]+c*K[2][i]+d*K[3][i])%7 in (3,4) for i in range(12)): continue
                    return False
    return True
cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=12):
    cube.append(tuple(x%7 for x in h)); cw.append(sum(1 for x in h if x!=0))
cube=np.array(cube,dtype=np.int16); cw=np.array(cw,dtype=np.int8)
def D_from_K(K):
    Karr=np.array(K,dtype=np.int16)
    prod=(cube.astype(np.int32)@Karr.T.astype(np.int32))%7; mask=np.all(prod==0,axis=1)
    D=[]
    for i in np.where(mask)[0]:
        hh=tuple(int(v) if v!=6 else -1 for v in cube[i]); wt=int(cw[i]); D.append((hh,wt,u**wt))
    return D
def stats_D(D):
    leaves=[(dd,w,wt) for dd,wt,w in D]
    z=sum(w for dd,w,wt in leaves); q=[w/z for dd,w,wt in leaves]
    E=sum(qi*wt for qi,(dd,w,wt) in zip(q,leaves)); target=12*(E/12)*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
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
cache={}; eval_count=0; hit_count=0; edit_try=0
def evalK(K):
    global eval_count,hit_count
    K=rref(K); key=tuple(tuple(r) for r in K)
    if key in cache: return cache[key]
    eval_count+=1
    D=D_from_K(K); st=stats_D(D); st["K"]=[list(r) for r in K]; st["rank"]=rank_mod(K); cache[key]=st; return st
# base D for swaps
K0r=rref(K0); base=evalK(K0r); print("seed D",base["D"],"R2",base["R2"],"Rphi",base["R_phi"],"RJ",base["R_J"],"time",time.time()-t0,flush=True)
Dbase=D_from_K(K0r)
def eval_order(order):
    # new coordinate j takes old order[j]; D_new[j]=D_old[order[j]]
    D=[(tuple(dd[order[j]] for j in range(12)),wt,w) for dd,wt,w in Dbase]
    st=stats_D(D); st["order"]=[int(x) for x in order]; st["D"]=len(D); return st
# all66 swaps
swaps=[]
for i in range(12):
    for j in range(i+1,12):
        o=list(range(12)); o[i],o[j]=o[j],o[i]; st=eval_order(o); swaps.append({"swap":[i,j],**st})
bestR2=min(swaps,key=lambda z:z["R2"]); bestRp=min(swaps,key=lambda z:z["R_phi"])
print("66 swaps done bestR2",bestR2["R2"],bestR2["swap"],"bestRphi",bestRp["R_phi"],bestRp["swap"],"time",time.time()-t0,flush=True)
# all single-entry edits
edits=[]; hits=0; fails=0; total=0
for r in range(4):
    for j in range(12):
        old=K0r[r][j]
        for v in range(7):
            if v==old: continue
            total+=1; K=[row[:] for row in K0r]; K[r][j]=v
            if rank_mod(K)<4: fails+=1; continue
            if not hitting(K): fails+=1; continue
            hits+=1; st=evalK(K); edits.append({"edit":[r,j,v],"D":st["D"],"R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"K":st["K"]})
print("edits total",total,"hitting",hits,"fails",fails,"evals",eval_count,"time",time.time()-t0,flush=True)
bestER2=min(edits,key=lambda z:z["R2"]) if edits else None; bestERp=min(edits,key=lambda z:z["R_phi"]) if edits else None
print("best edit R2",bestER2["R2"] if bestER2 else None,bestER2["edit"] if bestER2 else None,"best edit Rphi",bestERp["R_phi"] if bestERp else None,bestERp["edit"] if bestERp else None,flush=True)
out={"witness":{"K":K0r,"D":base["D"],"R2":base["R2"],"R_phi":base["R_phi"],"R_J":base["R_J"],"R_full":base["R_full"]},"all_swaps":{"count":66,"min_R2":bestR2,"min_Rphi":bestRp,"all":swaps},"single_edits":{"total":total,"rank4_hitting":hits,"fails":fails,"min_R2":bestER2,"min_Rphi":bestERp,"all":edits},"hillclimb":[],"tabu":[]}
# iterative edit hillclimb for R2 and Rphi (up to 4 steps), candidate all single edits from current
def neighbor_edits(K):
    global edit_try
    res=[]
    for r in range(4):
        for j in range(12):
            old=K[r][j]
            for v in range(7):
                if v==old: continue
                K2=[row[:] for row in K]; K2[r][j]=v
                if rank_mod(K2)<4: continue
                if not hitting(K2): continue
                res.append((K2, (r,j,v)))
    return res
def hillclimb_edits(Kstart,obj,maxsteps=4):
    global eval_count
    cur=Kstart; st=evalK(cur); curve=[(0,st[obj])]; steps=[]
    for it in range(maxsteps):
        best=None; bestv=st[obj]; bestinfo=None
        for K2,info in neighbor_edits(cur):
            s=evalK(K2)
            if s[obj]<bestv-1e-12: bestv=s[obj]; best=K2; bestinfo=info
        if best is None: break
        cur=best; st=evalK(cur); curve.append((it+1,st[obj])); steps.append(bestinfo)
    return {"objective":obj,"steps":len(curve)-1,"curve":curve,"best":st,"edit_path":steps}
for obj in ("R2","R_phi"):
    h=hillclimb_edits(K0r,obj,maxsteps=4); out["hillclimb"].append(h); print("HC edits",obj,"steps",h["steps"],"best",h["best"][obj],"K",h["best"]["K"],"time",time.time()-t0,flush=True)
# tabu/combined random edits+swaps: random walk accept non-worsening sometimes; 80 steps each objective
rng=np.random.default_rng(4646)
for obj in ("R2","R_phi"):
    cur=K0r; st=evalK(cur); bestst=st; T=0.01; seen=set()
    for step in range(80):
        if rng.random()<0.5:
            K2=[row[:] for row in cur]; j=int(rng.integers(12)); p=list(rng.permutation(4)); # swap row? no coordinate permutation columns
            i1,i2=rng.integers(12,size=2)
            if i1!=i2:
                for r in range(4): K2[r][i1],K2[r][i2]=K2[r][i2],K2[r][i1]
            info=("swap",int(i1),int(i2))
        else:
            K2=[row[:] for row in cur]; r=int(rng.integers(4)); j=int(rng.integers(12)); v=int(rng.integers(6)); v=(cur[r][j]+1+v)%7; K2[r][j]=v; info=("edit",r,j,v)
        if rank_mod(K2)<4 or not hitting(K2): continue
        s=evalK(K2); delta=s[obj]-st[obj]
        if delta<0 or rng.random()<math.exp(-delta/max(T,1e-9)): cur=K2; st=s
        if s[obj]<bestst[obj]: bestst=s
        T*=0.97
    out["tabu"].append({"objective":obj,"steps":80,"best":bestst})
    print("SA",obj,"bestR2",bestst["R2"],"bestRphi",bestst["R_phi"],"time",time.time()-t0,flush=True)
allst=list(cache.values())
minr=min(allst,key=lambda s:s["R2"]); minp=min(allst,key=lambda s:s["R_phi"])
out["summary"]={"eval_count":eval_count,"unique_subspaces":len(cache),"min_R2":minr,"min_Rphi":minp,"any_R2_le_0":any(s["R2"]<=0 for s in allst),"any_Rphi_le_0":any(s["R_phi"]<=0 for s in allst),"below_n9_R2":minr["R2"]<0.006290758767103277-1e-12,"below_n9_Rphi":minp["R_phi"]<0.429682791149131-1e-12,"elapsed":time.time()-t0}
(OUT/"01_local_search.json").write_text(json.dumps(out,indent=2,default=lambda o:int(o) if isinstance(o,np.integer) else float(o)))
print("SUMMARY",{k:v for k,v in out["summary"].items() if k not in ("min_R2","min_Rphi")},"bestR2",minr["R2"],"bestRphi",minp["R_phi"],flush=True)
