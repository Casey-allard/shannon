"""Phase 27: n6 2D hitting-plane crystals K <= F7^6, uniform p on K^perp;
verify lead K and random scan for negative R_full / J/R2/Rphi."""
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
            if a>0: H-=m-k if False else 0
            if a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    phi_cache[key]=best; return best
def mod7(x): return x%7
def rref_canonical(vs):
    rows=[list(map(lambda x:x%7,v)) for v in vs]; r=0; piv=[]
    for col in range(6):
        pr=None
        for i in range(r,len(rows)):
            if rows[i][col]%7!=0: pr=i; break
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]; inv=pow(rows[r][col],-1,7); rows[r]=[(x*inv)%7 for x in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][col]%7!=0:
                fac=rows[i][col]%7; rows[i]=[(rows[i][j]-fac*rows[r][j])%7 for j in range(6)]
        piv.append(col); r+=1
        if r==len(rows): break
    return tuple(tuple(row) for row in rows[:r])
def hitting(v1,v2):
    for a in range(7):
        for b in range(7):
            if a==0 and b==0: continue
            vec=tuple((a*v1[i]+b*v2[i])%7 for i in range(6))
            if not any(x in (3,4) for x in vec): return False
    return True
HCUBE=[]
for h in itertools.product((-1,0,1),repeat=6):
    HCUBE.append((tuple(x%7 for x in h),sum(1 for x in h if x!=0)))
def stats(v1,v2):
    H=[]
    for h,wt in HCUBE:
        if sum(v1[i]*h[i] for i in range(6))%7==0 and sum(v2[i]*h[i] for i in range(6))%7==0:
            H.append((tuple((-1 if x==6 else x) for x in h),wt))
    # row weights raw u^wt
    weights=[u**wt for h,wt in H]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,H)); Lam=E/6; target=6*Lam*ln(1/u)
    Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    # sequential prefix recursion over H weights for EC,Elog,Ephi; average over h-distribution q
    EC=[0.0]*6; Elog=[0.0]*6; Ephi=[0.0]*6
    def rec(i,prefix,prob,indices):
        # indices indices in H matching prefix; prob=sum q in indices
        if i==6: return
        groups={}
        for idx in indices:
            h,_=H[idx]
            a=h[i]%7; groups.setdefault(a,[]).append(idx)
        tot=sum(q[j] for idx in groups.values() for j in idx)
        if tot<=0: return
        Cs=[]; probs=[]
        for a,idxs in groups.items():
            w=sum(q[j] for j in idxs); pr=w/tot; Cs.append(pr*pr); probs.append(pr)
            if i<5: rec(i+1,prefix+(a,),w,idxs)
        C=sum(Cs); Hq=-sum(pr*ln(pr) for pr in probs if pr>0)
        EC[i]+=prob*C; Elog[i]+=prob*(-ln(C)); Ephi[i]+=prob*phi(C)
    rec(0,(),1.0,list(range(len(H))))
    RJ=float(-sum(ln(x) for x in EC)-target); R2=float(sum(Elog)-target); Rphi=float(sum(Ephi)-target)
    return {"Hcube_size":len(H),"wt_counts":{str(w):sum(1 for h,wt in H if wt==w) for w in sorted(set(wt for h,wt in H))},
            "Lambda":Lam,"E_a":E,"target":target,"C_full":Cfull,"R_full":Rfull,
            "R_J":RJ,"R2":R2,"R_phi":Rphi,"EC":EC,"sum_q_minus_1":z if False else None}
# lead K
v1=(1,1,2,4,6,4); v2=(5,3,2,1,5,6)
out={"u1":u,"theta":theta,"lead_K":{"v1":v1,"v2":v2,"hitting":hitting(v1,v2)},"planes":[]}
st=stats(v1,v2); out["lead_K"].update(st); print("lead hitting",hitting(v1,v2),"stats",{k:st[k] for k in ["R_full","R_J","R2","R_phi","C_full","E_a","Lambda","Hcube_size","wt_counts"]},flush=True)
# random scan
rng=np.random.default_rng(2727); seen={}; t0=time.time(); tries=0; hits=0
def add_plane(v1,v2,tag):
    global hits
    key=rref_canonical([v1,v2])
    if key in seen: return False
    if not hitting(v1,v2): return False
    st2=stats(v1,v2); st2.update({"v1":list(v1),"v2":list(v2),"key":key,"tag":tag});
    seen[key]=st2; out["planes"].append(st2); hits+=1; return True
# direct sums of stable 3-block lines (all8x8)
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
for k1 in lines3:
    for k2 in lines3:
        a=tuple(k1)+(0,0,0); b=(0,0,0)+tuple(k2); add_plane(a,b,"direct_sum3")
print("after direct sums",len(out["planes"]),flush=True)
# lead
add_plane(v1,v2,"lead")
# random pairs many tries
Ntries=40000
for t in range(Ntries):
    a=tuple(int(x) for x in rng.integers(0,7,size=6)); b=tuple(int(x) for x in rng.integers(0,7,size=6))
    if a==(0,)*6 or b==(0,)*6: continue
    tries+=1
    # quick check only if pair independent
    add_plane(a,b,f"random_{t}")
print("after random tries",tries,"planes",len(out["planes"]),"time",time.time()-t0,flush=True)
# summary minima
rows=out["planes"]
def minrow(key):
    return min(rows,key=lambda r:r[key])
out["summary"]={"n_planes_found":len(rows),"n_random_tries":tries,
 "min_R_full":minrow("R_full"),"min_R_J":minrow("R_J"),"min_R2":minrow("R2"),"min_R_phi":minrow("R_phi"),
 "any_RJ_le_0":any(r["R_J"]<=0 for r in rows),"any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),
 "n_Rfull_negative":sum(1 for r in rows if r["R_full"]<0),"Rfull_negative_examples":sorted([{"v1":r["v1"],"v2":r["v2"],"R_full":r["R_full"],"R_J":r["R_J"],"R2":r["R2"],"R_phi":r["R_phi"],"Hcube":r["Hcube_size"]} for r in rows if r["R_full"]<0],key=lambda x:x["R_full"])[:10]}
(OUT/"01_scan_hitting_planes.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY count",len(rows),"minRfull",(out["summary"]["min_R_full"]["R_full"],out["summary"]["min_R_full"]["v1"],out["summary"]["min_R_full"]["v2"]),"minRJ",(out["summary"]["min_R_J"]["R_J"],out["summary"]["min_R_J"]["v1"],out["summary"]["min_R_J"]["v2"]),"minR2",(out["summary"]["min_R2"]["R2"],out["summary"]["min_R2"]["v1"],out["summary"]["min_R2"]["v2"]),"minRphi",(out["summary"]["min_R_phi"]["R_phi"],out["summary"]["min_R_phi"]["v1"],out["summary"]["min_R_phi"]["v2"]),"nnegRfull",out["summary"]["n_Rfull_negative"],"anyJ/R2/Rphi<=0",out["summary"]["any_RJ_le_0"],out["summary"]["any_R2_le_0"],out["summary"]["any_Rphi_le_0"],"time",time.time()-t0,flush=True)
