"""Phase 28: search 3D hitting K<=F7^9 via column cover; evaluate uniform K^perp R2/Rphi."""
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
# domain nonzero vectors and column masks
xlist=[x for x in itertools.product(range(7),repeat=3) if x!=(0,0,0)]
full=(1<<len(xlist))-1
masks={}
for c in itertools.product(range(7),repeat=3):
    if c==(0,0,0): continue
    m=0
    for i,x in enumerate(xlist):
        if (x[0]*c[0]+x[1]*c[1]+x[2]*c[2])%7 in (3,4): m|=1<<i
    masks[c]=m
cols_list=list(masks.keys())
# hcube vectors in {-1,0,1}^9 mod7 and weights
hcube=[]
for h in itertools.product((-1,0,1),repeat=9):
    hcube.append(tuple(x%7 for x in h)); wt=sum(1 for x in h if x!=0)
hcube_arr=np.array(hcube,dtype=np.int16); wts=np.array([sum(1 for x in h if x!=0) for h in itertools.product((-1,0,1),repeat=9)],dtype=np.int8)
def rank3(cols):
    M=np.array(cols,dtype=int)%7; # 9x3
    return np.linalg.matrix_rank(M % 7)==3 if False else (np.linalg.matrix_rank(M.astype(float))==3)
def stats(cols):
    C=np.array(cols,dtype=np.int16)%7  # 9x3
    zero=np.all((hcube_arr@C)%7==0,axis=1)
    Hc=[(tuple(int(v) if v!=6 else -1 for v in hcube_arr[i]),int(wts[i])) for i in np.where(zero)[0]]
    weights=[u**wt for h,wt in Hc]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,Hc)); Lam=E/9; target=9*Lam*ln(1/u)
    Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
    def rec(i,indices,prob):
        if i==9: return
        groups={}
        for j in indices: groups.setdefault(Hc[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        C=sum((w/tot)**2 for w in ws.values())
        EC[i]+=prob*C; Elog[i]+=prob*(-ln(C)); Ephi[i]+=prob*phi(C)
        if i<8:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(Hc))),1.0)
    RJ=float(-sum(ln(x) for x in EC)-target); R2=float(sum(Elog)-target); Rphi=float(sum(Ephi)-target)
    return {"Hcube_size":len(Hc),"wt_counts":{str(w):sum(1 for h,wt in Hc if wt==w) for w in sorted(set(wt for h,wt in Hc))},
            "E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":RJ,"R2":R2,"R_phi":Rphi,"EC":EC,
            "actual_H_minus_L":ln(7**6)-9*ln(theta)}
rng=np.random.default_rng(2828); out={"u1":u,"theta":theta,"planes":[],"summary":{}}
seen=set()
def add_cols(cols,tag):
    key=tuple(sorted(tuple(int(x) for x in c) for c in cols))
    if key in seen: return None
    if len(cols)!=9 or not rank3(cols:=[tuple(c) for c in cols]): return None
    # check hitting via OR masks
    cov=0
    for c in cols: cov|=masks.get(tuple(c),0)
    if cov!=full: return None
    seen.add(key); st=stats(cols); st.update({"columns":[list(c) for c in cols],"tag":tag}); out["planes"].append(st); return st
# direct sums of three n3 stable lines (sample first/all 512 maybe)
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
t0=time.time()
for i1 in range(8):
    for i2 in range(8):
        for i3 in range(8):
            l1,l2,l3=lines3[i1],lines3[i2],lines3[i3]
            cols=[]
            for j in range(3): cols.append((l1[j],0,0))
            for j in range(3): cols.append((0,l2[j],0))
            for j in range(3): cols.append((0,0,l3[j]))
            add_cols(cols,f"directsum_{i1}_{i2}_{i3}")
print("after direct sums",len(out["planes"]),"time",time.time()-t0,flush=True)
# random greedy covers
attempt=0
while len(out["planes"])<64+5000 and attempt<20000:
    attempt+=1
    uncovered=full; chosen=[]; ok=True
    while uncovered:
        gains=[( (m & uncovered).bit_count(), c) for c,m in masks.items() if (m & uncovered)]
        if not gains: ok=False; break
        maxg=max(g for g,c in gains); top=[c for g,c in gains if g>=maxg- max(1,maxg//6)]
        c=top[int(rng.integers(len(top)))]; chosen.append(c); uncovered &= ~masks[c]
        if len(chosen)>9: ok=False; break
    if not ok: continue
    while len(chosen)<9:
        chosen.append(cols_list[int(rng.integers(len(cols_list)))])
    # ensure spanning: if rank<3 replace/add random columns while keeping hitting (superset keeps hitting)
    tries=0
    while not rank3([tuple(c) for c in chosen]) and tries<100:
        chosen[-1]=cols_list[int(rng.integers(len(cols_list)))]; tries+=1
    add_cols(chosen,f"greedy_{attempt}")
print("after greedy",len(out["planes"]),"attempts",attempt,"time",time.time()-t0,flush=True)
rows=out["planes"]
def minrow(k): return min(rows,key=lambda r:r[k])
out["summary"]={"n_planes":len(rows),"greedy_attempts":attempt,
 "min_R2":minrow("R2"),"min_R_phi":minrow("R_phi"),"min_R_J":minrow("R_J"),"min_R_full":minrow("R_full"),
 "any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),
 "any_RJ_le_0":any(r["R_J"]<=0 for r in rows),"any_Rfull_le_0":any(r["R_full"]<=0 for r in rows),
 "R2_negative_examples":[{"columns":r["columns"],"R2":r["R2"],"Rphi":r["R_phi"],"EC":r["EC"]} for r in rows if r["R2"]<=0][:10],
 "Rphi_negative_examples":[{"columns":r["columns"],"Rphi":r["R_phi"],"R2":r["R2"]} for r in rows if r["R_phi"]<=0][:10]}
(OUT/"01_n9_hitting_scan.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY n",len(rows),"minR2",(out["summary"]["min_R2"]["R2"],out["summary"]["min_R2"]["columns"]),"minRphi",(out["summary"]["min_R_phi"]["R_phi"],out["summary"]["min_R_phi"]["columns"]),"anyR2<=0",out["summary"]["any_R2_le_0"],"anyRphi<=0",out["summary"]["any_Rphi_le_0"],"time",time.time()-t0,flush=True)
