"""Phase 29: 4D hitting K<=F7^12: direct sums/shears + greedy column covers; R2/Rphi via D-trie."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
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
# precompute D trie domain: all h in {-1,0,1}^12 (mod7) and weights
t0=time.time()
hcube=np.empty((3**12,12),dtype=np.int16)
wts=np.empty(3**12,dtype=np.int8)
for idx,h in enumerate(itertools.product((-1,0,1),repeat=12)):
    hcube[idx]=[x%7 for x in h]; wts[idx]=sum(1 for x in h if x!=0)
print("built hcube",hcube.shape,"time",time.time()-t0,flush=True)
def rank4(cols):
    M=np.array(cols,dtype=float)%7
    return np.linalg.matrix_rank(M)==4
def stats(cols):
    C=np.array(cols,dtype=np.int16)%7  # 12x4
    prod=(hcube.astype(np.int32)@C.astype(np.int32))%7
    mask=np.all(prod==0,axis=1)
    Hc=[(tuple(int(v) if v!=6 else -1 for v in hcube[i]),int(wts[i])) for i in np.where(mask)[0]]
    weights=[u**wt for h,wt in Hc]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,Hc)); Lam=E/12; target=12*Lam*ln(1/u)
    Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*12; Elog=[0.0]*12; Ephi=[0.0]*12
    def rec(i,indices,prob):
        if i==12: return
        groups={}
        for j in indices: groups.setdefault(Hc[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values())
        EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<11:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(Hc))),1.0)
    RJ=float(-sum(ln(x) for x in EC)-target); R2=float(sum(Elog)-target); Rph=float(sum(Ephi)-target)
    return {"Hcube_size":len(Hc),"wt_counts":{str(w):sum(1 for h,wt in Hc if wt==w) for w in sorted(set(wt for h,wt in Hc))},
            "E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":RJ,"R2":R2,"R_phi":Rph,"EC":EC,
            "actual_H_minus_L":8*ln(7)-12*ln(theta)}
out={"u1":u,"theta":theta,"planes":[],"summary":{}}
seen=set(); t0=time.time()
def add_cols(cols,tag):
    cols=[tuple(int(x)%7 for x in c) for c in cols]
    if len(cols)!=12 or not rank4(cols): return None
    key=tuple(sorted(cols))
    if key in seen: return None
    seen.add(key); st=stats(cols); st.update({"columns":[list(c) for c in cols],"tag":tag}); out["planes"].append(st); return st
# columns helper from rows basis (dim r) or n6 basis
def cols_from_basis(rows,dim):
    # rows list dim vectors in F7^n -> columns c_i=(rows[0][i],...,rows[dim-1][i])
    n=len(rows[0]); return [tuple(rows[t][i] for t in range(dim)) for i in range(n)]
# n6 planes: lead and Kstar basis rows (v1,v2) -> embed into 4D first/last blocks
v_lead=[(1,1,2,4,6,4),(5,3,2,1,5,6)]; v_kstar=[(4,2,1,4,3,0),(4,3,1,1,0,2)]
def n6cols(vs): return [tuple(vs[t][i] for t in range(2)) for i in range(6)]
def directsum6(vsA,vsB):
    ca=n6cols(vsA); cb=n6cols(vsB)
    return [tuple(list(c)+[0,0]) for c in ca]+[tuple([0,0]+list(c)) for c in cb]
for name,vsA,vsB in [("lead_lead",v_lead,v_lead),("star_star",v_kstar,v_kstar),("lead_star",v_lead,v_kstar),("star_lead",v_kstar,v_lead)]:
    add_cols(directsum6(vsA,vsB),f"direct_{name}")
print("direct6",len(out["planes"]),flush=True)
# n9 shear rows + line3
r1=(4,5,0,2,5,1,1,0,0); r2=(5,3,4,5,5,6,6,1,1); r3=(0,0,0,0,0,0,1,2,3)
c9=[(r1[i],r2[i],r3[i]) for i in range(9)]
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
for l in lines3:
    cols=[tuple(list(c)+[0]) for c in c9]+[(0,0,0,x) for x in l]
    add_cols(cols,f"shear9_line_{l}")
print("shear9",len(out["planes"]),flush=True)
# greedy column covers in F7^4
xlist=[x for x in itertools.product(range(7),repeat=4) if x!=(0,0,0,0)]; nx=len(xlist); full=(1<<nx)-1
cols_list=[c for c in itertools.product(range(7),repeat=4) if c!=(0,0,0,0)]
masks={}
for c in cols_list:
    m=0
    for i,x in enumerate(xlist):
        if (x[0]*c[0]+x[1]*c[1]+x[2]*c[2]+x[3]*c[3])%7 in (3,4): m|=1<<i
    masks[c]=m
print("masks built",len(masks),"time",time.time()-t0,flush=True)
rng=np.random.default_rng(2929); attempts=0; targetN=700
while len(out["planes"])<targetN+8+4 and attempts<50000:
    attempts+=1; uncovered=full; chosen=[]
    while uncovered:
        gains=[((m&uncovered).bit_count(),c) for c,m in masks.items() if (m&uncovered)]
        if not gains: chosen=[]; break
        mg=max(g for g,c in gains); top=[c for g,c in gains if g>=mg-max(1,mg//8)]
        c=top[int(rng.integers(len(top)))]; chosen.append(c); uncovered &= ~masks[c]
        if len(chosen)>12: chosen=[]; break
    if not chosen: continue
    while len(chosen)<12: chosen.append(cols_list[int(rng.integers(len(cols_list)))])
    tries=0
    while not rank4([tuple(c) for c in chosen]) and tries<100:
        chosen[-1]=cols_list[int(rng.integers(len(cols_list)))]; tries+=1
    add_cols(chosen,f"greedy_{attempts}")
print("after greedy",len(out["planes"]),"attempts",attempts,"time",time.time()-t0,flush=True)
rows=out["planes"]
def minrow(k): return min(rows,key=lambda r:r[k])
out["summary"]={"n_planes":len(rows),"greedy_attempts":attempts,
 "min_R2":minrow("R2"),"min_R_phi":minrow("R_phi"),"min_R_J":minrow("R_J"),"min_R_full":minrow("R_full"),
 "any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),
 "any_RJ_le_0":any(r["R_J"]<=0 for r in rows),"any_Rfull_le_0":any(r["R_full"]<=0 for r in rows),
 "Hcube_size_range":[min(r["Hcube_size"] for r in rows),max(r["Hcube_size"] for r in rows)],
 "R2_negative_examples":[{"columns":r["columns"],"R2":r["R2"],"Rphi":r["R_phi"]} for r in rows if r["R2"]<=0][:5],
 "Rphi_negative_examples":[{"columns":r["columns"],"Rphi":r["R_phi"],"R2":r["R2"]} for r in rows if r["R_phi"]<=0][:5]}
(OUT/"01_n12_hitting_scan.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY n",len(rows),"minR2",(out["summary"]["min_R2"]["R2"],out["summary"]["min_R2"]["columns"]),"minRphi",(out["summary"]["min_R_phi"]["R_phi"],out["summary"]["min_R_phi"]["columns"]),"anyR2<=0",out["summary"]["any_R2_le_0"],"anyRphi<=0",out["summary"]["any_Rphi_le_0"],"time",time.time()-t0,flush=True)
