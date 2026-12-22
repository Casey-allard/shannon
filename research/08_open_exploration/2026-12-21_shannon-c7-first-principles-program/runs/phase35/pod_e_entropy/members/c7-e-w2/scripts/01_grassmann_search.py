"""Phase 35: broad Grassmannian local search/SA over n9 3D hitting subspaces K<=F7^9."""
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
xlist=[x for x in itertools.product(range(7),repeat=3) if x!=(0,0,0)]; nx=len(xlist); full=(1<<nx)-1
masks={}
for c in itertools.product(range(7),repeat=3):
    m=0
    for i,x in enumerate(xlist):
        if (x[0]*c[0]+x[1]*c[1]+x[2]*c[2])%7 in (3,4): m|=1<<i
    masks[c]=m
cols_all=list(masks.keys())
cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=9):
    cube.append(tuple(x%7 for x in h)); cw.append(sum(1 for x in h if x!=0))
cube=np.array(cube,dtype=np.int16); cw=np.array(cw,dtype=np.int8)
def rref(rows):
    R=[[int(x)%7 for x in row] for row in rows if any(int(x)%7 for x in row)]; r=0
    if len(R)>3: R=R[:3]
    for col in range(9):
        pr=None
        for i in range(r,len(R)):
            if R[i][col]%7: pr=i; break
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; inv=pow(R[r][col],-1,7); R[r]=[(x*inv)%7 for x in R[r]]
        for i in range(len(R)):
            if i!=r and R[i][col]%7:
                f=R[i][col]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(9)]
        r+=1
        if r==len(R): break
    if r!=3: return None
    return tuple(tuple(row) for row in R[:3])
def cols_from_rows(rows): return [tuple(rows[t][i] for t in range(3)) for i in range(9)]
def hitting_rows(rows):
    m=0
    for c in cols_from_rows(rows): m|=masks.get(tuple(c),0)
    return m==full
cache={}; eval_count=0
def evalK(rows,tag):
    global eval_count
    key=rows
    if key in cache: return cache[key]
    eval_count+=1
    cols=cols_from_rows(rows); C=np.array(cols,dtype=np.int16)%7
    prod=(cube.astype(np.int32)@C.astype(np.int32))%7; mask=np.all(prod==0,axis=1)
    H=[(tuple(int(v) if v!=6 else -1 for v in cube[i]),int(cw[i])) for i in np.where(mask)[0]]
    weights=[u**wt for h,wt in H]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,H)); Lam=E/9; target=9*Lam*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
    def rec(i,indices,prob):
        if i==9: return
        groups={}
        for j in indices: groups.setdefault(H[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<8:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(H))),1.0)
    st={"tag":tag,"rows":[list(r) for r in rows],"columns":[list(map(int,c)) for c in cols],"D_size":len(H),"E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":float(-sum(ln(x) for x in EC)-target),"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"EC":EC}
    cache[key]=st; return st
# seeds
seed1=rref([(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)])
seed2=rref([(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3)])
assert seed1 and seed2 and hitting_rows(seed1) and hitting_rows(seed2)
rng=np.random.default_rng(3535)
def greedy_seed():
    uncovered=full; chosen=[]
    while uncovered:
        gains=[((m&uncovered).bit_count(),c) for c,m in masks.items() if (m&uncovered)]
        mg=max(g for g,c in gains); top=[c for g,c in gains if g>=mg-max(1,mg//6)]
        c=top[int(rng.integers(len(top)))]; chosen.append(c); uncovered&=~masks[c]
        if len(chosen)>9: return None
    while len(chosen)<9: chosen.append(cols_all[int(rng.integers(len(cols_all)))])
    rows=[]
    for t in range(3): rows.append(tuple(c[t] for c in chosen))
    # rows are columns transposed? columns c_i=(row0_i,row1_i,row2_i); rows from chosen columns correct
    rr=rref(rows)
    if rr and hitting_rows(rr): return rr
    return None
seeds=[("n9best",seed1),("n9Rphimin",seed2)]
tries=0
while len(seeds)<1+1+20 and tries<500:
    tries+=1; s=greedy_seed()
    if s: seeds.append((f"greedy_seed_{len(seeds)}",s))
print("seeds",len(seeds),"tries",tries,"time",time.time(),flush=True)
# baseline eval & best tracking
best={"R2":(1e9,None,None),"R_phi":(1e9,None,None),"R_J":(1e9,None,None),"R_full":(1e9,None,None)}
allbest={}
def note(st):
    for k in best:
        if st[k]<best[k][0]: best[k]=(st[k],st["rows"],st["tag"])
    for k,v in st.items():
        if isinstance(v,bool): continue
base_evals=[]
for nm,rw in seeds:
    st=evalK(rw,nm); base_evals.append(st); note(st)
print("baseline best R2",best["R2"][0],best["R2"][2],"Rphi",best["R_phi"][0],best["R_phi"][2],"time",time.time(),flush=True)
# neighbor functions
def single_entry_neighbors(rows):
    out=[]; piv=[next((r for r in range(3) if rows[r][c]%7),None) for c in range(9)]
    # pivot columns are where column is unit; free entries: for each row,col not pivot col? Just edit any nonzero/free entries avoiding breaking RREF; edit row t col j where col not pivot[t]
    pivcols=[]
    for c in range(9):
        if sum(1 for i in range(3) if rows[i][c]%7)==1 and all(rows[i][c]%7 in (0,1) for i in range(3)):
            pivcols.append(c)
    for t in range(3):
        for j in range(9):
            if j in pivcols: continue
            for delta in (1,-1,2,-2):
                R=[list(r) for r in rows]; R[t][j]=(R[t][j]+delta)%7
                rr=tuple(tuple(x%7 for x in r) for r in R)
                out.append(rr)
    return out
def pivot_swap_neighbors(rows):
    pivotcols=[c for c in range(9) if sum(1 for i in range(3) if rows[i][c]%7)==1 and all(rows[i][c]%7 in (0,1) for i in range(3))]
    out=[]
    for p in pivotcols:
        for f in range(9):
            if f in pivotcols: continue
            R=[list(r) for r in rows]
            for r in R: r[p],r[f]=r[f],r[p]
            rr=rref(R)
            if rr: out.append(rr)
    return out
def perm_neighbor(rows):
    p=list(rng.permutation(9))
    R=[[r[j] for j in p] for r in rows]; return rref(R)
def gen_replace_neighbor(rows):
    R=[list(r) for r in rows]; t=int(rng.integers(3)); R[t]=[int(x) for x in rng.integers(0,7,size=9)]
    return rref(R)
def shear_neighbor(rows):
    # ambient coordinate shear on state coords? use column functional linear transform: add lambda*c_j to c_i for random i,j (column operation on columns) -> row transformation may not preserve hitting but test
    R=[list(r) for r in rows]; i=int(rng.integers(9)); j=int(rng.integers(9)); lam=int(rng.integers(1,7))
    if i==j: return None
    for r in R: r[i]=(r[i]+lam*r[j])%7
    return rref(R)
def feasible_neighbors(rows,include_perms=10,include_gen=30,include_shear=10):
    cands=[]; seen=set()
    def add(rr):
        if rr is None or rr in seen: return
        seen.add(rr)
        if hitting_rows(rr): cands.append(rr)
    for rr in single_entry_neighbors(rows): add(rr)
    for rr in pivot_swap_neighbors(rows): add(rr)
    for _ in range(include_perms): add(perm_neighbor(rows))
    for _ in range(include_gen): add(gen_replace_neighbor(rows))
    for _ in range(include_shear): add(shear_neighbor(rows))
    return cands
def hillclimb(start,name,obj,steps=12):
    cur=start; st=evalK(cur,name); curve=[(0,st[obj])]
    for it in range(steps):
        cands=feasible_neighbors(cur); bestn=None; bestv=st[obj]
        for rr in cands:
            s=evalK(rr,f"hc_{name}_{obj}_it{it}"); note(s)
            if s[obj]<bestv-1e-12: bestv=s[obj]; bestn=rr
        if bestn is None: break
        cur=bestn; st=evalK(cur,f"hc_{name}_{obj}_best{it}"); curve.append((it+1,st[obj]))
    return {"start":name,"objective":obj,"steps":len(curve)-1,"curve":curve,"final_rows":[list(r) for r in cur],"final_R2":st["R2"],"final_R_phi":st["R_phi"],"final_R_J":st["R_J"]}
hc_results=[]
for nm,rw in seeds[:2]:
    for obj in ("R2","R_phi"):
        hc_results.append(hillclimb(rw,f"{nm}_{obj}",obj,steps=8)); print("HC",hc_results[-1]["start"],obj,"steps",hc_results[-1]["steps"],"final",hc_results[-1]["final_R2"],hc_results[-1]["final_R_phi"],"time",time.time(),flush=True)
# simulated annealing / tabu random search from seeds; random neighbor moves
sa_results=[]
def random_neighbor(rows):
    typ=int(rng.integers(4))
    if typ==0:
        # single free entry edit
        ns=single_entry_neighbors(rows); return ns[int(rng.integers(len(ns)))] if ns else None
    if typ==1: return pivot_swap_neighbors(rows)[int(rng.integers(18))] if pivot_swap_neighbors(rows) else None
    if typ==2: return perm_neighbor(rows)
    if typ==3: return gen_replace_neighbor(rows)
    return shear_neighbor(rows)
for nm,rw in seeds[:2]:
    for obj in ("R2","R_phi"):
        cur=rw; st=evalK(cur,nm); bestst=st; T=0.05; curve=[]
        for step in range(160):
            cand=None; tries2=0
            while tries2<20:
                tries2+=1; rr=random_neighbor(cur)
                if rr is not None and hitting_rows(rr): cand=rr; break
            if cand is None: continue
            cs=evalK(cand,f"sa_{nm}_{obj}_{step}"); note(cs)
            delta=cs[obj]-st[obj]
            if delta<0 or rng.random()<math.exp(-min(delta/T,50 if T>0 else 1e9)):
                cur=cand; st=cs
                if cs[obj]<bestst[obj]: bestst=cs
            if cs[obj]<bestst[obj]: bestst=cs
            curve.append(st[obj]); T*=0.99
        sa_results.append({"start":nm,"objective":obj,"steps":160,"best_R2":bestst["R2"],"best_R_phi":bestst["R_phi"],"best_R_J":bestst["R_J"],"best_rows":[list(r) for r in bestst["rows"]],"final_R2":st["R2"],"final_R_phi":st["R_phi"]})
        print("SA",nm,obj,"best",bestst["R2"],bestst["R_phi"],"time",time.time(),flush=True)
out={"u1":u,"theta":theta,"seed_count":len(seeds),"eval_count":eval_count,"baseline_best":{"R2":best["R2"][0],"R2_tag":best["R2"][2],"R_phi":best["R_phi"][0],"R_phi_tag":best["R_phi"][2]},"best_overall":{"R2":best["R2"],"R_phi":best["R_phi"],"R_J":best["R_J"],"R_full":best["R_full"]},
 "hillclimb":hc_results,"sa":sa_results,
 "baseline_evals":[{"tag":s["tag"],"rows":s["rows"],"D_size":s["D_size"],"R2":s["R2"],"R_phi":s["R_phi"],"R_J":s["R_J"],"R_full":s["R_full"]} for s in base_evals],
 "cache":{str(i):st for i,st in enumerate(list(cache.values()))}}
(OUT/"01_grassmann_search.json").write_text(json.dumps(out,indent=2,default=str))
print("FINAL evals",eval_count,"bestR2",best["R2"][0],best["R2"][2],"bestRphi",best["R_phi"][0],best["R_phi"][2],"time",time.time(),flush=True)
