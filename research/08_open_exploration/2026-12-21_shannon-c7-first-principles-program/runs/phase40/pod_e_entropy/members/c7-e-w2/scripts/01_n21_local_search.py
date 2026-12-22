"""Phase40: local Grassmannian search around verified general n21 G=[I7|C14]; MITM D-trie."""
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
t0=time.time()
# bad systematic vectors: coordinates in {0,1,2,5,6}^7, excluding zero
allowed=(0,1,2,5,6)
badx=np.array([x for x in itertools.product(allowed,repeat=7) if any(x)],dtype=np.int16)
nbad=len(badx); full=(1<<nbad)-1
print("badx",badx.shape,"time",time.time()-t0,flush=True)
mcol_cache={}
def colmask(c):
    c=tuple(int(x)%7 for x in c)
    if c in mcol_cache: return mcol_cache[c]
    ca=np.array(c,dtype=np.int16)
    v=(badx@ca)%7
    m=int.from_bytes(np.packbits((v==3)|(v==4),bitorder='little').tobytes(),'little')
    mcol_cache[c]=m; return m
def hitting_C(C):
    m=0
    for j in range(14): m|=colmask(tuple(int(C[r][j]) for r in range(7)))
    return m==full
def rank7(C):
    return np.linalg.matrix_rank(np.array(C,dtype=float)%7)==7
# load G
P=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json"
dG=json.loads(P.read_text()); G=dG.get("G") or dG.get("rows"); G=[[int(x)%7 for x in r] for r in G]
C14=[[G[r][7+j] for j in range(14)] for r in range(7)]
print("G shape",len(G),len(G[0]),"seed hitting",hitting_C(C14),"rank",rank7(C14),"time",time.time()-t0,flush=True)
# MITM arrays
L=[]; Lw=[]
for h in itertools.product((-1,0,1),repeat=10): L.append([x%7 for x in h]); Lw.append(sum(1 for x in h if x!=0))
R=[]; Rw=[]
for h in itertools.product((-1,0,1),repeat=11): R.append([x%7 for x in h]); Rw.append(sum(1 for x in h if x!=0))
L=np.array(L,dtype=np.int16); R=np.array(R,dtype=np.int16); Lw=np.array(Lw); Rw=np.array(Rw)
def cols_from_C(C):
    cols=[tuple(1 if r==j else 0 for r in range(7)) for j in range(7)]
    cols += [tuple(int(C[r][j])%7 for r in range(7)) for j in range(14)]
    return cols
def evalK(C,tag):
    cols=cols_from_C(C); T=np.array(cols,dtype=np.int16)%7
    ls=(L.astype(np.int32)@T[:10].astype(np.int32))%7; rs=(R.astype(np.int32)@T[10:].astype(np.int32))%7
    dd={}
    for j in range(len(R)):
        key=tuple(rs[j]); dd.setdefault(key,[]).append(j)
    H=[]
    for i in range(len(L)):
        key=tuple((-ls[i])%7); js=dd.get(key)
        if js:
            for j in js: H.append((tuple(int(x) if x!=6 else -1 for x in L[i])+tuple(int(x) if x!=6 else -1 for x in R[j]),int(Lw[i]+Rw[j])))
    weights=[u**wt for h,wt in H]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,H)); Lam=E/21; target=21*Lam*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*21; Elog=[0.0]*21; Ephi=[0.0]*21
    def rec(i,indices,prob):
        if i==21: return
        groups={}
        for j in indices: groups.setdefault(H[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<20:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(H))),1.0)
    return {"tag":tag,"C14":[[int(x) for x in row] for row in C],"D":len(H),"E_a":E,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":float(-sum(ln(x) for x in EC)-target),"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"elapsed":time.time()-t0}
out={"u1":u,"theta":theta,"planes":[],"coverage":{},"summary":{}}
seed=evalK(C14,"seed_G"); out["planes"].append(seed); print("seed",seed["D"],seed["R2"],seed["R_phi"],seed["R_J"],seed["R_full"],"time",time.time()-t0,flush=True)
bestR2=(seed["R2"],"seed_G",seed); bestRp=(seed["R_phi"],"seed_G",seed)
# single entry edits +-1,-1 (only +-1 to limit); count feasible; evaluate up to 8 feasible
feas=[]; total=0
for r in range(7):
    for j in range(14):
        for delta in (1,-1):
            total+=1; C=[row[:] for row in C14]; C[r][j]=(C[r][j]+delta)%7
            if rank7(C) and hitting_C(C): feas.append((r,j,delta,C))
print("single edits total",total,"hitting feasible",len(feas),"time",time.time()-t0,flush=True)
# evaluate all feasible if <=12 else spread
sel=feas[:8] if len(feas)>8 else feas
for idx,(r,j,delta,C) in enumerate(sel):
    st=evalK(C,f"edit_r{r}_c{j}_{delta:+d}"); out["planes"].append(st)
    if st["R2"]<bestR2[0]: bestR2=(st["R2"],st["tag"],st)
    if st["R_phi"]<bestRp[0]: bestRp=(st["R_phi"],st["tag"],st)
    print("edit",idx,r,j,delta,"D",st["D"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
# random row/column permutations (coordinate perms of G) -> systematic via RREF (hitting invariant)
rng=np.random.default_rng(4040)
def rref_systematic(rows):
    R=[[int(x)%7 for x in r] for r in rows]; piv=[]; rr=0
    for c in range(21):
        pr=next((i for i in range(rr,7) if R[i][c]%7),None)
        if pr is None: continue
        R[rr],R[pr]=R[pr],R[rr]; iv=pow(R[rr][c],-1,7); R[rr]=[(x*iv)%7 for x in R[rr]]
        for i in range(7):
            if i!=rr and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[rr][j])%7 for j in range(21)]
        piv.append(c); rr+=1
    if rr!=7: return None
    order=piv+[c for c in range(21) if c not in piv]
    R2=[[R[t][order[j]] for j in range(21)] for t in range(7)]
    return [[R2[t][7+j] for j in range(14)] for t in range(7)]
# row permutation of G rows (changes K) + column permutation of21 coords; just column permutations preserve K hitting
for it in range(2):
    perm=list(rng.permutation(21)); Gp=[[G[t][perm[j]] for j in range(21)] for t in range(7)]
    Cnew=rref_systematic(Gp)
    if Cnew is None or not hitting_C(Cnew): print("perm fail"); continue
    st=evalK(Cnew,f"colperm_{it}"); out["planes"].append(st)
    if st["R2"]<bestR2[0]: bestR2=(st["R2"],st["tag"],st)
    if st["R_phi"]<bestRp[0]: bestRp=(st["R_phi"],st["tag"],st)
    print("colperm",it,"D",st["D"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
# generator replacement: replace one row of G with random vector; RREF systematic; hitting check; evaluate up to2 feasible (attempt 30)
found=0; attempts=0
while found<2 and attempts<40:
    attempts+=1; G2=[row[:] for row in G]; t=int(rng.integers(7)); G2[t]=[int(x) for x in rng.integers(0,7,size=21)]
    Cnew=rref_systematic(G2)
    if Cnew is None or not hitting_C(Cnew): continue
    st=evalK(Cnew,f"genreplace_{found}"); out["planes"].append(st); found+=1
    if st["R2"]<bestR2[0]: bestR2=(st["R2"],st["tag"],st)
    if st["R_phi"]<bestRp[0]: bestRp=(st["R_phi"],st["tag"],st)
    print("genreplace",found,"D",st["D"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
out["coverage"]={"single_entry_total":total,"single_entry_hitting":len(feas),"single_entry_evaluated":len(sel),"colperms_evaluated":2,"generator_attempts":attempts,"generator_hitting_evaluated":found,"total_planes":len(out["planes"])}
out["summary"]={"n_planes":len(out["planes"]),"min_R2":bestR2[2]["R2"],"min_R2_tag":bestR2[1],"min_Rphi":bestRp[2]["R_phi"],"min_Rphi_tag":bestRp[1],"any_R2_le_0":any(r["R2"]<=0 for r in out["planes"]),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in out["planes"]),"D_range":[min(r["D"] for r in out["planes"]),max(r["D"] for r in out["planes"])],"below_n9_R2":any(r["R2"]<0.006290758767103277-1e-12 for r in out["planes"]),"below_n9_Rphi":any(r["R_phi"]<0.429682791149131-1e-12 for r in out["planes"])}
(OUT/"01_n21_local_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",{k:v for k,v in out["summary"].items() if k not in ('D_range',)},flush=True)
