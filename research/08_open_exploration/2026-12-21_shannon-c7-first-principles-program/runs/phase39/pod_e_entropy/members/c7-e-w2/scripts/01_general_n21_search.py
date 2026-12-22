"""Phase39: greedy/structure pool cover + 1-swap repair for general 7D hitting K; evaluate n21 R2/Rphi."""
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
t0=time.time(); rng=np.random.default_rng(3940)
xlist=np.array([x for x in itertools.product(range(7),repeat=7) if any(x)],dtype=np.int16); full=(1<<len(xlist))-1
def mask_col(c):
    vals=(xlist@np.array(c,dtype=np.int16))%7
    return int.from_bytes(np.packbits((vals==3)|(vals==4),bitorder='little').tobytes(),'little')
pool=[]; pm={}
for j in range(7):
    for l in (1,2,3):
        c=[0]*7; c[j]=l; c=tuple(c); pool.append(c); pm[c]=mask_col(c)
while len(pool)<350:
    c=tuple(int(x) for x in rng.integers(0,7,size=7))
    if c==(0,)*7 or c in pm: continue
    pool.append(c); pm[c]=mask_col(c)
print("pool",len(pool),"time",time.time()-t0,flush=True)
def rank7(C): return np.linalg.matrix_rank(np.array(C,dtype=float)%7)==7
def find_cover():
    for tri in range(12):
        unc=full; chosen=[]
        for step in range(21):
            gains=[((pm[c]&unc).bit_count(),c) for c in pool if (pm[c]&unc)]
            if not gains: return None,None,None
            mg=max(g for g,c in gains); top=[c for g,c in gains if g>=mg-max(1,mg//100)]
            c=top[int(rng.integers(len(top)))]; chosen.append(c); unc&=~pm[c]
            if not unc: return chosen,tri,0
        # 1-swap repair
        base=unc
        for rep in range(4):
            found=None
            for i in range(21):
                others=0
                for j,c in enumerate(chosen):
                    if j!=i: others|=pm[c]
                for c in pool:
                    if c in chosen: continue
                    if (others|pm[c])==full:
                        found=(i,c); break
                if found: break
            if found:
                i,c=found; chosen[i]=c; unc=0; return chosen,tri,rep+1
            break
        print("try",tri,"residual",base.bit_count(),flush=True)
    return None,None,None
cover,tri,rep=find_cover(); print("cover",cover is not None,"tri",tri,"repair",rep,"time",time.time()-t0,flush=True)
out={"u1":u,"theta":theta,"pool_size":len(pool),"cover":cover,"repaired":rep is not None and rep>0,"residual_info":None,"planes":[],"summary":{}}
if cover is None:
    out["summary"]={"n_general_hitting_found":0,"note":"greedy 21-column cover + 1-swap repair did not achieve full 823542 coverage; no admissible general K evaluated"}
    (OUT/"01_general_n21_search.json").write_text(json.dumps(out,indent=2)); print("NO COVER",flush=True); raise SystemExit
# verify cover/hitting with vectorized full test
M=np.array(cover,dtype=np.int16)%7
vals=(xlist@M.T)%7; hit=np.any((vals==3)|(vals==4),axis=1); print("hitting",bool(hit.all()),"uncovered",int((~hit).sum()),"rank",rank7(cover),flush=True)
# MITM n21
L=[]; Lw=[]
for h in itertools.product((-1,0,1),repeat=10): L.append([x%7 for x in h]); Lw.append(sum(1 for x in h if x!=0))
R=[]; Rw=[]
for h in itertools.product((-1,0,1),repeat=11): R.append([x%7 for x in h]); Rw.append(sum(1 for x in h if x!=0))
L=np.array(L,dtype=np.int16); R=np.array(R,dtype=np.int16); Lw=np.array(Lw); Rw=np.array(Rw)
def evalK(cols,tag):
    C=np.array([tuple(c) for c in cols],dtype=np.int16)%7
    ls=(L.astype(np.int32)@C[:10].astype(np.int32))%7; rs=(R.astype(np.int32)@C[10:].astype(np.int32))%7
    d={}
    for j in range(len(R)):
        key=tuple(rs[j]); d.setdefault(key,[]).append(j)
    H=[]
    for i in range(len(L)):
        key=tuple((-ls[i])%7); js=d.get(key)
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
    return {"tag":tag,"columns":[list(map(int,c)) for c in cols],"D":len(H),"E_a":E,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":float(-sum(ln(x) for x in EC)-target),"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"elapsed":time.time()-t0,"hitting_uncovered":0}
st=evalK(cover,"greedy_repaired_0"); out["planes"].append(st); print("EVAL",st["D"],st["R2"],st["R_phi"],"time",time.time()-t0,flush=True)
# local moves: column permutation (hitting preserved) + random column replacements (vectorized hit check) limited
bestR2=st; bestRp=st
# random permutations
for it in range(2):
    p=list(rng.permutation(21)); cols=[tuple(cover[i] for i in p) for i in range(21)]  # hmm cover are columns; permuting coordinate positions permutes list
    corr=[cover[int(p[i])] for i in range(21)]
    st=evalK(corr,f"perm_{it}"); out["planes"].append(st); print("perm",it,st["R2"],st["R_phi"],"time",time.time()-t0,flush=True)
# random column replacements from pool, check hitting vectorized
for it in range(20):
    cc=[tuple(c) for c in cover]; j=int(rng.integers(21)); c=pool[int(rng.integers(len(pool)))]; cc[j]=c
    M2=np.array(cc,dtype=np.int16)%7; vv=(xlist@M2.T)%7; hh=np.any((vv==3)|(vv==4),axis=1)
    if hh.all() and rank7(cc):
        st=evalK(cc,f"replace_{it}"); out["planes"].append(st); print("replace",it,"HIT",st["R2"],st["R_phi"],"time",time.time()-t0,flush=True)
        break
rows=out["planes"]; mp=min(rows,key=lambda r:r["R2"]); mq=min(rows,key=lambda r:r["R_phi"])
out["summary"]={"n_general_hitting_found":1,"cover_repaired":bool(rep),"repair_swaps":rep,"D_range":[min(r["D"] for r in rows),max(r["D"] for r in rows)],"min_R2":{"value":mp["R2"],"tag":mp["tag"]},"min_Rphi":{"value":mq["R_phi"],"tag":mq["tag"]},"any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),"below_n9_R2":any(r["R2"]<0.006290758767103277-1e-12 for r in rows),"below_n9_Rphi":any(r["R_phi"]<0.429682791149131-1e-12 for r in rows),"n_planes":len(rows)}
(OUT/"01_general_n21_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",out["summary"],flush=True)
