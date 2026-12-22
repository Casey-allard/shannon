"""Phase 36: n21 7D hitting K via direct sums/shears; R2/Rphi via MITM split10+11 D-trie."""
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
L=[]; Lw=[]
for h in itertools.product((-1,0,1),repeat=10):
    L.append([x%7 for x in h]); Lw.append(sum(1 for x in h if x!=0))
R=[]; Rw=[]
for h in itertools.product((-1,0,1),repeat=11):
    R.append([x%7 for x in h]); Rw.append(sum(1 for x in h if x!=0))
L=np.array(L,dtype=np.int16); R=np.array(R,dtype=np.int16); Lw=np.array(Lw); Rw=np.array(Rw)
print("built",time.time()-t0,flush=True)
def evalK(cols,tag):
    C=np.array(cols,dtype=np.int16)%7
    ls=(L.astype(np.int32)@C[:10].astype(np.int32))%7
    rs=(R.astype(np.int32)@C[10:].astype(np.int32))%7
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
    return {"columns":[list(map(int,c)) for c in cols],"tag":tag,"Hcube_size":len(H),"wt_counts":{str(w):sum(1 for h,wt in H if wt==w) for w in sorted(set(wt for h,wt in H))},
            "E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":float(-sum(ln(x) for x in EC)-target),"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"EC":EC,"actual_H_minus_L":14*ln(7)-21*ln(theta)}
out={"u1":u,"theta":theta,"planes":[],"summary":{}}
def build_base(blocks):
    n=sum(len(rows[0]) for dm,rows in blocks); offs=[]; off=0
    for dm,rows in blocks: offs.append(off); off+=len(rows[0])
    cols=[]
    for i in range(n):
        vec=[]
        for bi,(dm,rows) in enumerate(blocks):
            o=offs[bi]; Lloc=len(rows[0]); vec += [rows[t][i-o] if o<=i<o+Lloc else 0 for t in range(dm)]
        cols.append(tuple(x%7 for x in vec))
    return cols
r1=(4,5,0,2,5,1,1,0,0); r2=(5,3,4,5,5,6,6,1,1); r3=(0,0,0,0,0,0,1,2,3); n9=[r1,r2,r3]
rphi=[(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3)]
lead=[(1,1,2,4,6,4),(5,3,2,1,5,6)]; kstar=[(4,2,1,4,3,0),(4,3,1,1,0,2)]; line=(1,2,3)
bases=[]
bases.append(("n9best2_line",build_base([(3,n9),(3,n9),(1,[line])])))
bases.append(("n9rphi2_line",build_base([(3,rphi),(3,rphi),(1,[line])])))
bases.append(("kstar3_line",build_base([(2,kstar),(2,kstar),(2,kstar),(1,[line])])))
bases.append(("n6lead3_line",build_base([(2,lead),(2,lead),(2,lead),(1,[line])])))
bases.append(("n9_n6kstar2",build_base([(3,n9),(2,kstar),(2,kstar)])))
bases.append(("n9_n6lead2",build_base([(3,n9),(2,lead),(2,lead)])))
r2min=[(2,5,5,1,0,4),(4,1,5,5,6,1)]
bases.append(("n9_n6R2min2",build_base([(3,n9),(2,r2min),(2,r2min)])))
bases.append(("n9rphi_n6kstar2",build_base([(3,rphi),(2,kstar),(2,kstar)])))
# n12 K*K* + n9 best from phase29 cols
try:
    p29=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json"
    d12=json.loads(p29.read_text()); p12=next(p for p in d12["planes"] if p.get("tag")=="direct_star_star")
    cols12=p12["columns"]
    cols=[tuple(list(c)+[0,0,0]) for c in cols12]+[(0,0,0,0,a,b,0) for a,b in [(n9[0][i],n9[1][i]) for i in range(9)]]
    # make 21 columns: first12 padded 3 zeros, last9 have last3 dims = row values
    cols=[tuple(list(c)+[0,0,0]) for c in cols12]+[(0,0,0,0,a,b,c) for a,b,c in [(n9[0][i],n9[1][i],n9[2][i]) for i in range(9)]]
    bases.append(("n12KstarKstar_n9best",cols))
except Exception as e: print("n12 base skip",e)
for name,cols in bases:
    if len(cols)!=21 or any(len(c)!=7 for c in cols): print("skip shape",name,len(cols)); continue
    st=evalK(cols,name); out["planes"].append(st); print("base",name,"D",st["Hcube_size"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
# triangular shears n9best^2 + line: block1 cols0..8 mixed dims3..6; block2 cols9..17 mixed dim6
rng=np.random.default_rng(3636)
for t in range(5):
    basecols=bases[0][1]; cols=[]
    for i,c in enumerate(basecols):
        cc=list(c)
        if i<9: cc[3:7]=[int(rng.integers(0,7)) for _ in range(4)]
        elif i<18: cc[6]=int(rng.integers(0,7))
        cols.append(tuple(cc))
    st=evalK(cols,f"shear_n9best2_line_{t}"); out["planes"].append(st); print("shear",t,"D",st["Hcube_size"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
# triangular shears kstar^3+line: block1 dims2..6, block2 dims4..6, block3 dim6
for t in range(4):
    basecols=bases[2][1]; cols=[]
    for i,c in enumerate(basecols):
        cc=list(c)
        if i<6: cc[2:7]=[int(rng.integers(0,7)) for _ in range(5)]
        elif i<12: cc[4:7]=[int(rng.integers(0,7)) for _ in range(3)]
        elif i<18: cc[6]=int(rng.integers(0,7))
        cols.append(tuple(cc))
    st=evalK(cols,f"shear_kstar3_line_{t}"); out["planes"].append(st); print("shear kstar",t,"D",st["Hcube_size"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
rows=out["planes"]
def minrow(k): return min(rows,key=lambda r:r[k])
out["summary"]={"n_planes":len(rows),"min_R2":minrow("R2"),"min_R_phi":minrow("R_phi"),"min_R_J":minrow("R_J"),"min_R_full":minrow("R_full"),"any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),"Hcube_size_range":[min(r["Hcube_size"] for r in rows),max(r["Hcube_size"] for r in rows)]}
(OUT/"01_n21_hitting_scan.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY n",len(rows),"minR2",(out["summary"]["min_R2"]["R2"],out["summary"]["min_R2"]["tag"]),"minRphi",(out["summary"]["min_R_phi"]["R_phi"],out["summary"]["min_R_phi"]["tag"]),"anyR2<=0",out["summary"]["any_R2_le_0"],"anyRphi<=0",out["summary"]["any_Rphi_le_0"],"time",time.time()-t0,flush=True)
