"""Phase 34: n18 6D hitting K via direct sums/shears; R2/Rphi via MITM 9+9 D-trie."""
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
for h in itertools.product((-1,0,1),repeat=9):
    L.append([x%7 for x in h]); Lw.append(sum(1 for x in h if x!=0))
R=[]; Rw=[]
for h in itertools.product((-1,0,1),repeat=9):
    R.append([x%7 for x in h]); Rw.append(sum(1 for x in h if x!=0))
L=np.array(L,dtype=np.int16); R=np.array(R,dtype=np.int16); Lw=np.array(Lw); Rw=np.array(Rw)
print("built",time.time()-t0,flush=True)
def evalK(cols,tag):
    C=np.array(cols,dtype=np.int16)%7
    ls=(L.astype(np.int32)@C[:9].astype(np.int32))%7
    rs=(R.astype(np.int32)@C[9:].astype(np.int32))%7
    d={}
    for j in range(len(R)):
        key=tuple(rs[j]); d.setdefault(key,[]).append(j)
    Hc=[]
    for i in range(len(L)):
        key=tuple((-ls[i])%7); js=d.get(key)
        if js:
            for j in js: Hc.append((tuple(int(x) if x!=6 else -1 for x in L[i])+tuple(int(x) if x!=6 else -1 for x in R[j]),int(Lw[i]+Rw[j])))
    weights=[u**wt for h,wt in Hc]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,Hc)); Lam=E/18; target=18*Lam*ln(1/u)
    Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*18; Elog=[0.0]*18; Ephi=[0.0]*18
    def rec(i,indices,prob):
        if i==18: return
        groups={}
        for j in indices: groups.setdefault(Hc[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values())
        EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<17:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(Hc))),1.0)
    RJ=float(-sum(ln(x) for x in EC)-target); R2=float(sum(Elog)-target); Rph=float(sum(Ephi)-target)
    return {"columns":[list(map(int,c)) for c in cols],"tag":tag,"Hcube_size":len(Hc),"wt_counts":{str(w):sum(1 for h,wt in Hc if wt==w) for w in sorted(set(wt for h,wt in Hc))},
            "E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":RJ,"R2":R2,"R_phi":Rph,"EC":EC,"actual_H_minus_L":12*ln(7)-18*ln(theta)}
out={"u1":u,"theta":theta,"planes":[],"summary":{}}
def rank6(cols): return np.linalg.matrix_rank(np.array(cols,dtype=float)%7)==6
def build_base(blocks):
    # blocks list (dim, rows) -> columns in F7^sumdim
    n=sum(len(rows[0]) for dm,rows in blocks); offs=[]; off=0
    for dm,rows in blocks: offs.append(off); off+=len(rows[0])
    cols=[]
    for i in range(n):
        vec=[]
        for bi,(dm,rows) in enumerate(blocks):
            o=offs[bi]; Lloc=len(rows[0]); vec += [rows[t][i-o] if o<=i<o+Lloc else 0 for t in range(dm)]
        cols.append(tuple(x%7 for x in vec))
    return cols
# rows
r1=(4,5,0,2,5,1,1,0,0); r2=(5,3,4,5,5,6,6,1,1); r3=(0,0,0,0,0,0,1,2,3); n9=[r1,r2,r3]
lead=[(1,1,2,4,6,4),(5,3,2,1,5,6)]; kstar=[(4,2,1,4,3,0),(4,3,1,1,0,2)]; line=(1,2,3)
bases=[]
bases.append(("n9best_n9best",build_base([(3,n9),(3,n9)])))
for name6,rows6 in [("lead",lead),("kstar",kstar)]:
    bases.append((f"n6{name6}^3",build_base([(2,rows6),(2,rows6),(2,rows6)])))
for a,ra in [("lead",lead),("kstar",kstar)]:
    for b,rb in [("lead",lead),("kstar",kstar)]:
        bases.append((f"n9_n6{a}_line",build_base([(3,n9),(2,ra),(1,[line])])))
        bases.append((f"n6{a}_n6{b}_n6{b}_tri",build_base([(2,ra),(2,rb),(2,rb)])))
# n15/n12 prior columns + line / n6
try:
    p30=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json"
    d15=json.loads(p30.read_text()); p15=next(p for p in d15["planes"] if p["tag"]=="direct_kstar_n9n6")
    cols15=p15["columns"]; bases.append(("n15kstar_n9_n6_line",[tuple(list(c)+[0]) for c in cols15]+[(0,0,0,0,0,x) for x in line]))
except Exception as e: print("n15 base skip",e)
try:
    p29=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json"
    d12=json.loads(p29.read_text()); p12=next(p for p in d12["planes"] if p.get("tag")=="direct_star_star")
    cols12=p12["columns"]
    for nm,rows6 in [("lead",lead),("kstar",kstar)]:
        bases.append((f"n12K*K*_n6{nm}",[tuple(list(c)+[0,0]) for c in cols12]+[(0,0,0,0,a,b) for a,b in [(rows6[0][i],rows6[1][i]) for i in range(6)]]))
except Exception as e: print("n12 base skip",e)
for name,cols in bases:
    if not rank6(cols): print("skip rank",name); continue
    st=evalK(cols,name); out["planes"].append(st); print("base",name,"D",st["Hcube_size"],"R2",st["R2"],"Rphi",st["R_phi"],"time",time.time()-t0,flush=True)
# triangular shears of n9best⊕n9best: add arbitrary F7^3 to first block columns; preserves hitting (last block unchanged hits)
rng=np.random.default_rng(3434)
basecols=bases[0][1]
for t in range(10):
    cols=[]
    for i,c in enumerate(basecols):
        cc=list(c)
        if i<9:
            cc[3:6]=[int(rng.integers(0,7)) for _ in range(3)]
        cols.append(tuple(cc))
    st=evalK(cols,f"shear_n9n9_{t}"); out["planes"].append(st)
print("shear n9n9 done",len(out["planes"]),"time",time.time()-t0,flush=True)
# triangular shears n9⊕n6⊕line: first block by dims3..5; second by dim5
for nm,rows6 in [("lead",lead),("kstar",kstar)]:
    basecols=next(cols for name,cols in bases if name==f"n9_n6{nm}_line")
    for t in range(6):
        cols=[]
        for i,c in enumerate(basecols):
            cc=list(c)
            if i<9: cc[3:6]=[int(rng.integers(0,7)) for _ in range(3)]
            elif i<15: cc[5]=int(rng.integers(0,7))
            cols.append(tuple(cc))
        st=evalK(cols,f"shear_n9_n6{nm}_line_{t}"); out["planes"].append(st)
print("shear n9n6line done",len(out["planes"]),"time",time.time()-t0,flush=True)
# triangular shears n6^3: first block by dims2..5; second by dims4..5
for nm,rows6 in [("lead",lead),("kstar",kstar)]:
    basecols=next(cols for name,cols in bases if name==f"n6{nm}^3")
    for t in range(6):
        cols=[]
        for i,c in enumerate(basecols):
            cc=list(c)
            if i<6: cc[2:6]=[int(rng.integers(0,7)) for _ in range(4)]
            elif i<12: cc[4:6]=[int(rng.integers(0,7)) for _ in range(2)]
            cols.append(tuple(cc))
        st=evalK(cols,f"shear_n6{nm}3_{t}"); out["planes"].append(st)
print("shear n6^3 done",len(out["planes"]),"time",time.time()-t0,flush=True)
rows=out["planes"]
def minrow(k): return min(rows,key=lambda r:r[k])
out["summary"]={"n_planes":len(rows),"min_R2":minrow("R2"),"min_R_phi":minrow("R_phi"),"min_R_J":minrow("R_J"),"min_R_full":minrow("R_full"),
 "any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),
 "Hcube_size_range":[min(r["Hcube_size"] for r in rows),max(r["Hcube_size"] for r in rows)]}
(OUT/"01_n18_hitting_scan.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY n",len(rows),"minR2",(out["summary"]["min_R2"]["R2"],out["summary"]["min_R2"]["tag"]),"minRphi",(out["summary"]["min_R_phi"]["R_phi"],out["summary"]["min_R_phi"]["tag"]),"anyR2<=0",out["summary"]["any_R2_le_0"],"anyRphi<=0",out["summary"]["any_Rphi_le_0"],"time",time.time()-t0,flush=True)
