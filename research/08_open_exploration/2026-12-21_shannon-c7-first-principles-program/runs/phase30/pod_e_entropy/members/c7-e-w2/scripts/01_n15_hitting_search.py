"""Phase 30: n15 5D hitting K via direct sums/shears/twists; R2/Rphi via meet-in-middle D-trie."""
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
# split 15 = 7 + 8
L=[]; Lw=[]
for h in itertools.product((-1,0,1),repeat=7):
    L.append([x%7 for x in h]); Lw.append(sum(1 for x in h if x!=0))
R=[]; Rw=[]
for h in itertools.product((-1,0,1),repeat=8):
    R.append([x%7 for x in h]); Rw.append(sum(1 for x in h if x!=0))
L=np.array(L,dtype=np.int16); R=np.array(R,dtype=np.int16); Lw=np.array(Lw); Rw=np.array(Rw)
print("L,R",L.shape,R.shape,"time",time.time()-t0,flush=True)
def evalK(cols,tag):
    C=np.array(cols,dtype=np.int16)%7
    ls=(L.astype(np.int32)@C[:7].astype(np.int32))%7
    rs=(R.astype(np.int32)@C[7:].astype(np.int32))%7
    d={}
    for j in range(len(R)):
        key=tuple(rs[j]); d.setdefault(key,[]).append(j)
    Hc=[]
    for i in range(len(L)):
        key=tuple((-ls[i])%7); js=d.get(key)
        if js:
            for j in js: Hc.append((tuple(int(x) if x!=6 else -1 for x in L[i])+tuple(int(x) if x!=6 else -1 for x in R[j]),int(Lw[i]+Rw[j])))
    weights=[u**wt for h,wt in Hc]; z=sum(weights); q=[w/z for w in weights]
    E=sum(qi*wt for qi,(h,wt) in zip(q,Hc)); Lam=E/15; target=15*Lam*ln(1/u)
    Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
    EC=[0.0]*15; Elog=[0.0]*15; Ephi=[0.0]*15
    def rec(i,indices,prob):
        if i==15: return
        groups={}
        for j in indices: groups.setdefault(Hc[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values())
        EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<14:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(Hc))),1.0)
    RJ=float(-sum(ln(x) for x in EC)-target); R2=float(sum(Elog)-target); Rph=float(sum(Ephi)-target)
    return {"columns":[list(map(int,c)) for c in cols],"tag":tag,"Hcube_size":len(Hc),"wt_counts":{str(w):sum(1 for h,wt in Hc if wt==w) for w in sorted(set(wt for h,wt in Hc))},
            "E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_J":RJ,"R2":R2,"R_phi":Rph,"EC":EC,"actual_H_minus_L":10*ln(7)-15*ln(theta)}
out={"u1":u,"theta":theta,"planes":[],"summary":{}}
# block basis rows
lean=[(1,1,2,4,6,4),(5,3,2,1,5,6)]
kstar=[(4,2,1,4,3,0),(4,3,1,1,0,2)]
r1=(4,5,0,2,5,1,1,0,0); r2=(5,3,4,5,5,6,6,1,1); r3=(0,0,0,0,0,0,1,2,3)
n9=[r1,r2,r3]
line=(1,2,3)
def cols_from_blocks(blocks):
    # blocks list of (dim,dim_rows list of tuple vectors)
    cols=[]
    dims=[b[0] for b in blocks]; offsets=[]; off=0
    for dm in dims: offsets.append(off); off+=dm
    ntotal=sum(len(b[1][0]) for b in blocks)
    for i in range(ntotal):
        vec=[]
        for bi,(dm,rows) in enumerate(blocks):
            pos=i-offsets[bi] if False else 0
        # simpler: blocks concatenated coordinates; iterate block-local index
    out=[]
    idx=0
    for dm,rows in blocks:
        for j in range(len(rows[0])):
            vec=[]
            for bj,(dm2,rows2) in enumerate(blocks):
                if bj==bi: pass
            out.append((rows,j,dm))
    # rebuild explicit
    res=[]; start=0
    for bi,(dm,rows) in enumerate(blocks):
        pass
    n=sum(len(rows[0]) for dm,rows in blocks)
    return None
# explicit column builders
def build_base(blocks):
    # blocks list of (dim, rows), coordinate blocks; returns columns tuple length sum lengths
    n=sum(len(rows[0]) for dm,rows in blocks); cols=[]
    for i in range(n):
        vec=[]
        for dm,rows in blocks:
            Lloc=len(rows[0])
            if i<Lloc: vec += [rows[t][i] for t in range(dm)]; 
            else: vec += [0]*dm
        cols.append(tuple(x%7 for x in vec))
        # OOPS i is local for all blocks can't reuse; need offsets
    # redo with offsets
    cols=[]; offs=[]; off=0
    for dm,rows in blocks: offs.append(off); off+=len(rows[0])
    for i in range(n):
        vec=[]
        for bi,(dm,rows) in enumerate(blocks):
            off=offs[bi]; Lloc=len(rows[0])
            vec += [rows[t][i-off] if off<=i<off+Lloc else 0 for t in range(dm)]
        cols.append(tuple(x%7 for x in vec))
    return cols
# bases order n9 first then n6
bases=[]
for n6name,n6 in [("lead",lean),("kstar",kstar)]:
    for order in ["n9n6","n6n9"]:
        blocks=[(3,n9),(2,n6)] if order=="n9n6" else [(2,n6),(3,n9)]
        bases.append((f"direct_{n6name}_{order}",build_base(blocks)))
# K6 + K6 + line direct and twists
for a_name,a_rows in [("lead",lean),("kstar",kstar)]:
    for b_name,b_rows in [("lead",lean),("kstar",kstar)]:
        bases.append((f"direct_{a_name}_{b_name}_line",build_base([(2,a_rows),(2,b_rows),(1,[line])])))
# evaluate bases
for name,cols in bases:
    st=evalK(cols,name); out["planes"].append(st); print("base",name,"R2",st["R2"],"Rphi",st["R_phi"],"D",st["Hcube_size"],"time",time.time()-t0,flush=True)
# shear n9shear(first9) + n6(last6): add arbitrary components in last2 domain dims to first9 columns
rng=np.random.default_rng(3030)
for n6name,n6 in [("lead",lean),("kstar",kstar)]:
    basecols=build_base([(3,n9),(2,n6)])
    for t in range(80):
        cols=[]
        for i,c in enumerate(basecols):
            c=list(c)
            if i<9:
                c[3]=int(rng.integers(0,7)); c[4]=int(rng.integers(0,7))
            cols.append(tuple(c))
        st=evalK(cols,f"shear_n9_{n6name}_{t}"); out["planes"].append(st)
    print("shear n9",n6name,"done planes",len(out["planes"]),"time",time.time()-t0,flush=True)
# shear first n6 block columns by later dims for K6+K6+line
for a_name,a_rows in [("lead",lean),("kstar",kstar)]:
    for b_name,b_rows in [("lead",lean),("kstar",kstar)]:
        basecols=build_base([(2,a_rows),(2,b_rows),(1,[line])])
        for t in range(25):
            cols=[]
            for i,c in enumerate(basecols):
                c=list(c)
                if i<6:
                    c[2]=int(rng.integers(0,7)); c[3]=int(rng.integers(0,7)); c[4]=int(rng.integers(0,7))
                elif i<12:
                    c[4]=int(rng.integers(0,7))
                cols.append(tuple(c))
            st=evalK(cols,f"shear_{a_name}_{b_name}_{t}"); out["planes"].append(st)
        print("shear k6k6line",a_name,b_name,"done planes",len(out["planes"]),"time",time.time()-t0,flush=True)
rows=out["planes"]
def minrow(k): return min(rows,key=lambda r:r[k])
out["summary"]={"n_planes":len(rows),"min_R2":minrow("R2"),"min_R_phi":minrow("R_phi"),"min_R_J":minrow("R_J"),"min_R_full":minrow("R_full"),
 "any_R2_le_0":any(r["R2"]<=0 for r in rows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows),
 "Hcube_size_range":[min(r["Hcube_size"] for r in rows),max(r["Hcube_size"] for r in rows)],
 "R2_negative_examples":[{"columns":r["columns"],"R2":r["R2"],"Rphi":r["R_phi"]} for r in rows if r["R2"]<=0][:5],
 "Rphi_negative_examples":[{"columns":r["columns"],"Rphi":r["R_phi"],"R2":r["R2"]} for r in rows if r["R_phi"]<=0][:5]}
(OUT/"01_n15_hitting_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY n",len(rows),"minR2",(out["summary"]["min_R2"]["R2"],out["summary"]["min_R2"]["tag"]),"minRphi",(out["summary"]["min_R_phi"]["R_phi"],out["summary"]["min_R_phi"]["tag"]),"anyR2<=0",out["summary"]["any_R2_le_0"],"anyRphi<=0",out["summary"]["any_Rphi_le_0"],"time",time.time()-t0,flush=True)
