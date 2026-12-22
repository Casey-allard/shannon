"""Phase 37: assemble n9 crystals; exact 2-crystal mixture evaluator; pair scans; broad checks."""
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
# D9 offsets
D9=[]
for h in itertools.product((-1,0,1),repeat=9):
    wt=sum(1 for x in h if x!=0); D9.append((tuple(h),u**wt,wt))
print("D9",len(D9),flush=True)
def mat_rref(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); n=len(R[0]); piv=[]; rr=0
    for c in range(n):
        pr=None
        for i in range(rr,m):
            if R[i][c]%7: pr=i; break
        if pr is None: continue
        R[rr],R[pr]=R[pr],R[rr]; inv=pow(R[rr][c],-1,7); R[rr]=[(x*inv)%7 for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[rr][j])%7 for j in range(n)]
        piv.append(c); rr+=1
    return R,piv
def rank_mod(rows):
    R,piv=mat_rref(rows); return len(piv)
def nullspace_basis(rows):
    R,piv=mat_rref(rows); free=[c for c in range(9) if c not in piv]; basis=[]
    for f in free:
        v=[0]*9; v[f]=1
        for ri,p in enumerate(piv): v[p]=(-R[ri][f])%7
        basis.append(v)
    return basis
def hitting_rows(rows):
    # every nonzero combo of 3 rows has coord 3/4
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if a==b==c==0: continue
                if not any((a*rows[0][i]+b*rows[1][i]+c*rows[2][i])%7 in (3,4) for i in range(9)): return False
    return True
def transpose_cols_to_rows(cols): return [[cols[i][t] for i in range(9)] for t in range(3)]
def rows_to_cols(rows): return [tuple(rows[t][i] for t in range(3)) for i in range(9)]
# D-trie for a single crystal rows -> D map syndrome -> leaves (d,W,wt)
def build_Dmap(rows):
    byS={}
    for d,w,wt in D9:
        s=tuple(sum(rows[t][i]*d[i] for i in range(9))%7 for t in range(3))
        byS.setdefault(s,[]).append((d,w,wt))
    return byS
def rowstats(leaves):
    # leaves list (d,weight,wt) positive
    z=sum(w for d,w,wt in leaves); q=[w/z for d,w,wt in leaves]
    Ea=sum(qi*wt for qi,(d,w,wt) in zip(q,leaves)); Cfull=sum(qi*qi for qi in q)
    EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
    def rec(i,indices,prob):
        if i==9: return
        groups={}
        for j in indices: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<8:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(leaves))),1.0)
    return EC,Elog,Ephi,Ea,Cfull
# gather crystals
crys={}
n9best=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
n9rphi=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
crys["n9best"]=n9best; crys["n9Rphimin"]=n9rphi
# phase28 planes
p28=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json"
d28=json.loads(p28.read_text()); planes=d28["planes"]
# select some based on tags: min R2 plane, first greedy, plus specific tags if found
sel=[]
for p in planes:
    if p["tag"] in ("greedy_1","greedy_2","greedy_10","greedy_100","greedy_101","greedy_500"): sel.append(p)
for p in planes:
    if len(sel)>=6: break
    if p["tag"] not in [x["tag"] for x in sel]: sel.append(p)
for p in sel[:6]:
    rows=transpose_cols_to_rows(p["columns"])
    if hitting_rows(rows) and rank_mod(rows)==3: crys[f"n9scan_{p['tag']}"]=rows
# phase35 hillclimb/SA best rows
try:
    p35=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase35/pod_e_entropy/members/c7-e-w2/outputs/01_grassmann_search.json"
    d35=json.loads(p35.read_text())
    for h in d35.get("hillclimb",[]):
        rows=h["final_rows"]
        if hitting_rows(rows) and rank_mod(rows)==3: crys[f"p35_{h['start']}_{h['objective']}"]=rows
    for s in d35.get("sa",[]):
        rows=s["best_rows"]
        if hitting_rows(rows) and rank_mod(rows)==3: crys[f"p35sa_{s['start']}_{s['objective']}"]=rows
except Exception as e: print("p35 skip",e)
# dedupe canonical RREF
uniq={}
for nm,rows in crys.items():
    R,piv=mat_rref(rows); key=tuple(tuple(r) for r in R)
    if key not in uniq: uniq[key]=(nm,R)
print("crystals",len(uniq),list(nm for nm,r in uniq.values()),flush=True)
# evaluate vertices with our D/trie
vertex={}; Dmaps={}
for key,(nm,R) in uniq.items():
    R=[list(r) for r in R]; Dmaps[nm]=build_Dmap(R)
    # uniform H row uses D0 leaves
    leaves=Dmaps[nm][(0,0,0)]
    EC,Elog,Ephi,Ea,Cfull=rowstats(leaves); target=Ea*ln(1/u); R2=sum(Elog)-target; Rp=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target; Rf=-ln(Cfull)-target
    vertex[nm]={"rows":R,"D":len(leaves),"R2":R2,"R_phi":Rp,"R_J":RJ,"R_full":Rf,"EC":EC}
    print("vertex",nm,"D",len(leaves),"R2",R2,"Rphi",Rp,flush=True)
# exact pair mixture evaluator for two crystals
def image_basis(nullbasis, K):
    vecs=[]
    for h in nullbasis:
        y=tuple(sum(K[t][i]*h[i] for i in range(9))%7 for t in range(3))
        if any(y): vecs.append(y)
    # find linearly independent
    basis=[]
    for y in vecs:
        if rank_mod([[zz for zz in b] for b in basis]+[list(y)])>len(basis): basis.append(y)
    return basis
def span3(basis):
    ys={(0,0,0)}
    for b in basis:
        ys={tuple((y[t]+a*b[t])%7 for t in range(3)) for y in ys for a in range(7)}
    return ys
def pair_rows_list(Ra,Rb):
    Na=nullspace_basis(Ra); Nb=nullspace_basis(Rb)
    imB=span3(image_basis(Na,Rb)); imA=span3(image_basis(Nb,Ra))
    pairs=set()
    for yb in imB: pairs.add(((0,0,0),yb))
    for ya in imA: pairs.add((ya,(0,0,0)))
    return sorted(pairs)
def pair_eval(A,B,t, pairs, DmA,DmB, cweight):
    # cweight = |Hcommon|/N = 1/|imB|=1/len(imB); compute from number pairs? use passed
    la=1-t; lb=t
    sumEC=[0.0]*9; sumElog=[0.0]*9; sumEphi=[0.0]*9; sumEa=0.0; sumCfull=0.0; totalw=0.0
    for ya,yb in pairs:
        inA=(ya==(0,0,0)); inB=(yb==(0,0,0))
        wx=cweight*(la*inA+lb*inB)
        if wx<=1e-18: continue
        # leaves dict d->weight
        ld={}; wtmap={}
        if la>1e-18:
            for d,w,wt in DmA.get(tuple((-x)%7 for x in ya),[]):
                ld[d]=ld.get(d,0.0)+la*w; wtmap[d]=wt
        if lb>1e-18:
            for d,w,wt in DmB.get(tuple((-x)%7 for x in yb),[]):
                ld[d]=ld.get(d,0.0)+lb*w; wtmap[d]=wt
        if not ld: continue
        leaves=[(d,w,wtmap[d]) for d,w in ld.items() if w>1e-18]
        EC,Elog,Ephi,Ea,Cfull=rowstats(leaves)
        totalw+=wx
        for i in range(9): sumEC[i]+=wx*EC[i]; sumElog[i]+=wx*Elog[i]; sumEphi[i]+=wx*Ephi[i]
        sumEa+=wx*Ea; sumCfull+=wx*Cfull
    # normalize totalw should 1
    EC=[x/totalw for x in sumEC]; Elog=[x/totalw for x in sumElog]; Ephi=[x/totalw for x in sumEphi]; Ea=sumEa/totalw; Cfull=sumCfull/totalw
    target=Ea*ln(1/u); R2=sum(Elog)-target; Rp=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target; Rf=-ln(Cfull)-target
    return {"t":t,"R2":R2,"R_phi":Rp,"R_J":RJ,"R_full":Rf,"Ea":Ea,"EC":EC}
out={"u1":u,"theta":theta,"crystals":vertex,"pair_scans":{},"summary":{}}
# choose pair scans: n9best with n9Rphimin, n9best with a scan crystal, n9Rphimin with scan
names=list(vertex.keys())
pairs_to_scan=[("n9best","n9Rphimin")]
for nm in names:
    if nm not in ("n9best","n9Rphimin"):
        pairs_to_scan.append(("n9best",nm)); break
for nm in names:
    if nm not in ("n9best","n9Rphimin"):
        pairs_to_scan.append(("n9Rphimin",nm)); break
# limit pairs 2 if many; exact pair eval per t potentially 1-2s; scan 7 t grid then 1D optimize
ts=[0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0]
t0=time.time()
for A,B in pairs_to_scan[:2]:
    Ra=np.array(vertex[A]["rows"],dtype=int); Rb=np.array(vertex[B]["rows"],dtype=int)
    Na=nullspace_basis(Ra); Nb=nullspace_basis(Rb); imB=span3(image_basis(Na,Rb)); imA=span3(image_basis(Nb,Ra))
    cweight=1.0/len(imB)
    pairs=pair_rows_list(Ra,Rb)
    print("pair",A,B,"cosets",len(pairs),"imB",len(imB),"time",time.time()-t0,flush=True)
    vals=[]
    for t in ts:
        res=pair_eval(Ra,Rb,t,pairs,Dmaps[A],Dmaps[B],cweight); vals.append(res)
    bestR2=min(vals,key=lambda z:z["R2"]); bestRp=min(vals,key=lambda z:z["R_phi"])
    out["pair_scans"][f"{A}__{B}"]={"A":A,"B":B,"cosets":len(pairs),"cweight":cweight,"grid":vals,"best_grid_R2":bestR2,"best_grid_Rphi":bestRp}
    print("PAIR",A,B,"bestR2",bestR2["R2"],"at t",bestR2["t"],"bestRphi",bestRp["R_phi"],"at",bestRp["t"],"time",time.time()-t0,flush=True)
rows=out["pair_scans"]
allvals=[v for p in rows.values() for v in p["grid"]]
out["summary"]={"n_crystals":len(vertex),"pairs_scanned":list(rows.keys()),"any_pair_R2_le_0":any(v["R2"]<=0 for v in allvals),"any_pair_Rphi_le_0":any(v["R_phi"]<=0 for v in allvals),"min_pair_R2":min(allvals,key=lambda z:z["R2"]) if allvals else None,"min_pair_Rphi":min(allvals,key=lambda z:z["R_phi"]) if allvals else None,"any_below_n9_R2":any(v["R2"]<0.006290758767103277-1e-12 for v in allvals),"any_below_n9_Rphi":any(v["R_phi"]<0.429682791149131-1e-12 for v in allvals)}
(OUT/"01_mix_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",{k:(v if not isinstance(v,dict) else {kk:v.get(kk) for kk in ('R2','R_phi','t')}) for k,v in out["summary"].items() if k not in ('pairs_scanned',)},flush=True)
