"""Phase 38: exact M>=3 mixtures of n9 crystals via common intersection cosets."""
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
P37=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json"
d37=json.load(open(P37)); names=list(d37["crystals"]); rowsall=[d37["crystals"][n]["rows"] for n in names]
D9=[]
for h in itertools.product((-1,0,1),repeat=9):
    wt=sum(1 for x in h if x!=0); D9.append((tuple(h),u**wt,wt))
def mat_rref(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); n=len(R[0]); piv=[]; rr=0
    for c in range(n):
        pr=None
        for i in range(rr,m):
            if R[i][c]%7: pr=i; break
        if pr is None: continue
        R[rr],R[pr]=R[pr],R[rr]; inv=pow(int(R[rr][c]),-1,7); R[rr]=[(x*inv)%7 for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[rr][j])%7 for j in range(n)]
        piv.append(c); rr+=1
    return R,piv
def rank_mod(rows):
    R,piv=mat_rref(rows); return len(piv)
def nullspace_basis(rows,nsize=9):
    R,piv=mat_rref(rows); free=[c for c in range(nsize) if c not in piv]; basis=[]
    for f in free:
        v=[0]*nsize; v[f]=1
        for ri,p in enumerate(piv): v[p]=(-R[ri][f])%7
        basis.append(v)
    return basis
def solve_coords(basis,target):
    # solve sum c_t basis[t] = target (vectors length9); basis list len6
    A=[[basis[t][i] for t in range(len(basis))]+[target[i]] for i in range(9)]
    R,piv=mat_rref(A)
    # check consistency
    ncol=len(basis)
    for row in R:
        if all(row[j]%7==0 for j in range(ncol)) and row[ncol]%7: return None
    c=[0]*ncol
    for ri,p in enumerate(piv):
        if p<ncol: c[p]=R[ri][ncol]%7
    return c
def Dmap(rows):
    by={}
    for dd,w,wt in D9:
        s=tuple(sum(rows[t][i]*dd[i] for i in range(9))%7 for t in range(3)); by.setdefault(s,[]).append((dd,w,wt))
    return by
Dmaps=[Dmap(R) for R in rowsall]
def rowstats(leaves):
    z=sum(w for dd,w,wt in leaves); q=[w/z for dd,w,wt in leaves]
    Ea=sum(qi*wt for qi,(dd,w,wt) in zip(q,leaves)); Cfull=sum(qi*qi for qi in q)
    EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
    def rec(i,idxs,prob):
        if i==9: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<8:
            for a,ids in groups.items():
                w=ws[a]
                if w>0: rec(i+1,ids,prob*w/tot)
    rec(0,list(range(len(leaves))),1.0)
    return EC,Elog,Ephi,Ea,Cfull
class Mixture:
    def __init__(self,idxs):
        self.idxs=idxs; self.M=len(idxs); Ks=[rowsall[i] for i in idxs]
        self.Ks=Ks
        Ktot=[r for K in Ks for r in K]; self.r=rank_mod(Ktot); self.L=nullspace_basis(Ktot); self.Lsize=7**(9-self.r)
        # collect cosets y in union
        unionset=set()
        for K in Ks:
            Hb=nullspace_basis(K)  # 6 vectors
            # coords of L basis in Hb
            coords=[]
            for l in self.L:
                c=solve_coords(Hb,l)
                if c is not None: coords.append(c)
            # RREF of coord matrix to find pivot cols
            if coords:
                Cmat=[c[:] for c in coords]; # reduce rows over F7
                # compute RREF pivot columns
                R=[[c[j] for j in range(6)] for c in coords]; rr=0; piv=[]
                for cc in range(6):
                    pr=next((i for i in range(rr,len(R)) if R[i][cc]%7),None)
                    if pr is None: continue
                    R[rr],R[pr]=R[pr],R[rr]; iv=pow(R[rr][cc],-1,7); R[rr]=[(x*iv)%7 for x in R[rr]]
                    for i in range(len(R)):
                        if i!=rr and R[i][cc]%7:
                            f=R[i][cc]%7; R[i]=[(R[i][j]-f*R[rr][j])%7 for j in range(6)]
                    piv.append(cc); rr+=1
            else: piv=[]
            free=[c for c in range(6) if c not in piv]
            # representatives: pivot coords 0, free coords enumerate
            for vals in itertools.product(range(7),repeat=len(free)):
                co=[0]*6
                for j,f in enumerate(free): co[f]=vals[j]
                x=[sum(co[t]*Hb[t][i] for t in range(6))%7 for i in range(9)]
                y=[]
                for K in Ks:
                    y.append(tuple(sum(K[t][i]*x[i] for i in range(9))%7 for t in range(3)))
                unionset.add(tuple(y))
        self.cosets=sorted(unionset); self.cweight=self.Lsize/(7**6)
        print("Mixture",idxs,"r",self.r,"Lsize",self.Lsize,"cosets",len(self.cosets),"cweight",self.cweight,flush=True)
    def eval(self,lam):
        t0=time.time(); M=self.M; Ks=self.Ks
        sumEC=[0.0]*9; sumElog=[0.0]*9; sumEphi=[0.0]*9; sumEa=0.0; sumCfull=0.0; totalw=0.0
        for y in self.cosets:
            mem=[y[k]==(0,0,0) for k in range(M)]
            wx=self.cweight*sum(lam[k] for k in range(M) if mem[k])
            if wx<=1e-18: continue
            ld={}; wtm={}
            for k in range(M):
                if lam[k]<=1e-15: continue
                sy=tuple((-v)%7 for v in y[k])
                for dd,w,wt in Dmaps[self.idxs[k]].get(sy,[]):
                    ld[dd]=ld.get(dd,0.0)+lam[k]*w; wtm[dd]=wt
            if not ld: continue
            leaves=[(dd,w,wtm[dd]) for dd,w in ld.items() if w>1e-18]
            EC,Elog,Ephi,Ea,Cfull=rowstats(leaves)
            totalw+=wx
            for i in range(9): sumEC[i]+=wx*EC[i]; sumElog[i]+=wx*Elog[i]; sumEphi[i]+=wx*Ephi[i]
            sumEa+=wx*Ea; sumCfull+=wx*Cfull
        EC=[x/totalw for x in sumEC]; Elog=[x/totalw for x in sumElog]; Ephi=[x/totalw for x in sumEphi]; Ea=sumEa/totalw; Cfull=sumCfull/totalw
        target=Ea*ln(1/u); return {"weights":[float(x) for x in lam],"R2":sum(Elog)-target,"R_phi":sum(Ephi)-target,"R_J":-sum(ln(x) for x in EC)-target,"R_full":-ln(Cfull)-target,"Ea":Ea,"EC":EC,"elapsed":time.time()-t0}
out={"crystals":names,"mixtures":{},"summary":{},"note":"exact M=3 subset chosen lowest coset count (7057); only a small exact weight set completed"}
t0=time.time()
# verify pair slice using generic evaluator on [0,1], t=.5
mixpair=Mixture([0,1])
r=mixpair.eval([0.5,0.5]); print("PAIR CHECK",r["R2"],r["R_phi"],"expected .9399781556 /1.2565195259","elapsed",r["elapsed"],flush=True)
out["pair_check"]=r
# triple subset [0,1,5]
tri=Mixture([0,1,5]); weights_list=[[1/3,1/3,1/3],[0.5,0.25,0.25],[0.25,0.5,0.25],[0.25,0.25,0.5],[0.6,0.2,0.2],[0.2,0.6,0.2],[0.2,0.2,0.6]]
res=[]
for wv in weights_list:
    r=tri.eval(wv); res.append(r); print("TRI",wv,"R2",r["R2"],"Rphi",r["R_phi"],"elapsed",r["elapsed"],"time",time.time()-t0,flush=True)
out["mixtures"]["triple_0_1_5"]={"indices":[0,1,5],"names":[names[0],names[1],names[5]],"cosets":len(tri.cosets),"evaluations":res,
    "min_R2":min(res,key=lambda z:z["R2"]),"min_Rphi":min(res,key=lambda z:z["R_phi"])}
out["summary"]={"M_ge3_subset":["n9best","n9Rphimin","n9scan_greedy_100"],"cosets":len(tri.cosets),"n_weight_evals":len(res),"any_R2_le_0":any(z["R2"]<=0 for z in res),"any_Rphi_le_0":any(z["R_phi"]<=0 for z in res),
    "min_R2":min(z["R2"] for z in res),"min_Rphi":min(z["R_phi"] for z in res),"below_n9_R2":any(z["R2"]<0.006290758767103277-1e-12 for z in res),"below_n9_Rphi":any(z["R_phi"]<0.429682791149131-1e-12 for z in res)}
(OUT/"01_m3_mix_search.json").write_text(json.dumps(out,indent=2))
print("SUMMARY",out["summary"],"time",time.time()-t0,flush=True)
