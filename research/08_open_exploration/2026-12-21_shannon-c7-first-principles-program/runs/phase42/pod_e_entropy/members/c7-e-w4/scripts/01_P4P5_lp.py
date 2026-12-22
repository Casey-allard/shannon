#!/usr/bin/env python3
"""Phase-42: HiGHS random-objective vertices of P4/P5; general p R2/Rphi evaluator."""
import json,math,itertools,time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,kron
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); N=7
Amat=np.zeros((7,7)); Amat[np.arange(7),(np.arange(7)+1)%7]=1; Amat[np.arange(7),(np.arange(7)-1)%7]=1
W1=np.eye(7)+u1*Amat
D1=Amat.copy()  # derivative W wrt s at u1? adjacency entries1
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(2,8):
        mu=1/m; V=C-1/m
        if V<-1e-14: continue
        for k in range(1,m):
            db=math.sqrt(max(0,V)*(m-k)/(k*m)); da=math.sqrt(max(0,V)*k/((m-k)*m)); b=mu+db; a=mu-da
            if a<-1e-9: continue
            a=max(1e-300,a); b=max(1e-300,b); ent=-k*b*math.log(b)-(m-k)*a*math.log(a); best=min(best,ent)
    return best
def apply_tensor(p,n,M):
    x=np.asarray(p,float).reshape((7,)*n)
    for ax in range(n): x=np.moveaxis(np.tensordot(M,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def eval_general(p,n):
    p=np.asarray(p,float); p=p/p.sum(); NV=7**n
    # m
    Wp=apply_tensor(p,n,W1); m=float(p@Wp); target=None
    # E[a]: sum sites D1
    E=0.0
    for site in range(n):
        # build product operator applying D1 at site, W1 elsewhere: sequential tensor with matrices order
        x=p.reshape((7,)*n)
        for ax in range(n):
            M=D1 if ax==site else W1
            x=np.moveaxis(np.tensordot(M,x,axes=([1],[ax])),0,ax)
        E+=float(p@x.ravel())
    E/=m; target=E*math.log(1/u1)
    # offsets D_n in {0,1,6}
    diffs=list(itertools.product((0,1,6),repeat=n)); wts=[u1**sum(1 for t in d if t!=0) for d in diffs]
    # support indices and coordinate tuples
    S=np.where(p>1e-14)[0]; supp_set=set(int(i) for i in S); k=len(S)
    coords=np.zeros((k,n),dtype=np.int16)
    for ii,idx in enumerate(S):
        t=int(idx)
        for j in range(n-1,-1,-1): coords[ii,j]=t%7; t//=7
    Eneg=0.0; Ephi=0.0; EC=[0.0]*n
    # for each x build row over offsets d with y in support
    for xi in range(k):
        xc=coords[xi]; leaves=[]  # (d coords, weight)
        for d,w in zip(diffs,wts):
            yc=tuple((int(xc[j])+d[j])%7 for j in range(n)); code=0
            for v in yc: code=code*7+v
            py=p[code]
            if py>1e-14: leaves.append((d,w*py))
        z=sum(w for d,w in leaves)
        # recursive prefix groups
        def rec(pref, idxs, prob):
            nonlocal Eneg,Ephi
            out={}
            for j in idxs:
                d,w=leaves[j]; out.setdefault(d[len(pref)],[]).append(j)
            ws={a:sum(leaves[j][1] for j in js) for a,js in out.items()}; tot=sum(ws.values()); C=sum((ww/tot)**2 for ww in ws.values())
            if prob>1e-18:
                EC[len(pref)]+=prob*C
                for qq in [prob*C]: pass
                Eneg+=prob*(-math.log(C)); Ephi+=prob*phi(round(C,15))
            if len(pref)+1<n:
                for a,js in out.items():
                    rec(pref+(a,),js,prob*ws[a]/tot)
        # weight distribution normalized by z
        prob0=float(p[int(S[xi])])
        rec((),list(range(len(leaves))),prob0)
    R2=Eneg-target; Rp=Ephi-target; RJ=sum(-math.log(x) for x in EC)-target if all(x>0 for x in EC) else float('nan')
    return {"E":E,"m":m,"target":target,"E_neg":Eneg,"E_phi":Ephi,"R2":R2,"R_phi":Rp,"R_J":RJ,"support_size":k}
def build_R():
    R=W1[:5,:]; # verify rank
    rk=np.linalg.matrix_rank(R); return R, rk
def build_A(n):
    R,rk=build_R(); Rs=csr_matrix(R); A=Rs
    for _ in range(n-1): A=kron(A,Rs,format='csr')
    return A,rk
out={"p4":[],"p5":[],"notes":[]}
for n,nsamples in [(4,6),(5,2)]:
    A,rk=build_A(n); b=(theta**(-n))*np.ones(5**n); t0=time.time(); rng=np.random.default_rng(20270801+n)
    for s in range(nsamples):
        c=rng.normal(size=7**n)
        res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':25})
        p=res.x; rec={"sample":s,"success":bool(res.success),"status":int(res.status),"message":res.message,"time":time.time()-t0,"fun":float(res.fun) if res.fun is not None else None}
        if p is not None:
            resid=float(np.max(np.abs(A@p-b))) if False else float(np.max(np.abs(A.dot(p)-b))); rec.update({"max_resid_Ap_minus_b":resid,"min_p":float(np.min(p)),"support_size":int(np.sum(p>1e-10))})
            try:
                ev=eval_general(p,n); rec.update(ev); print("n",n,"sample",s,"time",round(rec["time"],2),"supp",rec["support_size"],"R2",ev["R2"],"Rphi",ev["R_phi"],flush=True)
            except Exception as e:
                rec["eval_error"]=repr(e); print("evalerr",n,s,e,flush=True)
        else: print("no x",n,s,res.status,res.message,flush=True)
        out["p%d"%n].append(rec)
        (OUT/"P4P5_lp.json").write_text(json.dumps(out,indent=2))
print("done")
