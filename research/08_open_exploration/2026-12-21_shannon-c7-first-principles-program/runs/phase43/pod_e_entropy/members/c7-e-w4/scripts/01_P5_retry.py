#!/usr/bin/env python3
"""Phase-43: P5 retry with highs-ipm/highs-ds, corrected evaluator D1=u1*Amat."""
import json,math,itertools,time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,kron
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); N=7
Amat=np.zeros((7,7)); Amat[np.arange(7),(np.arange(7)+1)%7]=1; Amat[np.arange(7),(np.arange(7)-1)%7]=1
W1=np.eye(7)+u1*Amat; D1=u1*Amat  # CORRECT derivative factor u1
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
def applyM(p,n,M):
    x=np.asarray(p,float).reshape((7,)*n)
    for ax in range(n): x=np.moveaxis(np.tensordot(M,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def eval_general(p,n):
    p=np.asarray(p,float); p=p/p.sum(); NV=7**n; n=int(n)
    Wp=applyM(p,n,W1); m=float(p@Wp); E=0.0
    for site in range(n):
        x=p.reshape((7,)*n)
        for ax in range(n):
            M=D1 if ax==site else W1
            x=np.moveaxis(np.tensordot(M,x,axes=([1],[ax])),0,ax)
        E+=float(p@x.ravel())
    E/=m; target=E*math.log(1/u1)
    diffs=list(itertools.product((0,1,6),repeat=n)); wts=[u1**sum(1 for t in d if t!=0) for d in diffs]
    S=np.where(p>1e-14)[0]; k=len(S); coords=np.zeros((k,n),dtype=np.int16)
    for ii,idx in enumerate(S):
        t=int(idx)
        for j in range(n-1,-1,-1): coords[ii,j]=t%7; t//=7
    Eneg=0.0; Ephi=0.0; EC=[0.0]*n
    for xi in range(k):
        xc=coords[xi]; leaves=[]
        for d,w in zip(diffs,wts):
            code=0
            for j in range(n): code=code*7+((int(xc[j])+d[j])%7)
            py=p[code]
            if py>1e-14: leaves.append((d,w*py))
        def rec(pref,idxs,prob):
            nonlocal Eneg,Ephi
            out={}
            for j in idxs:
                d,w=leaves[j]; out.setdefault(d[len(pref)],[]).append(j)
            ws={a:sum(leaves[j][1] for j in js) for a,js in out.items()}; tot=sum(ws.values()); C=sum((ww/tot)**2 for ww in ws.values())
            if prob>1e-18:
                EC[len(pref)]+=prob*C; Eneg+=prob*(-math.log(C)); Ephi+=prob*phi(round(C,15))
            if len(pref)+1<n:
                for a,js in out.items(): rec(pref+(a,),js,prob*ws[a]/tot)
        rec((),list(range(len(leaves))),float(p[int(S[xi])]))
    R2=Eneg-target; Rp=Ephi-target; RJ=sum(-math.log(x) for x in EC)-target if all(x>0 for x in EC) else float('nan')
    return {"E":E,"m":m,"target":target,"E_neg":Eneg,"E_phi":Ephi,"R2":R2,"R_phi":Rp,"R_J":RJ,"support_size":k}
def nullspace_mod7(basis,n=5):
    M=np.array(basis,dtype=int)%7; rows=len(M); cols=M.shape[1]; piv=[]; r=0
    for c in range(cols):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(cols) if c not in piv]; ns=[]
    for f in free:
        v=np.zeros(cols,dtype=int); v[f]=1
        for ri,c in enumerate(piv): v[c]=(-M[ri,f])%7
        ns.append(v)
    return ns
def crystal_uniform(basis,n):
    ns=nullspace_mod7(basis); K=7**len(ns); Z=np.zeros((K,n),dtype=np.int16)
    for idx in range(K):
        t=idx; z=np.zeros(n,dtype=int)
        for j,v in enumerate(ns): z=(z+(t%7)*v)%7; t//=7
        Z[idx]=z
    p=np.zeros(7**n); code=np.zeros(K,dtype=int)
    for i in range(K):
        cc=0
        for j in range(n): cc=cc*7+int(Z[i,j])
        code[i]=cc
    p[code]=1/K; return p,K
# build P5 matrix
R=W1[:5,:]; Rs=csr_matrix(R); A=Rs
for _ in range(4): A=kron(A,Rs,format='csr')
b=(theta**(-5))*np.ones(5**5); nz=A.nnz
print("P5 A",A.shape,"nnz",nz,"rankR",np.linalg.matrix_rank(R),flush=True)
# verify known line crystal
p_line,sz=crystal_uniform([[1,2,3,0,0]],5); res=float(np.max(np.abs(A.dot(p_line)-b))); ev=eval_general(p_line,5)
print("line crystal supp",sz,"res",res,"R2",ev["R2"],"Rphi",ev["R_phi"],flush=True)
out={"P5_matrix":{"shape":list(A.shape),"nnz":int(nz)},"known_line_crystal":{"support":sz,"resid":res,**ev},"lp_runs":[],"note":"Correct D1=u1*Amat; P5 retry."}
(OUT/"P5_retry.json").write_text(json.dumps(out,indent=2))
rng=np.random.default_rng(20270901)
for method,tl,pres in [("highs-ipm",28,True),("highs-ds",28,True),("highs-ipm",28,False)]:
    c=rng.normal(size=7**5); t0=time.time()
    try:
        res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method=method,options={"time_limit":tl,"presolve":pres})
        p=res.x; rec={"method":method,"time_limit":tl,"presolve":pres,"time":time.time()-t0,"success":bool(res.success),"status":int(res.status),"message":res.message}
        if p is not None:
            rec["resid"]=float(np.max(np.abs(A.dot(p)-b))); rec["min_p"]=float(np.min(p)); rec["support"]=int(np.sum(p>1e-9))
            try: rec.update(eval_general(p,5)); print("SOLVED",method,pres,"time",round(rec["time"],1),"supp",rec["support"],"R2",rec["R2"],"Rphi",rec["R_phi"],flush=True)
            except Exception as e: rec["eval_error"]=repr(e); print("evalerr",e,flush=True)
        else: print("NO X",method,pres,"time",round(rec["time"],1),res.status,res.message,flush=True)
        out["lp_runs"].append(rec); (OUT/"P5_retry.json").write_text(json.dumps(out,indent=2))
    except Exception as e:
        out["lp_runs"].append({"method":method,"time_limit":tl,"presolve":pres,"error":repr(e)}); print("ERR",e,flush=True)
print("DONE",flush=True)
