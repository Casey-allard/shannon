#!/usr/bin/env python3
"""Independent EXACT-RATIONAL interval Krawczyk audit of w3's KRAWCZYK64_PASS_REAL_D4
certificate for hard 77-support tensor E77_20_rank(7,7,6)_sz34.

Reproduces the deterministic numeric solution (seed31, restarts8, max_nfev300),
checks reported zmax/radius/margin, then runs Krawczyk on all 64 equations with
64 free variables and 20 fixed variables using exact Fraction interval arithmetic
and a rational box. If K(X) subset int(X) exactly, existence of real maps with
(A x B x C)T = D4 follows, hence Q(T)>=4 over C.
"""
import sys,os,json,math,time
from fractions import Fraction as F
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
W3=os.path.join(ROOT,'runs','phase4','pod_t_tensor','agents','c7-t-w3','scripts')
W2P1=os.path.join(ROOT,'runs','phase1','pod_t_tensor','agents','c7-t-w2','outputs')
W2P2=os.path.join(ROOT,'runs','phase2','pod_t_tensor','agents','c7-t-w4','outputs')
sys.path.insert(0,W3)
import w3p4_lib as L
INV=json.load(open(os.path.join(W2P1,'phase1_invariants.json')))
E77=json.load(open(os.path.join(W2P2,'escape77_milp.json')))

def get_T_E77(i):
    T=[[[F(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7): T[u][u][u]=F(1)
    for (u,a,b) in E77['supports'][i]['O']: T[int(u)][int(a)][int(b)]=F(1)
    return T

# exact interval ops on Fractions
def fa(a,b): return (a[0]+b[0],a[1]+b[1])
def fs(a,b): return (a[0]-b[1],a[1]-b[0])
def fm(a,b):
    c=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return (min(c),max(c))
Z=(F(0),F(0)); O=(F(1),F(1))

def main():
    t0=time.time(); out={}
    T=get_T_E77(20); Tn=np.asarray(L.T_to_numpy(T))
    out['T_nnz']=sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b]!=0)
    out['T_offdiag_nnz']=out['T_nnz']-7
    # reproduce numeric solution as in certify(): attempts seeds 31,48,65
    xstar=None; rn_best=1e9; rank_best=0
    for attempt in range(3):
        rn,x=L.find_D4_numeric(T,restarts=8,seed=31+attempt*17,max_nfev=300)
        if x is not None:
            J=L.jacobian_d4(x,Tn); sv=np.linalg.svd(J,compute_uv=False); rk=int((sv>1e-7).sum())
            rn_best=min(rn_best,rn); rank_best=max(rank_best,rk)
            if rk==64 and rn<1e-11: xstar=x; break
    out['numeric_residual']=rn_best; out['numeric_rank']=rank_best
    assert xstar is not None, 'numeric point not reproduced'
    J=L.jacobian_d4(xstar,Tn)
    # same complete pivoting -> free/fixed
    A=J.copy(); colperm=list(range(84))
    for k in range(64):
        sub=np.abs(A[k:,k:]); i,j=np.unravel_index(np.argmax(sub),sub.shape); i+=k; j+=k
        A[[k,i]]=A[[i,k]]; A[:,[k,j]]=A[:,[j,k]]; colperm[k],colperm[j]=colperm[j],colperm[k]
        assert abs(A[k,k])>1e-10
        A[k,:]/=A[k,k]
        for r in range(k+1,64): A[r,:]-=A[r,k]*A[k,:]
    free=sorted(colperm[:64]); fixed=sorted(colperm[64:])
    w3=json.load(open(os.path.join(ROOT,'runs','phase4','pod_t_tensor','agents','c7-t-w3','outputs','p4_krawczyk_general.json')))['E77_20_rank(7, 7, 6)_sz34']
    out['free_matches_w3']=(free==w3['free_vars']); out['fixed_matches_w3']=(fixed==w3['fixed_vars'])
    if free!=w3['free_vars']: out['free_diff']='free differs from w3'
    # exact rational centers = exact floats of xstar
    C=[F(float(v)) for v in xstar]
    # check F_center exact and zmax
    supp=[(u,a,b,int(T[u][a][b])) for u in range(7) for a in range(7) for b in range(7) if T[u][a][b]!=0]
    def phi_exact(x):
        A_=[[x[i*7+u] for u in range(7)] for i in range(4)]
        B_=[[x[28+i*7+u] for u in range(7)] for i in range(4)]
        C_=[[x[56+i*7+u] for u in range(7)] for i in range(4)]
        Fv=[F(0)]*64
        for (u,a,b,t) in supp:
            for i in range(4):
                if A_[i][u]==0: continue
                for j in range(4):
                    if B_[j][a]==0: continue
                    for k in range(4):
                        if C_[k][b]==0: continue
                        Fv[(i*4+j)*4+k]+=A_[i][u]*B_[j][a]*C_[k][b]*t
        for i in range(4): Fv[(i*4+i)*4+i]-=1
        return Fv
    F0=phi_exact(C)
    out['F_center_max_abs_exact_float']=float(max(abs(v) for v in F0))
    # Jacobian at center (for B inverse) float
    Jnum=np.array([[float(J[r,c]) for c in free] for r in range(64)],dtype=float)
    B=np.linalg.inv(Jnum)
    # zmax diagnostic
    z=np.linalg.solve(Jnum,np.array([float(v) for v in F0]))
    out['zmax']=float(np.max(np.abs(z))); out['w3_zmax']=w3.get('zmax')
    # choose exact rational radius: test several
    results=[]
    best=None
    for R in [F(1,10**10),F(2,10**10),F(5,10**10),F(1,10**9)]:
        # map intervals: free c±R; fixed exact c
        maps_iv=[]
        for m in range(3):
            Mm=[]
            for i in range(4):
                row=[]
                for u in range(7):
                    idx=m*28+i*7+u
                    c=C[idx]
                    if idx in set(free): row.append((c-R,c+R))
                    else: row.append((c,c))
                Mm.append(row)
            maps_iv.append(Mm)
        Aiv,Biv_m,Civ=maps_iv
        # interval Jacobian columns for free vars: list of (row, interval)
        Jcols=[]
        for c in free:
            m=c//28; rem=c%28; row0=rem//7; u=rem%7
            col=[]
            if m==0:
                # wrt A[row0,u]: output index0=row0; T contracted with input u fixed at mode0
                for j in range(4):
                    for k in range(4):
                        s=Z
                        for (u2,a2,b2,t) in supp:
                            if u2!=u: continue
                            s=fa(s,fm(fm(Biv_m[j][a2],Civ[k][b2]),(F(t),F(t))))
                        if s!=(0,0): col.append(((row0,j,k),s))
            elif m==1:
                # wrt B[row0,u]: output index1=row0; T contracted with input u fixed at mode1
                for i in range(4):
                    for k in range(4):
                        s=Z
                        for (u2,a2,b2,t) in supp:
                            if a2!=u: continue
                            s=fa(s,fm(fm(Aiv[i][u2],Civ[k][b2]),(F(t),F(t))))
                        if s!=(0,0): col.append(((i,row0,k),s))
            else:
                # wrt C[row0,u]: output index2=row0; T contracted with input u fixed at mode2
                for i in range(4):
                    for j in range(4):
                        s=Z
                        for (u2,a2,b2,t) in supp:
                            if b2!=u: continue
                            s=fa(s,fm(fm(Aiv[i][u2],Biv_m[j][a2]),(F(t),F(t))))
                        if s!=(0,0): col.append(((i,j,row0),s))
            Jcols.append(col)
        # B exact rationals from float entries
        Bq=[[F(float(B[i,j])) for j in range(64)] for i in range(64)]
        # z=B F0 exact
        zq=[sum((Bq[i][j]*F0[j] for j in range(64)),F(0)) for i in range(64)]
        # BJ[i][j] = sum_k Bq[i][k]*Jiv[k,j]; Jiv column j row k interval
        BJ=[[F(0),F(0)] for _ in range(64*64)]  # placeholder
        # accumulate per (i,j): start zero; need interval
        # Use list of lists of intervals [lo,hi]
        BJ=[[[F(0),F(0)] for j in range(64)] for i in range(64)]
        for j,col in enumerate(Jcols):
            for (tri,iv) in col:
                k=(tri[0]*4+tri[1])*4+tri[2]
                for i in range(64):
                    bij=Bq[i][k]
                    if bij==0: continue
                    a=fm((bij,bij),iv)  # exact scalar*interval
                    cur=BJ[i][j]; cur[0]+=a[0]; cur[1]+=a[1]
        # M=I-BJ; dx=[-R,R]; S=M dx
        # compute K per t
        margins=[]; worst=None
        for t in range(64):
            # S_t = sum_j (delta_tj - BJ[t][j]) * [-R,R]
            slo=F(0); shi=F(0)
            for j in range(64):
                mlo=(F(1) if t==j else F(0))-BJ[t][j][1]
                mhi=(F(1) if t==j else F(0))-BJ[t][j][0]
                # interval [mlo,mhi] * [-R,R]
                cands=[mlo*(-R),mlo*R,mhi*(-R),mhi*R]
                slo+=min(cands); shi+=max(cands)
            c=C[free[t]]
            Klo=c-zq[t]+slo; Khi=c-zq[t]+shi
            xlo=c-R; xhi=c+R
            margin=min(Klo-xlo,xhi-Khi)
            margins.append(margin)
            if worst is None or margin<worst[0]: worst=(margin,t,Klo,Khi,xlo,xhi)
        inc=all(m>0 for m in margins)
        rec={'radius':str(R),'inclusion_exact':bool(inc),'min_margin_exact':str(min(margins)),'min_margin_float':float(min(margins)),
             'worst_coord':worst[1],'K_worst':[float(worst[2]),float(worst[3])],'X_worst':[float(worst[4]),float(worst[5])]}
        results.append(rec)
        if inc and best is None: best=rec
        print('R',float(R),'inclusion',inc,'min_margin',float(min(margins)),flush=True)
        if inc: break
    out['attempts']=results; out['exact_krawczyk_pass']=best is not None
    out['receipt_seconds']=round(time.time()-t0,2)
    with open(os.path.join(OUT,'audit_krawczyk64_E77_20.json'),'w') as fh: json.dump(out,fh,indent=1)
    print(json.dumps({k:v for k,v in out.items() if k!='attempts'},indent=1))
if __name__=='__main__': main()
