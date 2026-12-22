#!/usr/bin/env python3
"""Phase-5: stationary class W_s^{tensor n} p = m 1.
Verifies invertibility/eigenvalues for s in (u1,1]; uniform stationary point for all n;
exact Delta=ln(1+2s), I_q/n=I_1(s)=ln(7/(1+2s))+(2s/(1+2s))ln s;
s=u1 stationary face = Argmin_n(u1) and samples its vertices (n=2,3) for TRMI/RENYI."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from entropy_lib import tensor_W, features, OUT, U1, THETA

s7=2*math.cos(math.pi/7)
def evals(s):
    return [1+2*s*math.cos(2*math.pi*k/7) for k in range(7)]

def ren_tests(name,p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n)
    t=s**1.5; Et=float(p@tensor_W(t,n)@p); D=(math.log(Et)-1.5*math.log(m))/0.5
    # Renyi-LP bound B_LP = L_n + 2 log F_n, L_n=-log m? phase4 definition: RENYI-LP 8nDelta>=B_LP=L_n+2logF_n
    qx=f['qx']; lam=f['Lambda']; eta=1-qx
    if n==1: Fb=qx+eta*math.sqrt(s)
    else:
        theta_lp=(n*lam/eta-1)/(n-1) if eta>0 else 0.0
        Fb=qx+eta*((1-theta_lp)*math.sqrt(s)+theta_lp*(s**(n/2)))
    B_lp=(-math.log(m)) + 2*math.log(Fb) if Fb>0 else -float('inf')
    nD=n*f['Delta']
    return dict(name=name,n=n,s=s,m=m,H=f['H'],Delta=f['Delta'],Lambda=lam,qx=qx,
                Iq=f['Iq'],TRMI_ratio=f['Delta']/(f['Iq']/n) if f['Iq']>0 else None,
                TRMI_1_8=bool(f['Delta'] >= (1/8)*f['Iq']/n - 1e-12),
                D32=D,RENYI32_ratio=(8*nD/D if D>1e-12 else None),RENYI32_holds=bool(8*nD>=D-1e-9),
                B_LP=B_lp,RENYI_LP_ratio=(8*nD/B_lp if B_lp>1e-12 else None),RENYI_LP_holds=bool(8*nD>=B_lp-1e-9))

out={}
# eigenvalue/invertibility verification on grid
grid=[U1,0.56,0.58,0.6,0.65,0.7,0.8,0.9,1.0]
out['eigenvalues']=[]
for s in grid:
    ev=evals(s)
    out['eigenvalues'].append(dict(s=s,evals=ev,min_abs=min(abs(x) for x in ev),
        invertible=bool(min(abs(x) for x in ev)>1e-12),count_zero=sum(1 for x in ev if abs(x)<1e-12)))
# uniform stationary point tests all n,s
rows=[]
for n in (1,2,3):
    for s in [U1,0.56,0.58,0.6,0.7,1.0]:
        p=np.ones(7**n)/(7**n)
        rec=ren_tests('uniform_stationary',p,s,n)
        rec['Delta_formula']=math.log(1+2*s)
        I1=math.log(7/(1+2*s))+(2*s/(1+2*s))*math.log(s)
        rec['Iq_over_n_formula']=I1
        rec['formula_error']=abs(rec['Iq']/n-I1)
        rows.append(rec)
out['uniform_stationary']=rows
# s=u1 face samples
face_out={}
# n=1: 7 vertices + random convex combos + uniform
W1=tensor_W(U1,1); 
# vertices from branch A limit shifts (known)
den=5-U1-U1*U1
pbase=np.zeros(7); pbase[0]=1/den; pbase[1]=(1-U1)/den; pbase[2]=(1-U1)/den; pbase[3]=1/den; pbase[5]=(1+U1-U1*U1)/den
verts1=[np.roll(pbase,k) for k in range(7)]
rng=np.random.default_rng(123)
face_rows=[]
for k,pv in enumerate(verts1): face_rows.append(ren_tests('n1_vertex%d'%k,pv,U1,1))
for t in range(30):
    w=rng.dirichlet(np.ones(7)); pv=sum(wk*v for wk,v in zip(w,verts1)); face_rows.append(ren_tests('n1_mix%d'%t,pv,U1,1))
face_out['n1']=face_rows
# n=2,3 LP vertices of face ker(R_n) cap Delta
for n in (2,3):
    t0=time.time(); N=7**n; W=tensor_W(U1,n); R=W-(THETA**(-n))*np.ones((N,N))
    # eigen-decompose R symmetric, get kernel vectors orthogonal to 1
    ev,evec=np.linalg.eigh(R); idx=np.argsort(ev)[::-1]
    # kernel: eigenvalues ~0
    ker=[evec[:,i] for i in range(N) if abs(ev[i])<1e-8]
    one=np.ones(N)/math.sqrt(N)
    # Gram-Schmidt drop constant direction from ker (orthonormal to one)
    B=[]
    for v in ker:
        v=v-one*(one@v)
        for b in B: v=v-b*(b@v)
        nv=np.linalg.norm(v)
        if nv>1e-7: B.append(v/nv)
    B=np.array(B).T  # N x dim
    p0=np.ones(N)/N
    # verify B^T one=0, R B=0, p0 feasible
    assert np.max(np.abs(B.T@np.ones(N)))<1e-10
    assert np.max(np.abs(R@B))<1e-7
    dim=B.shape[1]
    nverts=60 if n==2 else 35
    rows=[]
    for t in range(nverts):
        c=rng.standard_normal(N)
        res=linprog(B.T@c, A_ub=-B, b_ub=p0, bounds=[(None,None)]*dim, method='highs')
        if not res.success: continue
        p=np.maximum(p0+B@res.x,0); p/=p.sum()
        rec=ren_tests('n%d_LPvertex%d'%(n,t),p,U1,n)
        rec['feasible_residual']=float(np.max(np.abs(R@p)))
        rows.append(rec)
    # also random interior feasible points: p0+B y for random y small enough p>=0
    for t in range(20):
        y=rng.standard_normal(dim); y*=rng.random()*0.02/max(np.linalg.norm(y),1e-12)
        p=p0+B@y
        if p.min()<0: continue
        rec=ren_tests('n%d_feasible%d'%(n,t),p,U1,n); rows.append(rec)
    face_out['n%d'%n]=rows
    print('face n=%d dim=%d kernel_dim=%d n_samples=%d time=%.1fs'%(n,dim,len(ker),len(rows),time.time()-t0), flush=True)
    # summarize
    print('  min TRMI ratio',min(r['TRMI_ratio'] for r in rows),'min RENYI32',min(r['RENYI32_ratio'] for r in rows),'min RENYI_LP',min(r['RENYI_LP_ratio'] for r in rows),'violations TRMI',sum(not r['TRMI_1_8'] for r in rows))
out['u1_face']=face_out
(OUT/'stationary_class.json').write_text(json.dumps(out,indent=1)+'\n')
print('eigen grid min |eig|:',[(round(r['s'],4),round(r['min_abs'],6),r['invertible']) for r in out['eigenvalues']])
print('uniform ratios n=1,2,3 at s=.6:',[(r['n'],round(r['TRMI_ratio'],5),round(r['RENYI32_ratio'],5),round(r['RENYI_LP_ratio'],5),round(r['Iq']/r['n'],6)) for r in rows if abs(r['s']-.6)<1e-9])
print('uniform n=1 face min ratios:',[(k,min(r[k] for r in face_out['n1'])) for k in ['TRMI_ratio','RENYI32_ratio','RENYI_LP_ratio']])
for n in (2,3):
    print('n%d face min ratios:'%n,[(k,min(r[k] for r in face_out['n%d'%n])) for k in ['TRMI_ratio','RENYI32_ratio','RENYI_LP_ratio']], 'viol TRMI',sum(not r['TRMI_1_8'] for r in face_out['n%d'%n]))
print('wrote',OUT/'stationary_class.json')
