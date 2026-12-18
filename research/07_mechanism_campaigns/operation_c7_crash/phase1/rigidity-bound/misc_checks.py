#!/usr/bin/env python3
import numpy as np, json, itertools
from scipy.optimize import linprog
import sympy as sp

TH = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
C = 1/(2*np.cos(np.pi/7))
LAM = np.array([1+2*C*np.cos(2*np.pi*k/7) for k in range(7)])
LAM0=float(LAM[0]); L1=float(LAM[1])
D='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/'

# ---- 1. identity-only LP at d=2 ----
q=7; n=2
N=49
Dv=np.array([LAM[(i//7)] if False else 0 for i in range(N)],float)
# build D(k)=prod lam_{k_i}/lam0^n
Dk=np.ones((7,7))
for a in range(7):
    for b in range(7):
        Dk[a,b]=LAM[a]*LAM[b]/LAM0**2
Z=np.zeros((7,7),bool); Z[0,0]=True
for a in range(7):
    for b in range(7):
        if a in (3,4) or b in (3,4): Z[a,b]=True
M=10
# vars p (49); min sum_{not Z} p
c=np.where(~Z,1.0,0.0).ravel()
Aeq=[]; beq=[]
Aeq.append(np.ones(49)); beq.append(1.0)
r0=np.zeros(49); r0[0]=1.0; Aeq.append(r0); beq.append(M/49.0)
Aeq.append(Dk.ravel()); beq.append(TH**2/49)
res=linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0,None)]*49, method='highs')
print('identity-only LP: status',res.status,'eps*=',res.fun,' formula',(1-M/TH**2)/(LAM0*L1))
print(' LP dual marginals:', res.eqlin.marginals)
print(' nonzero p:', [(i,round(v,6)) for i,v in enumerate(res.x) if v>1e-10])

# ---- 2. minimal polynomial of theta and norm bound ----
x=sp.symbols('x')
th=sp.symbols('th')
# cos(pi/7) has min poly 8c^3-4c^2-4c+1
c=sp.symbols('c')
poly_c=8*c**3-4*c**2-4*c+1
# theta=7c/(1+c) -> c=th/(7-th)
poly_th=sp.expand(8*th**3 - 4*th**2*(7-th) - 4*th*(7-th)**2 + (7-th)**3)
poly_th=sp.Poly(poly_th, th)
print('min poly theta:', sp.factor(poly_th.as_expr()))
print('coeffs:', poly_th.all_coeffs())
# numeric conjugates
roots=[complex(r) for r in sp.nroots(poly_th.as_expr())]
print('roots', roots)
thc=max(roots,key=lambda z:z.real)
print('theta numeric', TH, 'roots real parts', sorted([z.real for z in roots]))
# norm bound: |N(theta^n-M)| = prod |theta_i^n - M| >= 1
# for large M ~ theta^n: |theta_i^n - M| <= |theta_i|^n + M
r2=[z for z in roots if abs(z-TH)>1e-6]
print('conjugate abs', [abs(z) for z in r2])

# ---- 3. per-code support distribution ----
rall=np.load(D+'r_all980.npy')
supp=(rall>0).sum(1)
print('diff support per code:', dict(zip(*np.unique(supp,return_counts=True))))
# sumset C+C size
codes=[tuple(map(int,l.split())) for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
ss=[]
for cd in codes[:200]:
    S=[(c//7,c%7) for c in cd]
    ss.append(len(set(((a[0]+b[0])%7,(a[1]+b[1])%7) for a in S for b in S)))
print('sumset size (first 200):', dict(zip(*np.unique(ss,return_counts=True))))

# ---- 4. level-1 moment matrix diagonal Fourier bias ----
M1=np.load(D+'level1_M.npy')
y=M1[0,1:]   # y_v
p=y/y.sum()
w=np.exp(2j*np.pi/7)
F=np.zeros((7,7),complex)
for a in range(7):
    for b in range(7):
        F[a,b]=sum(p[7*i+j]*w**(a*i+b*j) for i in range(7) for j in range(7))
ab=np.abs(F); print('level1 diagonal |F| nonzero top:', np.round(np.sort(ab.ravel())[::-1][:12],4))
print('level1 diagonal bias max', ab.ravel()[1:].max())

# theta-SDP correlation diagonal: relate? the theta-SDP X has X_vv = ... we dont have X; skip
json.dump(dict(identity_lp_eps=float(res.fun), identity_lp_formula=float((1-M/TH**2)/(LAM0*L1)),
               theta_minpoly=str(sp.factor(poly_th.as_expr())),
               conj_abs=[float(abs(z)) for z in r2],
               supp_hist={str(k):int(v) for k,v in zip(*np.unique(supp,return_counts=True))},
               level1_diag_bias=float(ab.ravel()[1:].max())),
          open(D+'misc_checks.json','w'), indent=1)
print('saved')
