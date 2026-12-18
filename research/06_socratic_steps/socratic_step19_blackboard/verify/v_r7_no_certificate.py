import mpmath as mp, numpy as np
from scipy.optimize import linprog
mp.mp.dps=50
th=7*mp.cos(mp.pi/7)/(1+mp.cos(mp.pi/7))
r2=[r for r in mp.polyroots([1,7,-49,49]) if abs(mp.im(r))<1e-40 and 1<mp.re(r)<2][0].real
lam=mp.mpf('3.5')/th; q=r2/th; a=mp.mpf('0.05')
print("theta",mp.nstr(th,15)," r2",mp.nstr(r2,15)," lam=3.5/theta",mp.nstr(lam,15)," lam==thetabar/2:",mp.nstr(lam-(7/th)/2,5)," q=r2/theta",mp.nstr(q,15))
# Farkas certificate h(e)=lam^e-1 + a(q^e-1) >0 for e!=0 ; exact margins on a window + analytic tails
h=lambda e: lam**e-1+a*(q**e-1)
print("min h over 1<=e<=500:",mp.nstr(min(h(e) for e in range(1,501)),8),"  lam-1-a =",mp.nstr(lam-1-a,8),"(tail bound e>=1)")
print("min h over -500<=e<=-1:",mp.nstr(min(h(e) for e in range(-500,0)),8),"  per-n tail slope a(1/q-1)-ln(lam) =",mp.nstr(a*(1/q-1)-mp.log(lam),8))
# independent second method: LP feasibility of shares w_e (e in [-40,40], w_0 free) with sum w=1, sum w q^e = 1, sum w lam^e <= 1, w_0 <= 1-eps
E=list(range(-40,41)); qf=float(q); lf=float(lam)
for eps in (1e-6,1e-3):
    A_eq=[[1.0]*len(E),[qf**e for e in E]]; b_eq=[1,1]
    A_ub=[[lf**e for e in E],[1.0 if e==0 else 0 for e in E]]; b_ub=[1,1-eps]
    res=linprog(np.zeros(len(E)),A_ub=A_ub,b_ub=b_ub,A_eq=A_eq,b_eq=b_eq,bounds=[(0,None)]*len(E),method='highs')
    print("LP with nontrivial share >= %g:"%eps, res.status, res.message)
# calibration: C5 (theta=sqrt5, conjugate -sqrt5): the analogous system IS feasible (K5bar <= C5^2 is a real tight relation)
lam5=2.5/5**0.5
res=linprog(np.zeros(len(E)),A_ub=[[lam5**e for e in E],[1.0 if e==0 else 0 for e in E]],b_ub=[1,1-1e-3],
            A_eq=[[1.0]*len(E),[(-1.0)**e for e in E]],b_eq=[1,1],bounds=[(0,None)]*len(E),method='highs')
print("C5 calibration (should be feasible):",res.status,res.message)
