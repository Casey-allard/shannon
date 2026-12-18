#!/usr/bin/env python3
"""Round-2 ATTACK on H22-006: the pass-band inequality is a Delsarte type-LP consequence, not nonlinear."""
import sys, math, json
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
SIT='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive'
OUT=SIT+'/r2_attack_passband_result.json'

out={}
for d in [1,2,3,4]:
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; Ka=ex['K_alg']
    al=2*math.cos(2*math.pi/7); K=Ka[0].astype(float)+Ka[1].astype(float)*al+Ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty); n=len(ty)
    rows=[m for m in range(n) if m!=i0]
    A_ub=-phi[rows]; b_ub=np.zeros(len(rows)); A_eq=np.eye(n)[i0][None,:]; b_eq=np.array([1.0])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    passmask=np.array([ty[m][3]==0 for m in range(n)])
    coef=(N[passmask][:,None]*phi[passmask]).sum(axis=0)/7**d
    res=linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    a=res.x; M=float(a.sum()); X=phi@a; Ppass=float((N[passmask]*X[passmask]).sum()/7**d)
    resmin=linprog(coef, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    # dual certificate h: h(t)=c^{n1} if n2=n3=0 else 0, c=1/(2cos(pi/7)); verify identity sum h_t a_t = a_i0
    c=1.0/(2*math.cos(math.pi/7))
    h=np.array([c**t[1] if (t[2]==0 and t[3]==0 and t[0]+t[1]==d) else 0.0 for t in ty])
    # note edge types have t0+t1=d, n1>=1 -> h=c^n1; non-edge types h=0
    ident=float(h@a)
    # hhat on pass band max: hhat(m)=prod_i hhat1(k_i), hhat1(k)=1-lambda_k/lambda_min
    lam=[2*math.cos(2*math.pi*k/7) for k in range(7)]; lmin=lam[3]
    hh1=[1-lam[k]/lmin for k in range(7)]
    def hh(t):
        v=1.0
        for _ in range(t[0]): v*=hh1[0]
        for _ in range(t[1]): v*=hh1[1]
        for _ in range(t[2]): v*=hh1[2]
        for _ in range(t[3]): v*=hh1[3]
        return v
    maxhh_pass=max(hh(ty[m]) for m in range(n) if passmask[m])
    rec=dict(d=d, LP_M=round(M,9), theta_d=round(THETA**d,9),
             Ppass_at_LP_opt=round(Ppass,9), threshold=round((THETA/7)**d,9), ratio=round(Ppass/((THETA/7)**d),9),
             min_Ppass_over_LP_feasible=round(float(resmin.fun),9),
             min_ratio=round(float(resmin.fun)/((THETA/7)**d),9),
             dual_identity_h_dot_a=round(ident,12), max_hhat_on_passband=round(maxhh_pass,9),
             hhat0=round(hh(ty[i0]),9),
             X_nonzero_at=[('type'+str(ty[m]),round(float(X[m]),5)) for m in range(n) if X[m]>1e-8],
             a_opt=[round(float(x),6) for x in a])
    out[str(d)]=rec
    print(json.dumps(rec), flush=True)
json.dump(out, open(OUT,'w'), indent=1)
