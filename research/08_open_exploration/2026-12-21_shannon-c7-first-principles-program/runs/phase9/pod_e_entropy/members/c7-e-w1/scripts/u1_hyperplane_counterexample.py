#!/usr/bin/env python3
"""Phase-6 URGENT UPDATE: independent exact verification of the certified-global
counterexample at n=3, s=u1: p=1/49 uniform on H={x in F7^3: x0+2x1+3x2=0}.
Exact arithmetic in Q(u), u=u1, u^3-2u^2-u+1=0; W_{u1}^{tensor 3}p=theta^{-3}1.
Also computes exact/numeric statistics and tests deformation of KKT on support H for s>u1."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, states

# ---- Q(u): u^3 = 2u^2 + u - 1; u^4 = 5u^2 + u - 2 ----
def add(a,b): return tuple(a[i]+b[i] for i in range(3))
def sub(a,b): return tuple(a[i]-b[i] for i in range(3))
def mul(a,b):
    c=[F(0)]*5
    for i in range(3):
        for j in range(3): c[i+j]+=a[i]*b[j]
    out=[c[0],c[1],c[2]]
    # u^3=2u^2+u-1, u^4=5u^2+u-2
    out[0]+= -c[3] -2*c[4]
    out[1]+= c[3] + c[4]
    out[2]+= 2*c[3] +5*c[4]
    return tuple(out)
def smul(a,c): return tuple(x*c for x in a)
def inv(a):
    # solve multiplication matrix
    prod=[mul(a,e) for e in [(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1))]]
    M=[[prod[j][i] for j in range(3)] for i in range(3)]
    # gauss
    aug=[M[i]+[F(1) if i==0 else F(0)] for i in range(3)]
    for c in range(3):
        piv=next(r for r in range(c,3) if aug[r][c]!=0); aug[c],aug[piv]=aug[piv],aug[c]
        pv=aug[c][c]; aug[c]=[x/pv for x in aug[c]]
        for r in range(3):
            if r!=c and aug[r][c]!=0:
                f=aug[r][c]; aug[r]=[aug[r][j]-f*aug[c][j] for j in range(4)]
    return tuple(aug[i][3] for i in range(3))
def C(c): return (F(c),F(0),F(0))
Z=(F(0),F(0),F(0)); ONE=C(1); U=(F(0),F(1),F(0))
theta_inv=smul(add(ONE,smul(U,2)),F(1,7))  # (1+2u)/7
m_field=mul(theta_inv,mul(theta_inv,theta_inv))  # theta^-3
S=states(3)
H=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]
assert len(H)==49 and len(set(H))==49
Hset=set(H)
out={}
# exact field check W^{tensor 3} p = theta^{-3} 1 for all 343 states
maxdiff=0; all_ok=True; checked=0
for i,x in enumerate(S):
    acc=Z
    for j in H:
        y=S[j]; a=0; ok=True
        for uu,vv in zip(x,y):
            d=(uu-vv)%7
            if d in (1,6): a+=1
            elif d!=0: ok=False; break
        if ok:
            acc=add(acc, mul(m_field, C(F(1,49)))) if False else add(acc, smul(theta_inv,0)) if False else add(acc, C(F(1,49))) if a==0 else add(acc, smul(mul(theta_inv,mul(theta_inv,theta_inv)),F(1,49)) if False else Z)
    # above loop placeholder; recompute cleanly:
for i,x in enumerate(S):
    acc=(F(0),F(0),F(0))
    for j in H:
        y=S[j]; a=0; ok=True
        for uu,vv in zip(x,y):
            d=(uu-vv)%7
            if d in (1,6): a+=1
            elif d!=0: ok=False; break
        if not ok: continue
        # term = 1/49 * u^a ; u^a in Q(u)
        ua=ONE
        for _ in range(a): ua=mul(ua,U)
        term=smul(ua,F(1,49))
        acc=add(acc,term)
    diff=sub(acc,m_field)
    if diff!=Z: all_ok=False
out['exact']=dict(support_size=len(H),all_343_states_Wp_eq_theta_minus3_1=bool(all_ok),theta_inv_rep=[str(x) for x in theta_inv],m_theta_minus3_rep=[str(x) for x in m_field],hyperplane='x0+2x1+3x2=0 mod 7')
print('exact field check all states:',all_ok,'m_rep',m_field)
# numeric stats via entropy_lib features
p=np.zeros(343); p[H]=1/49
f=features(p,U1,3)
# RENYI32
t=U1**1.5; Et=float(p@tensor_W(t,3)@p); m=float(p@tensor_W(U1,3)@p); D=(math.log(Et)-1.5*math.log(m))/0.5
out['numeric']=dict(H=float(f['H']),H_exact_ln49=math.log(49),m=m,Delta=float(f['Delta']),Lambda=float(f['Lambda']),E=float(f['E']),
    Iq=float(f['Iq']),TRMI_ratio=float(f['Delta']/(f['Iq']/3)),TRMI_holds=bool(8*3*f['Delta']>=f['Iq']-1e-10),
    D32=float(D),RENYI32_ratio=float(8*3*f['Delta']/D),RENYI32_holds=bool(8*3*f['Delta']>=D-1e-9),q_x=float(f['qx']),
    qx_threshold=float(THETA**(-3/8)),Delta_floor=float(math.log(THETA)/8),H_floor=float(9/8*3*math.log(THETA)),
    Wp_residual=float(np.max(np.abs(tensor_W(U1,3)@p - (THETA**(-3))*np.ones(343)))))
print('stats:',{k:out['numeric'][k] for k in ['H','Delta','Lambda','Iq','TRMI_ratio','D32','RENYI32_ratio','q_x','Wp_residual']})
# deformation on support H for s>u1: solve W_SS p=m1 and check coverage
rows=[]
for s in [U1,0.556,0.558,0.56,0.565,0.57,0.58,0.59,0.6]:
    W=tensor_W(s,3); Sl=H; k=len(Sl); Mat=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    Mat[:k,:k]=W[np.ix_(Sl,Sl)]; Mat[:k,k]=-1; Mat[k,:k]=1; b[k]=1
    sol=np.linalg.solve(Mat,b); pS=sol[:k]; ms=float(sol[k])
    pf=np.zeros(343); pf[H]=pS; Wp=W@pf; Sset=set(H)
    slack=min(Wp[i]-ms for i in range(343) if i not in Sset)
    pos=bool(pS.min()>1e-12)
    rec=dict(s=s,m=ms,min_p=float(pS.min()),min_off_slack=float(slack),positive=pos,KKT=bool(pos and slack>=-1e-9))
    if pos:
        ff=features(pf,s,3); rec['Delta']=float(ff['Delta']); rec['Iq']=float(ff['Iq']); rec['TRMI_ratio']=float(ff['Delta']/(ff['Iq']/3))
    rows.append(rec); print('deform s=%.4f pos=%s minp=%.3e slack=%.3e ratio=%s'%(s,pos,pSlack if False else pS.min(),slack,rec.get('TRMI_ratio')))
out['deformation_support_H']=rows
# exact rational weights at u1 in Q(u): 1/49 for each H; report
out['p_desc']='p=1/49 on H={x in F7^3: x0+2x1+3x2=0 mod7}, 0 else'
(OUT/'u1_hyperplane_counterexample.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'u1_hyperplane_counterexample.json')
