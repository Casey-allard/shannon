#!/usr/bin/env python3
"""Extend hyperplane H={x0+2x1+3x2=0} counterexample: uniform-on-H is stationary for all s
(H is a subgroup); exact rational counts; KKT/TRMI/RENYI32/RENYI-LP and SOSC for s>u1."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, states, adj_count_matrix
S=states(3); H=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; Hs=set(H)
W0=tensor_W(1.0,3) # W_1 entries 1 admissible,0 else; a via adj_count_matrix
A=adj_count_matrix(3).astype(int)
# counts of a for h in H relative to 0
h0=S.index((0,0,0)); assert h0 in Hs
cnt=[0,0,0,0]
for j in H:
    # admissible h only: every coordinate in {0,1,6}; a=#coords in {1,6}
    if all(v in (0,1,6) for v in S[j]):
        a=sum(1 for v in S[j] if v in (1,6)); cnt[a]+=1
print('admissible counts a(0,h) for h in H:',cnt,'sum',sum(cnt))
# formula m_H(s)=sum cnt[a] s^a /49 ; check with recovered uniform
def mH(s): return sum(cnt[a]*(s**a) for a in range(4))/49
out={'counts_a0_h_in_H':cnt,'m_formula':'m_H(s)=(1/49)*sum_{a=0}^3 cnt[a] s^a','grid':[]}
for s in [U1,0.556,0.558,0.56,0.565,0.57,0.58,0.59,0.6,0.62,0.65]:
    W=tensor_W(s,3); pS=np.zeros(49); pS[:]=1/49; p=np.zeros(343); p[H]=1/49
    Wp=W@p; m=float(Wp[H[0]])
    onres=float(np.max(np.abs(Wp[H]-m))); minp=float(pS.min())
    outside=[i for i in range(343) if i not in Hs]; slack=float(min(Wp[i]-m for i in outside))
    f=features(p,s,3)
    # RENYI32
    t=s**1.5; Et=float(p@tensor_W(t,3)@p); D=(math.log(Et)-1.5*math.log(m))/0.5
    # RENYI-LP
    qx=f['qx']; eta=1-qx; lam=f['Lambda']; th=(3*lam/eta-1)/2
    Fb=qx+eta*((1-th)*math.sqrt(s)+th*(s**1.5)); BLP=-math.log(m)+2*math.log(Fb)
    nD=3*f['Delta']
    # SOSC tangent min eig on supp H: B^T W_SS B
    Wss=W[np.ix_(H,H)]; k=49; B=np.zeros((k,k-1))
    for j in range(k-1):
        B[:j+1,j]=1/math.sqrt((j+1)*(j+2)); B[j+1,j]=-(j+1)/math.sqrt((j+1)*(j+2))
    lammin=float(np.linalg.eigvalsh(B.T@Wss@B)[0])
    rec=dict(s=s,m_formula=mH(s),m=m,on_res=onres,p_min=minp,off_min_slack=slack,KKT=bool(onres<1e-12 and minp>0 and slack>=-1e-9),
             Delta=f['Delta'],Lambda=lam,Iq=f['Iq'],TRMI_ratio=f['Delta']/(f['Iq']/3),TRMI_holds=bool(8*nD>=f['Iq']-1e-10),
             D32=D,RENYI32_ratio=8*nD/D,RENYI32_holds=bool(8*nD>=D-1e-9),BLP=BLP,RENYI_LP_ratio=8*nD/BLP,RENYI_LP_holds=bool(8*nD>=BLP-1e-9),
             qx=qx,lam_min_tangent=lammin,SOSC=bool(lammin>=-1e-9))
    out['grid'].append(rec)
    print('s=%.4f m=%.10f slack=%.2e ratio=%.6f R32=%.5f RLP=%.5f lam_tan=%.2e KKT=%s SOSC=%s' % (s,m,slack,rec['TRMI_ratio'],rec['RENYI32_ratio'],rec['RENYI_LP_ratio'],lammin,rec['KKT'],rec['SOSC']))
# exact rational m at s=3/5 and p weights
s=F(3,5); m_ex=sum(F(cnt[a])*s**a for a in range(4))/49
out['exact_s_3_5']=dict(m_num=m_ex.numerator,m_den=m_ex.denominator,m_float=float(m_ex),p='uniform 1/49 on H',m_formula_matches=abs(float(m_ex)-out['grid'][8]['m'])<1e-15)
print('exact m(3/5)=',m_ex,'float',float(m_ex))
(OUT/'u1_hyperplane_deform.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'u1_hyperplane_deform.json')
