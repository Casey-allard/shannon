#!/usr/bin/env python3
"""Compute exact outer thresholds c_A=delta_A/(delta_A+loss_min_A) for A=n21,n12."""
import sys, json
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; RUNS=MEM.parents[3]
P95=RUNS/'phase95/pod_e_entropy/members/c7-e-w1'
sys.path.insert(0,str(P95/'scripts'))
import lib95 as M
import lib94_copy as L
OUT=MEM/'outputs'
getcontext().prec=140
# exact tokens n12_0,n12_t from phase95 decimal candidates
dec=json.load(open(P95/'outputs/06_decimal_candidates.json'))
n12_0=Decimal(dec['coset_tokens']['n12_0']['R_phi'])
n12_t=Decimal(dec['coset_tokens']['n12_t']['R_phi'])
R12=np.load(P95/'outputs/spectrum_n12_Rphi.npy')
R0f=float(n12_0); Rtf=float(n12_t)
print('n12 float R0',R0f,'Rt',Rtf,'delta exact',n12_t and (n12_0-n12_t))
delta12=n12_0-n12_t
# argmin above R0
eps=1e-12
above=np.flatnonzero(R12>R0f+eps)
i=int(above[np.argmin(R12[above])])
print('n12 argmin above R0: code',i,'Rfloat',repr(float(R12[i])),'loss_float',float(R12[i])-R0f)
# exact Decimal R for that coset
T=L.ternary(12); Tm=L.ternary_mod(12).astype(np.int32)
S=(Tm@M.K12_NP.T.astype(np.int32))%7
code=L.encode_mod7(S)
idx=np.flatnonzero(code==i)
rows=T[idx]; wt=(rows!=0).sum(axis=1).astype(np.int16)
st=L.decimal_stats_D(rows,wt,n=12,prec=100,verbose=False)
tok=str(st['R_phi']) if not isinstance(st['R_phi'],str) else st['R_phi']
Rmin12=Decimal(tok)
print('n12 loss_min exact',Rmin12-n12_0,'Rmin token',tok[:100])
loss12=Rmin12-n12_0
c12=delta12/(delta12+loss12)
print('delta12',delta12)
print('loss_min12',loss12)
print('c12=delta/(delta+loss)=',c12)
print('H_thr12=1-c12=',Decimal(1)-c12)
# n21 from float spectrum + exact tokens n21_0,n21_t
n21_0=Decimal(dec['coset_tokens']['n21_0']['R_phi']); n21_t=Decimal(dec['coset_tokens']['n21_t']['R_phi'])
R21=np.load(P95/'outputs/spectrum_n21_Rphi.npy')
delta21=n21_0-n21_t
above=np.flatnonzero(R21>float(n21_0)+eps)
j=int(above[np.argmin(R21[above])])
loss21f=float(R21[j])-float(n21_0)
c21f=float(delta21)/(float(delta21)+loss21f)
print('n21 argmin above code',j,'loss_float',loss21f,'c21 float',c21f,'Hthr21',1-c21f)
rep=dict(delta12=str(delta12),loss_min12=str(loss12),c12=str(c12),H_thr12=str(Decimal(1)-c12),
         delta21=str(delta21),loss_min21_float=loss21f,c21_float=c21f,H_thr21_float=1-c21f,
         n12_argmin_code=i,n12_lossmin_token=tok,n21_argmin_code=j,
         n12_delta_float=float(delta12),n12_lossmin_float=float(loss12),c12_float=float(c12),
         n21_delta_float=float(delta21))
(OUT/'05_thresholds.json').write_text(json.dumps(rep,indent=1))
