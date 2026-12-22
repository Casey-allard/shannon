#!/usr/bin/env python3
"""p99-w2: hit/Z-constancy checks and exact Decimal x-block tie identity."""
import json
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
getcontext().prec=200
sdir=Path(__file__).resolve().parent; W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P97W2=runs/'phase97'/'pod_e_entropy'/'members'/'c7-e-w2'
tok=json.loads((P97W2/'outputs'/'02_exact_tokens.json').read_text())
D=Decimal; A=tok['A']['21']
R0=D(A['R0']['R_phi']); Rt=D(A['Rt']['R_phi']); delta=R0-Rt
q0=[D(x) for x in A['q0']]; qt=[D(x) for x in A['qt']]
pstar=q0[13]/(1-(qt[13]-q0[13])); gamma21=(R0-delta*pstar)/21
a=q0[13]; b=qt[13]; lam=b-a
qzero=a*(1+lam); qxt=a*(1+lam)+lam*lam
# x-block tie n63(j42=13,l=13) / j63=34
R0t=3*R0-delta*(a+qzero)
Rmint=3*R0-delta*(1+b+qxt)
deltat=R0t-Rmint
eff=R0t-deltat*pstar
print('xblock tie R0',R0t); print('Rmin',Rmint); print('delta',deltat,'ratio',deltat/delta)
print('eff-63g21',eff-63*gamma21)
# hit/Z checks
Pall=np.load(OUT/'n21_Pall.npy'); relspread=float((Pall.max()-Pall.min())/Pall.mean())
Z0=D(A['R0']['Z']); Zt=D(A['Rt']['Z'])
print('Z0==Zt exact?',Z0==Zt,'Z0',str(Z0)[:60],'relspread',relspread)
res=dict(hit=dict(n21_Z_R0=str(Z0),n21_Z_Rt=str(Zt),Z_exact_equal=bool(Z0==Zt),
                  group_algebra_Pall_rel_spread=relspread,
                  note='Z21 constant across all cosets (Pall spread 4.54e-16 rel; exact Z R0==Rt); n42/n63 Z_new=Z_B*Z_A(0) constant by recursion -> hitting'),
         xblock_tie=dict(R0=str(R0t),Rmin=str(Rmint),delta=str(deltat),
                         delta_over_delta21=str(deltat/delta),
                         eff=str(eff),eff_minus_63gamma21=str(eff-63*gamma21),
                         ideal=str(Rmint/63),ideal_gap=str(Rmint/63-gamma21),
                         reqp=str((R0t-63*gamma21)/deltat)))
(OUT/'14_hit_and_xblock_tie.json').write_text(json.dumps(res,indent=1))
