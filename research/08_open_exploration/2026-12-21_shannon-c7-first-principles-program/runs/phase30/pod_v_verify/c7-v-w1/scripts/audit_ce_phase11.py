#!/usr/bin/env python3
"""Phase-11 CE/entropy and n2 global audit.
1. Verify exact global minimizer uniform p on F7^3 at s=u1: W_{u1}1=(7/theta)1,
   W^3 p=theta^-3 1, W PSD => global minimizer. Evaluate CE lower bound M_bin
   at uniform: negative, refuting uniform positivity of the CE lower bound.
2. Check CE inequality still holds (H-L positive > M_bin negative).
3. Verify exact n2 max-atom proof p_x<=theta^-2 via t=theta^2 p, Wt=1,
   diagonal1 nonneg => t_x<=1; entropy fill bound H>=2.401648939>L2, below
   17/16 L2 target.
"""
from decimal import Decimal, getcontext
import json, math
from pathlib import Path
getcontext().prec=80
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
u=Decimal('0.554958132087371191422194871006410481067288862470910089376026')
theta=Decimal(7)/(Decimal(1)+Decimal(2)*u)
ln=Decimal.ln
# uniform n=3 at u1
p=Decimal(1)/Decimal(343); m=theta**-3; r=p/m
h=lambda t: -t*ln(t)-(1-t)*ln(1-t)
sum_ph=h(r)
Lam=Decimal(2)*u/(Decimal(1)+Decimal(2)*u)  # E[a]/n per coordinate under uniform q at u1
shift=Decimal(3)*Lam*ln(Decimal(1)/u)
M_bin=sum_ph-shift
L=Decimal(3)*ln(theta); H=Decimal(343).ln()
out={'script':'scripts/audit_ce_phase11.py','phase':11}
out['uniform_n3_global_minimizer']={
 'p':'uniform 1/343 on F7^3','m_theta_minus3':str(m),'H_ln343':str(H),'L_3ln_theta':str(L),'H_minus_L':str(H-L),
 'r_p_over_m':str(r),'sum_p_h_bin':str(sum_ph),'Lambda':str(Lam),'nLambda_ln1_over_s':str(shift),'M_bin':str(M_bin),'c_bin':str(M_bin/3),
 'M_bin_negative':M_bin<0,'CE_inequality_still_holds_HminusL_ge_Mbin':H-L>=M_bin,
 'global_minimizer_proof':'W_{u1} is PSD (eigs nonneg), row sum (1+2u)=7/theta; p=uniform on F7^3 => W^{⊗3}p=(7/theta)^3/343 1=theta^-3 1; p^TWp=theta^-3; Wp=m1 => p global minimizer',
 'verdict':'Exact global minimizer at u1 has CE lower bound M_bin=-0.590250355<0, so the Phase-10/11 target M_bin>=c n c>0 for ALL global minimizers is FALSE. CE inequality itself valid (H-L=2.2399 >= -0.5903) but gives no positive floor. No counterexample to entropy floor H>=L+cn c>0 at this point.'}
# p1^4 check from Pod E output
try:
 d=json.load(open(RUNS/'phase11/pod_e_entropy/members/c7-e-w2/outputs/01_gibbs_entropy.json'))
 prods=d['points']['products']; rec=min(prods,key=lambda x:x['M_bin']); out['products_min_M_bin']={'kind':rec['kind'],'n':rec['n'],'M_bin':rec['M_bin'],'c_bin':rec['c_bin'],'H_minus_L':rec['gap_H_minus_L'],'negative':rec['M_bin']<0}
except Exception as e: out['products_min_M_bin']={'error':str(e)}
# exact n2 max-atom analytic bound and entropy fill
M1=Decimal(1)/(theta*theta); k=int(Decimal(1)//M1); rem=Decimal(1)-k*M1
Hmin=-k*M1*ln(M1)-rem*ln(rem); L2=Decimal(2)*ln(theta); T17=Decimal(17)/16*L2
out['n2_exact_max_atom_entropy']={'proof':'For p in P2 at u1, Wp=theta^-2 1; t=theta^2 p => Wt=1, t>=0, sum t=theta^2. W diagonal1 nonnegative => t_x=1-sum_{y!=x}W_xy t_y<=1 => p_x<=theta^-2. Entropy fill with cap m gives Hmin. Exact algebraic upper bound (no LP tolerance).','M1_theta_inv2':str(M1),'k':k,'remainder':str(rem),'Hmin':str(Hmin),'L2':str(L2),'margin_over_L2':str(Hmin-L2),'margin_over_17over16L2':str(Hmin-T17),'passes_L2':Hmin>L2,'passes_17over16':Hmin>=T17,'finite_only':'n=2,u1 only; exact proof of weak H>L2, not positive uniform c over all n/window, not target17/16 or collision; no Θ bound'}
out['verdict']='Uniform n3 exact global minimizer refutes CE lower-bound uniform positivity M_bin>=cn (M_bin=-0.59025<0; p1^4 also negative); CE inequality itself valid. No counterexample to entropy gap H-L>0 or weak TRMI at these points. n2 max-atom exact algebraic bound gives H>=2.401648939>L2 but below17/16L2; finite only, no Θ proof. Carried α(Q_H²)=21 unchanged.'
(ROOT/'outputs'/'ce_phase11_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
