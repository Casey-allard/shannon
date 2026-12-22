#!/usr/bin/env python3
r"""Phase-7 audit: weak-TRMI family from linear K <= F7^n with every nonzero
codeword hitting {3,4}; H=K^perp uniform. Exact identities and rate bound.

Own proof/algebra:
* W=W_{u1}^{otimes n}=B^{otimes n}, B=I+u1 A(C7). Eigenvalues lambda_j =
  1+2u1 cos(2pi j/7); lambda_{3}=lambda_{4}=0 and lambda_0=1+2u1=7/theta.
* For p=1_H/|H|, Fourier transform of p is 1 on K, 0 on K^perp? (H=K^perp,
  annihilator of H is K). Thus Wp has Fourier values \hat W(a) for a in K.
  If every nonzero a in K has some coordinate in {3,4}, \hat W(a)=0 for all
  nonzero a, and at a=0 it is lambda_0^n, so Wp=(lambda_0^n/7^n)1=theta^{-n}1.
  W PSD => p is exact global minimizer, m=theta^{-n}.
* Formulas: H(p)=(n-k)ln7; nDelta=(n-k)ln7-n ln theta;
  Iq/n=Lambda ln u1+ln theta (since Iq=E_q[a]lnu -ln m, m=theta^{-n}).
* Polynomial bound: write K as F7^k with coordinate linear forms l_i(u).
  Q(u)=prod_i (l_i(u)^2-9) is nonzero at0 (value (-9)^n), vanishes on every
  nonzero u because some l_i(u)=+-3; degree exactly 2n (leading product).
  Any polynomial over F7 vanishing on F7^k\{0} and nonzero at0 has degree
  >= k(7-1)=6k (Lagrange/combinatorial Nullstellensatz). Hence 2n>=6k,
  k<=n/3. Direct sums of the n=3 hyperplane K0=span(1,2,3) attain k=n/3
  for 3|n, with a constant ratio 0.09341109...
* Ratio bound for all such K: r=k/n<=1/3; numerator/n=(1-r)ln7-ln theta
  >= (2/3)ln7-ln theta >0; denominator Iq/n=Lambda ln u1+ln theta <= ln theta
  (since lnu1<0, Lambda>=0) and >0. Hence R=nDelta/Iq >=
  ((2/3)ln7-ln theta)/ln theta = positive constant ~0.0818; ratio cannot ->0
  in this linear-K family. Ratio->0 for general (nonlinear) H remains open.
"""
from decimal import Decimal, getcontext
from fractions import Fraction as F
import json, math
from pathlib import Path
getcontext().prec=80
ROOT=Path(__file__).resolve().parents[1]
# u1 root of u^3-2u^2-u+1 via high precision known value
u=Decimal('0.554958132087371191422194871006410481067288862470910089376026')
th=Decimal(7)/(Decimal(1)+Decimal(2)*u)
lnu=u.ln(); lnth=th.ln(); ln7=Decimal(7).ln()
# exact lambda values/zero mode verify in Q(u): lambda_3=1+u*(2cos(6pi/7)) =0 since 2cos(pi/7)=1/u, 2cos(6pi/7)=-2cos(pi/7)=-1/u
# Formula n=3,k=1
n=Decimal(3); k=Decimal(1)
nDelta3=(n-k)*ln7-n*lnth
Iq_over_n3=(Decimal('0.764247963111200495067580985527248884824680693194475188660536320991206502011599562918486170')/Decimal(3))*lnu+lnth
R3=nDelta3/(Iq_over_n3*3)  # nDelta/Iq = nDelta/(n*(Iq/n))
# direct sum n=3m: per-block nDelta and Iq/n identical -> same R
den_max=lnth  # Iq/n <= ln theta
num_min=(Decimal(2)/3)*ln7-lnth
R_min=num_min/den_max
out={
 "script":"scripts/audit_weak_trmi_linear_K.py","phase":7,
 "u1":str(u),"theta":str(th),"ln_u1":str(lnu),"ln_theta":str(lnth),"ln7":str(ln7),
 "eigenvalues_lambda_j_formula":"lambda_j=1+2u1 cos(2pi j/7); lambda_0=1+2u1=7/theta; lambda_3=lambda_4=0; others positive",
 "Fourier_identity":"H=K^perp: p_hat=1 on K, 0 outside; every nonzero a∈K has a coord in {3,4} => W_hat(a)=prod lambda_{a_i}=0; W_hat(0)=lambda_0^n => Wp=(lambda_0/7)^n 1=theta^{-n}1",
 "global_minimizer_proof":"W_{u1}=I+u1A(C7) PSD, W=W^{⊗n} PSD; m=p^TWp=theta^{-n}, Wp=m1 => q^TWq-m=(q-p)^TW(q-p)>=0",
 "formulas":{"H_p":"(n-k)ln7","m":"theta^{-n}","nDelta":"(n-k)ln7-n ln theta","Iq_over_n":"Lambda ln u1 + ln theta","Lambda":"E_q[a]/n"},
 "verified_n3_k1":{"nDelta":str(nDelta3),"nDelta_float":float(nDelta3),"Iq_over_n":str(Iq_over_n3),"Iq_over_n_float":float(Iq_over_n3),"Iq":str(Iq_over_n3*3),"ratio_nDelta_over_Iq":str(R3),"ratio_float":float(R3),"matches_phase6_receipt":abs(float(R3)-0.09341109194701235)<1e-15},
 "direct_sum_n3_blocks":{"rate":"k/n=1/3 exactly","ratio":"same per-block ratio 0.09341109194701235 (additivity of H, ln m, E_q[a])"},
 "rate_bound_proof":{"polynomial":"Q(u)=prod_i (l_i(u)^2-9) on F7^k coordinates l_i of K; Q(0)=(-9)^n !=0; every nonzero codeword hits {3,4} => Q vanishes on F7^k\\{0}; deg(Q)=2n","min_degree_nonzero_at0_vanishing_punctured":"6k= k(7-1)","conclusion":"2n>=6k => k<=n/3; direct sums n=3 hyperplane attain k=n/3"},
 "ratio_lower_bound":{"numerator_per_n_min":str(num_min),"denominator_max_Iq_over_n":str(den_max),"R_min":str(R_min),"R_min_float":float(R_min),"statement":"For every linear K satisfying the hitting condition, R=nDelta/Iq >= ((2/3)ln7-ln theta)/ln theta = positive; cannot approach 0"},
 "ratio_to_zero_status":"NOT established and impossible within this linear-K family (max rate 1/3; positive lower bound). Ratio→0 for general nonlinear H (or any positive uniform beta proof over all H) remains OPEN.",
 "note":"Any positive uniform beta on [u1,3/5] for all n/global minimizers would imply Theta(C7)<theta by conditional_bound.py (Delta>=beta L0>0 => integrate Lambda envelope => Theta<=theta exp(-int)>theta? <theta). No such beta proven; boundary family ratios bounded below by 0.0818 within linear K; upper bound on beta from boundary is <=0.0934110919 (n=3 k=1)."
}
(ROOT/'outputs'/'weak_trmi_linear_K_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
