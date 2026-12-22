#!/usr/bin/env python3
"""Independent numeric verification of weak-TRMI(beta) => Theta<theta constants.
For beta>0, x_beta(s)=smaller root of G_s(x)=F_s(x)+beta*x*ln(1/s)=beta*L1(s),
L1=-ln m1(s), m1(s)=(1+s-s^2)/(5-s^2-s) (s<=s_A). Conditional bound:
Theta(C7)<=theta*exp(-int_{u1}^{3/5} x_beta(s) ds/s).
This is conditional only; no beta proof here."""
import math, json
from pathlib import Path
from scipy.optimize import brentq
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[1]
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def m1(s): return (1+s-s*s)/(5-s*s-s)
def h2(x): return 0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def F(s,x): return h2(x)+x*math.log(2*s)
def G(s,x,beta): return F(s,x)+beta*x*math.log(1/s)
def xb(s,beta):
    rhs=beta*(-math.log(m1(s))); hi=2*s/(1+2*s)
    return brentq(lambda x:G(s,x,beta)-rhs,1e-16,hi,xtol=1e-15,rtol=1e-15)
betas=[0.125,0.1,0.09341109195,0.09,0.081732,0.0625,0.05,0.03125,0.01,0.005,0.001]
rows={}
for b in betas:
    xs=[xb(s,b) for s in [u1,0.56,0.58,0.6]]
    I,err=quad(lambda s:xb(s,b)/s,u1,0.6,epsabs=1e-13,epsrel=1e-13,limit=200)
    bound=theta*math.exp(-I)
    rows[str(b)]={"x_u1":xs[0],"x_0.6":xs[-1],"integral":I,"quad_err":err,"conditional_Theta_bound":bound,"below_theta":bound<theta,"gap":theta-bound}
out={"script":"scripts/audit_weak_trmi_conditional.py","u1":u1,"theta":theta,"formula":"Theta <= theta*exp(-integral_{u1}^{3/5} x_beta(s) ds/s), x_beta root of G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s), L1=-ln m1(s), m1=(1+s-s^2)/(5-s^2-s)","derivation_chain":["Delta<=F_s(Lambda) (conditional entropy bound)","I_q/n=L_n/n-Lambda ln(1/s)>=L1(s)-Lambda ln(1/s)","TRMI(beta): Delta>=beta I_q/n","=> G_s(Lambda)>=beta L1(s); G_s increasing => Lambda>=x_beta(s)","envelope: d ln m_n/ds = n Lambda/s >= n x_beta(s)/s; m_n(u1)=theta^{-n}","integrate => m_n(3/5)>=theta^{-n} exp(nI) => alpha(C7^n)<=m_n^{-1} => Theta<=theta exp(-I)<theta for any beta>0"],"betas":rows,"max_beta_from_phase6_boundary":0.09341109194701235,"note":"Conditional only: no positive uniform beta TRMI(beta) proof exists in audited materials; small-beta bounds are numerically below theta but gap shrinks ~beta and requires rigorous interval certification for a proof."}
(ROOT/'outputs'/'weak_trmi_conditional_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
