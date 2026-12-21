#!/usr/bin/env python3
"""Audit of Phase7 weak-TRMI reduction:
- unconditional algebra: TRMI(beta) for all n,s in [u1,3/5], all global minimizers
  + reverse envelope Delta<=F_s(Lambda) + I_q/n>=L1(s)-Lambda ln(1/s)
  => G_s(Lambda)=F_s(Lambda)+beta Lambda ln(1/s)>=beta L1(s); G_s increasing on [0,2s/(1+2s)]
  => Lambda>=x_beta(s)>0; R30-1 => Theta(C7)<=theta exp(-int_{u1}^{3/5} x_beta(s)/s ds)<theta.
- numerical verification for beta in [1/8,1/16,1/32,.05,.005,.001]: root/integral/Theta bound.
- linear K hitting {3,4}: k<=n/3 by degree (lead addendum); ratio bound >= delta0/ln theta=.0817,
  direct-sum n=3 ratios .093411; cannot drive ratio 0.
- check Delta<=F_s(Lambda) at exact known n1/n2/p* points from saved phase6 output.
"""
import json, math, os
from fractions import Fraction
from scipy.optimize import brentq
from scipy.integrate import quad
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); U1=1/(2*math.cos(math.pi/7)); LNT=math.log(TH)
def h2(x):
    if x<=0 or x>=1: return 0.0
    return -x*math.log(x)-(1-x)*math.log(1-x)
def F(s,x): return h2(x)+x*math.log(2*s)
def m1(s):
    if s<=(math.sqrt(5)-1)/2: return (1+s-s*s)/(5-s-s*s)
    return (1+s)/(4+2*s)
def L1(s): return -math.log(m1(s))
def rootx(s,beta):
    hi=min(1.0,2*s/(1+2*s))
    def G(x): return F(s,x)+beta*x*math.log(1/s)-beta*L1(s)
    # G(0)=-betaL1<0; G increasing on [0,hi]; if G(hi)<0 then hypothesis impossible at this s
    if G(hi)<0: return None
    return brentq(G,0.0,hi,xtol=1e-15,rtol=1e-15)
out={"theta":TH,"u1":U1,"ln_theta":LNT,"delta0=(2/3)ln7-ln theta":(2/3)*math.log(7)-LNT,
     "linear_K_ratio_lower_delta0_over_lnTheta":((2/3)*math.log(7)-LNT)/LNT,"betas":{}}
for beta in [1/8,1/16,1/32,.05,.005,.001]:
    xs=[rootx(U1+ (0.6-U1)*i/2000,beta) for i in range(2001)]
    if any(x is None for x in xs): out["betas"][str(beta)]={"root_missing":True}; continue
    integ,err=quad(lambda s: rootx(s,beta)/s,U1,0.6,epsabs=1e-11,epsrel=1e-11,limit=200)
    out["betas"][str(beta)]={"x_at_u1":rootx(U1,beta),"x_at_0.6":rootx(0.6,beta),"x_min":min(xs),"x_max":max(xs),
        "integral":integ,"quad_err":err,"conditional_Theta_bound":TH*math.exp(-integ),"below_theta":TH*math.exp(-integ)<TH}
# Delta<=F at exact points from phase6 verify_entropy output
with open(CR+"/runs/phase4/pod_v_verify/c7-v-w4/outputs/verify_entropy_points.out") as f: rows=json.load(f)
checks=[]
for r in rows:
    if r["name"] in ("n1_s3over5_exact","n2_s_3over5","n3_pstar_s3over5_exact"):
        s=r["s"]; sf=float(Fraction(s)); L=float(r["Lambda"]); D=r["Delta"]; Fv=h2(L)+L*math.log(2*sf)
        checks.append({"name":r["name"],"s":s,"Lambda":L,"Delta":D,"F_s_Lambda":Fv,"Delta_le_F":D<=Fv+1e-12,"margin":Fv-D})
out["Delta_le_F_checks"]=checks
# linear K hyperplane example ratio check
# n=3,k=1: nDelta=(n-k)ln7 - n ln theta; Iq/n=Lambda ln u1 + ln theta using Lambda from face output
with open(CR+"/runs/phase6/pod_v_verify/c7-v-w4/outputs/audit_face_counterexample.out") as f: face=json.load(f)
Lam=float(face["mu_decimal"])/3
Iq_over_n=Lam*math.log(U1)+LNT
nDelta=2*math.log(7)-3*LNT
out["hyperplane_n3k1"]={"Lambda":Lam,"Iq_over_n":Iq_over_n,"nDelta":nDelta,"ratio_nDelta_over_Iq":nDelta/(3*Iq_over_n),"Delta":nDelta/3}
out["linear_K_degree_argument"]="g_i(x)=x_i^2-2 over F7 has roots {3,4}; P=prod g_i degree2n vanishes on K\\{0}, not at0. For K~F7^k, P|_K vanishes on K\\{0} and is nonzero at0; unique reduced polynomial of delta_0 on F7^k is prod_{j=1}^k(1-x_j^6) degree6k, so 2n>=6k => k<=n/3. Direct sums of n=3 hyperplane K=<(1,2,3)> attain k/n=1/3. For such p, nDelta/n=(1-k/n)ln7-ln theta >= (2/3)ln7-ln theta=.0980115>0; Iq/n=Lambda ln u1+ln theta <=ln theta. Hence ratio >=delta0/ln theta=.081731..; cannot tend 0."
print(json.dumps(out,indent=2))
