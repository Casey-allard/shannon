#!/usr/bin/env python3
"""Phase 5 task 1: stationary class W_s^{⊗n} p = m 1.

Proved classification (checked here):
- For s in (u1,1], all eigenvalues 1+2s cos(2πk/7) of W_s are nonzero
  (k=0:1+2s>0; k=1,2: >0; k=3: 1-2s cos(π/7) <0 for s>u1). Hence W_s^{⊗n}
  invertible and W^{⊗n}p=m1 implies p=m(W^{-1}1)=m/(1+2s) 1, so p=uniform,
  m=(1+2s)^n/7^n. Unique stationary point, and it is global min? Note at s>u1
  W_s is indefinite so uniform p has energy m; stationary only, not minimizer
  except? Actually Wp=m1 with m=(1+2s)^n/7^n equals energy; stationary point
  (could be saddle). Classification exact.
- At s=u1: W_{u1}^{⊗n}=θ^{-n}J^{⊗n}+A_n, A_n>=0, A_n 1=0. Any stationary p
  (sum1) with mp: multiply 1^T gives m=θ^{-n}, and A_n p=0, so
  p in ker A_n ∩ Δ = Argmin_n(u1) (global minimizers).
Uniform stationary point exact TRMI/RENYI/RENYI-LP values:
  Δ_n = ln(1+2s) (all n)
  I_q/n = I_1(s) = ln(7/(1+2s)) + (2s/(1+2s)) ln s
  TRMI beta = ln(1+2s)/I_1(s) independent of n; min over s∈[u1,1] checked.
  RENYI(3/2): D_{3/2}/n = 2[ln(1+2s^{3/2}) - (3/2)ln(1+2s) + (1/2)ln7]
  ratio = 8 ln(1+2s) / (D/n) independent of n.
  RENYI-LP: ratio 8nΔ/(L_n+2lnF_n), computed for n=1..6.
"""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def I1(s):
    return math.log(7/(1+2*s)) + (2*s/(1+2*s))*math.log(s)
def ren32_ratio(s):
    A=math.log(1+2*s); r=s**1.5
    Dn=2*(math.log(1+2*r)-1.5*A+0.5*math.log(7))
    return 8*A/Dn, Dn
def renyi_lp_vals(s,n):
    m=((1+2*s)/7)**n; Ln=-math.log(m)
    qx=1/(1+2*s)**n
    eta=1-qx; Lam=2*s/(1+2*s)
    if n==1: F=qx+eta*math.sqrt(s)
    else:
        thetaLP=(n*Lam/eta-1)/(n-1)
        F=qx+eta*((1-thetaLP)*math.sqrt(s)+thetaLP*s**(n/2))
    B=Ln+2*math.log(F)
    return {"n":n,"q_x":qx,"Lambda":Lam,"F":F,"L_n":Ln,"B_LP":B,"ratio_8nDelta_over_B_LP":8*n*math.log(1+2*s)/B,"margin":8*n*math.log(1+2*s)-B}
res={"u1":u1,"theta":theta,"uniform":[]}
for s in [u1,0.56,0.57,0.58,0.59,0.60,0.61,0.62,0.65,0.7,0.8,0.9,1.0]:
    A=math.log(1+2*s); I=I1(s); beta=A/I
    rr,Dn=ren32_ratio(s)
    row={"s":s,"Delta":A,"I_over_n":I,"TRMI_beta":beta,"TRMI_pass":beta>=0.125,
         "D32_over_n":Dn,"RENYI32_ratio":rr,"RENYI32_pass":rr>=1,
         "renyi_lp":{str(n):renyi_lp_vals(s,n) for n in [1,2,3,4,5,6]}}
    res["uniform"].append(row)
    print("s=%.5f Delta=%.5f I/n=%.5f beta=%.5f RENYI32=%.5f LP_n3_ratio=%.5f"%(s,A,I,beta,rr,row["renyi_lp"]["3"]["ratio_8nDelta_over_B_LP"]))
# dense grid minima on [u1,1]
import numpy as np
xs=np.linspace(u1,1,20001)
betas=[math.log(1+2*s)/I1(s) for s in xs]
rrs=[ren32_ratio(s)[0] for s in xs]
res["min_TRMI_beta_uniform_grid"]=min(betas); res["min_TRMI_at_s"]=float(xs[int(np.argmin(betas))])
res["min_RENYI32_uniform_grid"]=min(rrs); res["min_RENYI32_at_s"]=float(xs[int(np.argmin(rrs))])
# min LP ratio at n=1..6 over grid
lpmin={}
for n in range(1,7):
    vals=[renyi_lp_vals(s,n)["ratio_8nDelta_over_B_LP"] for s in xs[::20]]
    lpmin[str(n)]=min(vals)
res["min_LP_ratio_by_n"]=lpmin
with open(OUT/"stationary_class.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
print("grid mins TRMI",res["min_TRMI_beta_uniform_grid"],"RENYI32",res["min_RENYI32_uniform_grid"],"LP",lpmin)
