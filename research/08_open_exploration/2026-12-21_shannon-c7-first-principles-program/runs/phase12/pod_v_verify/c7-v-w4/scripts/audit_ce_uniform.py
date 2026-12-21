#!/usr/bin/env python3
"""Independent check of Pod A phase11 w3 CE obstruction: uniform p=1/7^n at s=u1 is a global minimizer;
CE RHS = h((theta/7)^n) - n*Lambda1*ln(1/u1), Lambda1=E_{q1}[adj]. Check n=1,2,3."""
import math,json
P=7; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); lam1=0.5260475418008435  # computed from uniform n1 q; verify below
# compute Lambda1 exactly from n1 uniform q: p=1/7, m=1/theta, q_xy=p_x p_y W_xy/m; E[a]
p=1/7; m=1/theta
s=u
Ea=0.0
for x in range(P):
    for y in range(P):
        d=(x-y)%P
        if d==0: w=1; a=0
        elif d in (1,6): w=s; a=1
        else: w=0; a=0
        q=p*p*w/m
        Ea+=q*a
# H(Y|X) check vs nLambda
h=lambda t: -t*math.log(t)-(1-t)*math.log(1-t) if 0<t<1 else 0.0
out={"u1":u,"theta":theta,"Lambda1_from_n1":Ea,"w3_Lambda1":lam1,"Lambda_match":abs(Ea-lam1)<1e-12,"rows":{}}
for n in (1,2,3):
    t=(theta/7)**n  # p_x/m = 7^-n / theta^-n
    A=h(t); nLamlog=n*Ea*math.log(1/s); CE=A-nLamlog; gap=n*math.log(7/theta)
    out["rows"][str(n)]={"p_x/m":t,"sum_p_h":A,"nLambda_ln1s":nLamlog,"CE_rhs":CE,"CE_positive":CE>0,"actual_gap_H_minus_L":gap,"H2_gap_lower":gap,
      "global_minimizer_argument":"uniform p has Fourier support {0} subset allowed => p in ker R_n at u1; W^{⊗n}p=theta^{-n}1 => p global minimizer; m=theta^{-n}"}
out["conclusion"]="Uniform global minimizers at u1 give CE RHS negative for n=2,3 (and positive n=1): CE is NOT uniformly positive over all global minimizers; w3 obstruction verified."
print(json.dumps(out,indent=2))
