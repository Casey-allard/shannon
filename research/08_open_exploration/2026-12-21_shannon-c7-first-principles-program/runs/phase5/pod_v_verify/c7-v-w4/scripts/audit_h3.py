#!/usr/bin/env python3
"""Independent audit of Pod S phase5 H3 correction:
- verify phase3 21-set is independent in Q_H box Q_H (210 pairs);
- read phase4 w1 rho2(Q) rounded dual bound r_u and verify arithmetic
  C >= 21/rho2(Q)^2 >= 21/r_u^2;
- compare with theta(Q)/4 = 1.304188688185...; verify 5/4 calibration;
- assess provenance: r_u is a NUMERICAL dual certificate (float block PSD,
  residual bound), not exact rational; hence C>=1.3082 is numerically certified only;
- H3 larger C remains open; no upper bound on C exists; closure implication."""
import itertools, json, math, os, sys
from fractions import Fraction as F
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P=7
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return S
S=conn(2,3); S0=S|{(0,0)}
V=list(itertools.product(range(P),repeat=2)); qidx={v:i for i,v in enumerate(V)}
def q_adj(a,b):
    if a==b: return False
    d=((b[0]-a[0])%P,(b[1]-a[1])%P); return d in S
# 21-set from phase3
with open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json") as f: d=json.load(f)
pts=[((int(p[0][0]),int(p[0][1])),(int(p[1][0]),int(p[1][1]))) for p in d["points"]]
distinct=len(set(pts))==len(pts)
conf=[]
for i in range(len(pts)):
    for j in range(i+1,len(pts)):
        (a,b),(c,e)=pts[i],pts[j]
        same1=(a==c); same2=(b==e)
        conf_ij=(same1 or q_adj(a,c)) and (same2 or q_adj(b,e)) and not (same1 and same2)
        if conf_ij: conf.append((i,j))
# rho2 upper from phase4 w1 dual cert
with open(CR+"/runs/phase4/pod_s_spectral/w1_spectral_relaxations/outputs/03_rho2_dual_cert.json") as f: rc=json.load(f)
rd=rc["dual_rounding"]["1000000"]
r_u=F(str(rd["bound_using_x_abs_le_1"]))
sum_check=F(str(rd["dual_objective"]))+F(str(rd["sum_abs_stationarity_residual"]))
r_f=F(4)
C_lower=F(21,1)/(r_u*r_u)          # from rho2<=r_u
C_if4=F(21,16)                    # if rho2=4
thQ=5.216754752740532
thQ4=thQ/4
# theta(Q)/4 high precision bracket from h3 cert? compute fraction high precision theta(C7)^3/7 /4 using Decimal
from decimal import Decimal, getcontext
getcontext().prec=50
# theta(C7) root of t^3+7t^2-49t+49=0, bisection Decimal
lo,hi=Decimal(3),Decimal(4)
for _ in range(200):
    mid=(lo+hi)/2
    if mid**3+7*mid**2-49*mid+49<0: lo=mid
    else: hi=mid
th=lo; thQd=th**3/Decimal(7); thQ4d=thQd/Decimal(4)
C_lower_d=Decimal(C_lower.numerator)/Decimal(C_lower.denominator)
gap=thQ4d-C_lower_d
# n=3 weaker bound
C2_lower=F(84,1)/(r_u**3)
out={
 "21set":{"size":len(pts),"distinct":distinct,"pairs_checked":len(pts)*(len(pts)-1)//2,"conflicts":len(conf),"valid":len(conf)==0 and distinct},
 "rho2_Q_upper":{"dual_objective":str(rd["dual_objective"]),"rsum":str(rd["sum_abs_stationarity_residual"]),"bound":str(r_u),"decimal":float(r_u),"dual_obj_plus_rsum_equals_bound":sum_check==r_u,"dual_obj_plus_rsum_minus_bound":str(sum_check-r_u),"min_eig_all_blocks":rd["min_eig_all_blocks"],"provenance":"numeric dual: float PSD blocks, residual bound using |x_v|<=1; NOT exact-rational PSD certificate"},
 "C_lower_from_r_u":{"exact":str(C_lower),"decimal":float(C_lower)},
 "C_if_rho2_eq_4":{"exact":"21/16","decimal":1.3125},
 "theta_Q_over_4_decimal":str(thQ4d),
 "gap_thetaQ_over4_minus_C_lower":str(gap),
 "C_lower_gt_thetaQ_over4":float(C_lower_d)>float(thQ4d),
 "C_eq_5over4_dead":F(5,4)<C_lower and F(5,4)<thQ4d,
 "C_eq_1.3041887_dead":C_lower_d>Decimal("1.3041887"),
 "n3_weaker_C2_lower":str(C2_lower),
 "conclusion":"Given 21<=alpha(Q^2)<=rho2(Q^2)<=C rho2(Q)^2 and rho2(Q)<=4.00656610581, any H3 constant must satisfy C>=1.30820157991 > theta(Q)/4=1.30418868819. Hence no H3 constant C<1.3041886882 (in particular C=5/4) can yield F2(Q)<=C rho2(Q)<theta(Q). This C lower bound is numerically certified only because the rho2(Q) upper bound is a float dual/residual certificate, not exact rational; the inequality arithmetic itself is exact. H3 for larger C remains open; no finite upper bound on C is proved."
}
print(json.dumps(out,indent=2))
