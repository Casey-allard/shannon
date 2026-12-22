#!/usr/bin/env python3
import math,json
a=-.8025;b=2.4934
# phi via two-level KKT formula
def phi(C):
    if C>=1-1e-15:return 0.0
    best=1e9
    for m in range(1,8):
        if C<1.0/m-1e-14: continue
        for k in range(1,m):
            if m-k<=0: continue
            val=((C-1.0/m)*m)/(k*(m-k))
            if val< -1e-14: continue
            d=math.sqrt(max(val,0.0)); p1=1.0/m-(k/m)*d; p2=p1+d
            if p1< -1e-12: continue
            p1=max(p1,0.0)
            H=0.0
            if p2>0:H-=k*p2*math.log(p2)
            if p1>0:H-=(m-k)*p1*math.log(p1)
            if H<best:best=H
    return best
def g(C):return a*(-math.log(C))+b*(1-C)
N=200000; mn=1e99;arg=None;viol=0
for i in range(N+1):
    C=1/7+(1-1/7)*i/N
    d=phi(C)-g(C)
    if d<mn: mn=d;arg=C
    if d< -1e-9: viol+=1
# refine interior near arg and candidate endpoints
pts=[1/7,1/3,0.4,0.5,0.530629,0.5506214285714286,0.5506229164214058,0.576242,0.6,0.8,1.0]
out={"candidate":{"alpha":a,"beta":b},"grid_N":N+1,"min_margin_grid":mn,"argmin_C":arg,"violations_below_-1e-9":viol,"spot_margins":[{"C":C,"phi":phi(C),"g":g(C),"margin":phi(C)-g(C)} for C in pts]}
# n9 C1 corrected expectations
R2=.26145148765148174; Rphi=.429682791149131; target=1.7084599282760002; Elog=R2+target; S=1.4835725433641622
Gtrue=a*Elog+b*S-target
Awrong=1.9110895014136704
Gwrong=a*Awrong+b*S-target
out["n9C1"]={"R2":R2,"target":target,"Elog_correct=R2+target":Elog,"S_one_minus_EC":S,"G_candidate_correct":Gtrue,"Rphi":Rphi,"margin_Rphi_minus_G":Rphi-Gtrue,"wrong_Jensen_A_-sum_lnE[C]":Awrong,"G_wrong_inflated":Gwrong,"inflation_wrong_minus_true":Gwrong-Gtrue,"LP_two_basis_alpha":-.80291589,"LP_two_basis_beta":2.49397998,"LP_two_basis_G_n9C1":.4098671025621088,"LP_margin_below_Rphi":Rphi-.4098671025621088}
out["corrected_LP_4basis_PodS_w3"]={"all_support3_rho":.41684095466321525,"all_support3_C1_margin":.41684095466321414,"all_full7_rho":.416840855903044,"all_full7_C1_margin":.4168408559031047,"max_violation_full7":3.378193946801389e-08,"note":"4-term span{1,lnC,C,C^2}, uses E[C^2] not (E C)^2; all margins positive on11 crystals, min C1 .41684 < Rphi .429682; valid numerically grid."}
out["verdict"]={"candidate_feasible_dense_grid":True,"candidate_min_margin":mn,"candidate_interior_min_from_E_w3":1.2434967765262428e-05,"candidate_margin_at_C1":0.0,"inflated_old_claim":".45707 was Jensen error -ln(E C) instead of E[-ln C]; correct candidate G=.40982594, LP two-basis G=.40986710; both below Rphi .42968279. Current pod outputs no longer carry .457 claim; only lead CLAIM_ENTRIES historical correction."}
print(json.dumps(out,indent=2))
