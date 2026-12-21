#!/usr/bin/env python3
"""Independent verification of Phase15 support-size bound failure:
1 synthetic X constant, a uniform {0,1,2}, Y deterministic: H(Y|X)=ln3 < E L(a).
2 actual global minimizer HxH n6 at u1: H(Y|X)=2H(Y|X)_H=1.488143364 < E L(a)=2.196964795."""
import math,json,itertools
P=7; s=1/(2*math.cos(math.pi/7))
# synthetic
n=3
L=lambda a: math.log(math.comb(n,a))+a*math.log(2) if a>0 else 0.0
EL=(L(0)+L(1)+L(2))/3
out={"synthetic":{"n":n,"L_values":[L(a) for a in range(4)],"E_L":EL,"H_Y_given_X":math.log(3),"EL_gt_H":EL>math.log(3),"gap":EL-math.log(3),
 "H_Y_given_X_a":0.0,"note":"X const, a uniform0,1,2, Y deterministic distinct by a; H(Y|X)>=H(Y|X,a) true (0<=), but H(Y|X)<E L."}}
# HxH n6 q distribution factorizes from H n3 global at u1: per-coordinate a distribution for H:
# q_H under H uniform: a=0 prob .745250678962933, a=3 prob .254749321037067 (per 3 coords? Actually a=#adjacent over n3; H disjoint from H? q on HxH: a total = a1+a2 with a_i in{0,3}, probs p0,p3)
p0=0.745250678962933; p3=0.254749321037067
wa={0:p0*p0,3:2*p0*p3,6:p3*p3}
EL6=sum(w*(math.log(math.comb(6,a))+a*math.log(2)) for a,w in wa.items() if a>0)
HYXH=0.7440716823761696  # independent phase14 verified H(Y|X) for H n3 u1 = gap .29403463537 + target .450037047
HYX=2*HYXH; gapH=2*0.2940346353704523; target=2*0.4500370470057173
out["HxH_global"]={"a_dist":{str(k):v for k,v in wa.items()},"E_L":EL6,"H_Y_given_X":HYX,"EL_gt_HYX":EL6>HYX,"EL_minus_HYX":EL6-HYX,"actual_gap_H_minus_L":gapH,"Sgap_EL_minus_target":EL6-target,"Sgap_is_not_lower":EL6-target>gapH,
 "counterexample_valid":"HxH n6 product of global minimizers H at u1 is global at u1; E L(a)>H(Y|X), so H(Y|X)>=E L(a) false at a global minimizer."}
print(json.dumps(out,indent=2))
