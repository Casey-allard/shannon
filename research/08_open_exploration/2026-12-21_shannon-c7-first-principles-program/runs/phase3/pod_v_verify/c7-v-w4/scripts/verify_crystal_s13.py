#!/usr/bin/env python3
"""Independent exact-feature check of the n=2 S13 crystal phase (outside-window
counterexample, w4/w1): p=m on 9 isolates, p=m/(1+s)^2 on K4 block {0,1,7,8}.
Support S=[0,1,3,7,8,12,17,22,27,32,35,37,47]."""
import json, sys
from fractions import Fraction as F
sys.path.insert(0, __import__('os').path.dirname(__file__))
import verify_entropy_points as V
S=[0,1,3,7,8,12,17,22,27,32,35,37,47]
out=[]
for s in (F(7,10), F(3,4), F(4,5)):
    m=1/(9+4/(1+s)**2)
    w=[m/(1+s)**2 if x in {0,1,7,8} else m for x in S]
    assert sum(w)==1
    r=V.eval_point("n2_S13_crystal_s"+str(s), 2, s, S, w)
    out.append({k:r[k] for k in ("name","s","m","m_float","Delta","Lambda","Iq",
              "TRMI_ratio_Delta_over_Iq_over_n","EOH_ratio_Delta_over_sqrtLambda",
              "TRMI_1_8_pass","EOH_9_20_pass")})
print(json.dumps(out,indent=2))
