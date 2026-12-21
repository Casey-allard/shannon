#!/usr/bin/env python3
"""Independently build the lift of w1's 20-set in Q_H^2 to a 980-word code in C7^6
and verify zero conflicts with check_witness.check()."""
import json, sys
sys.path.insert(0,'scripts')
import check_witness as CW
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
with open(CR+"/runs/phase2/pod_l_lower/members/c7-l-w1/outputs/q2_ils.json") as f:
    d=json.load(f)
pts=d["points"]  # each [[a0,a1],[b0,b1]] -> two Q vertices in Z7^2 each
# section of quotient Z7^3 -> Z7^2: (x0,x1,x2) -> (x1-2x0, x2-3x0) for H=(1,2,3)
# preimage of u=(u0,u1): x0 arbitrary: (x0, u0+2x0, u1+3x0)
def lifts(u):
    return [(t,(u[0]+2*t)%7,(u[1]+3*t)%7) for t in range(7)]
words=[]
for p in pts:
    a,b=p
    for x in lifts(tuple(a)):
        for y in lifts(tuple(b)):
            words.append(x+y)
words=[tuple(w) for w in words]
assert len(words)==980 and len(set(words))==980
ok,info=CW.check(words,6)
print(json.dumps({"M":len(words),"zero_conflict":ok,"info":{k:info[k] for k in ("M","error","conflicts","split_tests") if k in info},
                  "rate":980**(1/6)},indent=2))
