#!/usr/bin/env python3
"""Build the lift of w1's phase3 21-set in Q_H^2 to a 1029-word code in C7^6
and verify distinctness/zero conflicts with my exact checker; rate arithmetic."""
import itertools, json, math, sys
sys.path.insert(0,'scripts')
import check_witness as CW
import auditlib as AL
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P=7
def liftq(u):
    return [(t,(u[0]+2*t)%P,(u[1]+3*t)%P) for t in range(P)]
V=list(itertools.product(range(P),repeat=2))
with open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_meta.json") as f: meta=json.load(f)
allowed=meta["allowed"]
gidx=[int(x) for x in open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_best_vertices.txt").read().split()]
idx21=[0]+[allowed[i] for i in gidx]
words=[]
for v in idx21:
    a=V[v//49]; b=V[v%49]
    la=liftq(a); lb=liftq(b)
    for x in la:
        for y in lb:
            words.append(x+y)
words=list(dict.fromkeys(words))
ok,info=CW.check(words,6)
th=AL.theta_c7_float(); B=3.2588407547461085
print(json.dumps({"q2_21set_size":len(idx21),"word_count":len(words),"all_distinct":len(words)==1029,
  "check":{k:info.get(k) for k in ("M","error","conflicts")},"zero_conflict":ok,
  "rate_1029":1029**(1/6),"rate_minus_B":1029**(1/6)-B,"rate_minus_theta":1029**(1/6)-th,
  "theta_Q_lower_sqrt21":math.sqrt(21),"theta_Q_upper":th**3/7,
  "lift_rate_equals_7sqrt21_root":1029**(1/6)-(7*math.sqrt(21))**(1/3)},indent=2))
