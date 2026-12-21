#!/usr/bin/env python3
"""Build the lift of the 84-set (w1 21-set in Q^2 x 4-set in Q) to C7^9 and verify."""
import itertools, json, math, sys
sys.path.insert(0,'scripts')
import check_witness as CW
import auditlib as AL
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P=7
def liftq(u): return [(t,(u[0]+2*t)%P,(u[1]+3*t)%P) for t in range(P)]
V=list(itertools.product(range(P),repeat=2))
with open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_meta.json") as f: meta=json.load(f)
allowed=meta["allowed"]
gidx=[int(x) for x in open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_best_vertices.txt").read().split()]
idx21=[0]+[allowed[i] for i in gidx]
q2pts=[(V[v//49],V[v%49]) for v in idx21]
four=[(0,0),(0,2),(2,0),(4,1)]
q3pts=[(a,b,c) for (a,b) in q2pts for c in four]
assert len(q3pts)==84 and len(set(q3pts))==84
words=[]
for (a,b,c) in q3pts:
    for x in liftq(a):
        for y in liftq(b):
            for z in liftq(c): words.append(x+y+z)
words=list(dict.fromkeys(words))
ok,info=CW.check(words,9)
th=AL.theta_c7_float(); B=3.2588407547461085
print(json.dumps({"q3_points":len(q3pts),"lift_words":len(words),"all_distinct":len(words)==28812,
 "check":{k:info.get(k) for k in ("M","error","conflicts")},"zero_conflict":ok,
 "rate_28812":28812**(1/9),"rate_minus_B":28812**(1/9)-B,"rate_minus_theta":28812**(1/9)-th,
 "rate_equals_7_84root":28812**(1/9)-(7*84**(1/3))**(1/3),
 "theta_Q_pow3":th**3/7,"sqrt21":math.sqrt(21),"84_root3":84**(1/3)},indent=2))
