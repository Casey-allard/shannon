import numpy as np, collections
lines=[l.strip() for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
codes=[set((int(t)//7,int(t)%7) for t in l.split()) for l in lines]

def sq_subsets(C):
    out=set()
    for p in C:
        for u in C:
            if u==p: continue
            for v in C:
                if v==p or v==u: continue
                q=((u[0]+v[0]-p[0])%7,(u[1]+v[1]-p[1])%7)
                if q in C:
                    out.add(frozenset((p,u,v,q)))
    return out

cnt=collections.Counter()
for C in codes:
    cnt[len(sq_subsets(C))]+=1
print("number of parallelogram subsets per code:", cnt.most_common(20))
for C in codes[:1]:
    ss=sq_subsets(C)
    print("first code has", len(ss), "parallelograms")
    for s in list(ss)[:30]: print(sorted(s))
# crosstab with sumset class
import collections as cc
def sumset(C): return len({((a[0]+b[0])%7,(a[1]+b[1])%7) for a in C for b in C})
print("crosstab:", cc.Counter((sumset(C), len(sq_subsets(C))) for C in codes).most_common(20))
