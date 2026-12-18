#!/usr/bin/env python3
import json
from collections import Counter
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
rep=list(map(tuple,classj[0]['words']))
def Eplus(S):
    S=set(S); return sum(1 for a in S for b in S for c in S for d in S if (a[0]+b[0]-c[0]-d[0])%7==0 and (a[1]+b[1]-c[1]-d[1])%7==0)
out=set()
for swap in [False,True]:
    for s1 in [1,-1]:
        for s2 in [1,-1]:
            for t1 in range(7):
                for t2 in range(7):
                    img=tuple(sorted((((s1*u+t1)%7,(s2*v+t2)%7) for u,v in rep)))
                    if swap: img=tuple(sorted(((b,a) for a,b in img)))
                    out.add(img)
print('orbit size',len(out))
c=Counter(Eplus(img) for img in out)
print(c)
