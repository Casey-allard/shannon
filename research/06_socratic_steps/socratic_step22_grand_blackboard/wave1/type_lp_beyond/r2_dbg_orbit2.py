#!/usr/bin/env python3
import json
from collections import Counter
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
reps=[list(map(tuple,c['words'])) for c in classj]
def Eplus(S):
    S=set(S); return sum(1 for a in S for b in S for c in S for d in S if (a[0]+b[0]-c[0]-d[0])%7==0 and (a[1]+b[1]-c[1]-d[1])%7==0)
def transl(S,t): return [((a+t[0])%7,(b+t[1])%7) for a,b in S]
print('rep Eplus',[Eplus(r) for r in reps])
for i in range(3):
    print('translate by (1,0):',Eplus(transl(reps[i],(1,0))),'by (0,1):',Eplus(transl(reps[i],(0,1))))
# try a sign flip
def refl(S): return [(((-a)*1)%7, b) for a,b in S]
print('refl',[Eplus(refl(r)) for r in reps])
