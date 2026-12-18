#!/usr/bin/env python3
"""Check whether witness_k2_10 is in class2 Aut orbit and whether |S.S| is an orbit invariant."""
import json
from collections import Counter
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
W=tuple(sorted(map(tuple,json.load(open(CERT+'/witness_k2_10.json'))['words'])))
def Eplus(S):
    S=set(S); return sum(1 for a in S for b in S for c in S for d in S if (a[0]+b[0]-c[0]-d[0])%7==0 and (a[1]+b[1]-c[1]-d[1])%7==0)
def mul(a,b): return ((a[0]*b[0]+3*a[1]*b[1])%7,(a[0]*b[1]+a[1]*b[0])%7)
def prodset(S):
    S=set(S); return len(set(mul(a,b) for a in S for b in S))
def Etimes(S):
    S=set(S); return sum(1 for a in S for b in S for c in S for d in S if mul(a,b)==mul(c,d))
def orbit(rep):
    out=set()
    for swap in [False,True]:
        for s1 in [1,-1]:
            for s2 in [1,-1]:
                for t1 in range(7):
                    for t2 in range(7):
                        img=[((s1*u+t1)%7,(s2*v+t2)%7) for u,v in rep]
                        if swap: img=[(b,a) for a,b in img]
                        out.add(tuple(sorted(img)))
    return out
for c in classj:
    orb=orbit(c['words'])
    print('class',c['class'],'orbit size',len(orb),'Eplus set',set(Eplus(x) for x in orb),
          'witness in?',W in orb, 'prodset distribution',dict(Counter(prodset(x) for x in orb)),
          'Etimes dist',dict(Counter(Etimes(x) for x in orb)))
