#!/usr/bin/env python3
"""Check extremal_additive class table vs witness_k2_10: |S.S|, Etimes."""
import json, itertools
from collections import Counter
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
W=[tuple(w) for w in json.load(open(CERT+'/witness_k2_10.json'))['words']]
def mul(a,b): return ((a[0]*b[0]+3*a[1]*b[1])%7,(a[0]*b[1]+a[1]*b[0])%7)
def stats(S):
    S=set(map(tuple,S)); M=len(S)
    ss=set(); pp=set()
    for a in S:
        for b in S:
            ss.add(((a[0]+b[0])%7,(a[1]+b[1])%7)); pp.add(mul(a,b))
    return dict(size=M, sumset=len(ss), prodset=len(pp), Eplus=sum(1 for a in S for b in S for c in S for d in S if ((a[0]+b[0]-c[0]-d[0])%7==0 and (a[1]+b[1]-c[1]-d[1])%7==0)),
                Etimes=sum(1 for a in S for b in S for c in S for d in S if mul(a,b)==mul(c,d)))
print('witness_k2_10:',stats(W))
for c in classj:
    print('class',c['class'],'README-class stats:',stats(c['words']))
