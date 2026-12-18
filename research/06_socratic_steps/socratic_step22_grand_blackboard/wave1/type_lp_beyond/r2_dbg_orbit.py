#!/usr/bin/env python3
import json
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
W=set(map(tuple,json.load(open(CERT+'/witness_k2_10.json'))['words']))
def orbit(rep):
    rep=list(map(tuple,rep)); out=set()
    for swap in [False,True]:
        for s1 in [1,-1]:
            for s2 in [1,-1]:
                for t1 in range(7):
                    for t2 in range(7):
                        for (u,v) in rep:
                            a=(s1*u+t1)%7; b=(s2*v+t2)%7
                            out.add((b,a) if swap else (a,b))
    return out
orbs=[orbit(c['words']) for c in classj]
for i,o in enumerate(orbs):
    print(i,len(o),'W subset',W.issubset(o),'inter',len(W&o))
print('orb0==orb1',orbs[0]==orbs[1],'orb1==orb2',orbs[1]==orbs[2])
for c in classj:
    w=set(map(tuple,c['words'])); print('rep',c['class'],sorted(w), 'in W?', w<=W, 'W in orb?', W<=orbs[c['class']])
