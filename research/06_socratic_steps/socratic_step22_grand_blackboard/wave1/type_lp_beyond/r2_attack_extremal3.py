#!/usr/bin/env python3
"""Check whether witness_k2_10 is in the class-2 Aut orbit and whether |S.S| is orbit-invariant."""
import json, itertools
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
W=set(map(tuple,json.load(open(CERT+'/witness_k2_10.json'))['words']))
def mul(a,b): return ((a[0]*b[0]+3*a[1]*b[1])%7,(a[0]*b[1]+a[1]*b[0])%7)
def stats(S):
    S=set(S); return len(set(mul(a,b) for a in S for b in S))
def orbit(rep):
    rep=list(map(tuple,rep)); out=set()
    # D7 on Z7: x -> s*x + t (s=+-1) per coordinate; plus swap coords.
    for swap in [False,True]:
        for s1 in [1,-1]:
            for s2 in [1,-1]:
                for t1 in range(7):
                    for t2 in range(7):
                        for (u,v) in rep:
                            a=(s1*u+t1)%7; b=(s2*v+t2)%7
                            out.add((b,a) if swap else (a,b))
    return out
for c in classj:
    orb=orbit(c['words']); print('class',c['class'],'orbit size',len(orb),'witness in orbit?', W.issubset(orb), 'overlap',len(W&orb))
    prods=set(stats([tuple(w) for w in S]) for S in [] )
# compute |S.S| distribution within each orbit (sample all images of rep)
for c in classj:
    orb=orbit(c['words']); vals={}
    for code in orb:
        # translate back to rep? use full set as code
        v=stats(code); vals[v]=vals.get(v,0)+1
    print('class',c['class'],'prodset distribution over orbit',dict(list(vals.items())[:20]),'nvals',len(vals))
