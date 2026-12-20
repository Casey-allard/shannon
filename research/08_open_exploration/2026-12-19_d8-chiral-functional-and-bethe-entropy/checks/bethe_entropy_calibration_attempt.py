#!/usr/bin/env python3
"""Calibration test of the naive Bethe functional on the exact d=2 Kraft graph.

State space/pair graph is imported from Theory2/3 campaign.  For the true C5^2
M=5 code {(i,2i)} and for the uniform compatible-edge measure we compute
H1=H(site state), He=H(edge state), h_std=H1-(D/2)He (naive Bethe entropy)
and h_cond=He-H1 (Markov conditional entropy).  The naive entropy is negative
on the actual optimum, so it cannot serve as a valid nonnegative-entropy
certificate without collapsing C5^2 below its true optimum 5.
"""
import sys,json,itertools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'2026-12-19_theory2-theory3-gap-shearer'/'checks'))
import two_site_pair_lp as t
st,pairs,_=t.build(2); S=len(st); P=len(pairs); D=8
def ent(v):
 v=v[v>0]; return float(-np.sum(v*np.log(v)))
def find(s):
 for i,z in enumerate(st):
  if z==s:return i
 raise Exception(s)
def delta(a,b):
 z=(a-b)%5; return z if z<=2 else z-5
code={(i,2*i%5) for i in range(5)}
def stat(x):
 if x in code:return ('M',frozenset({(0,0)}))
 T=set()
 for s in code:
  d=(delta(s[0],x[0]),delta(s[1],x[1]))
  if d!=(0,0) and max(abs(d[0]),abs(d[1]))<=1:T.add(d)
 return ('N',frozenset(T))
m1=np.zeros(S); me=np.zeros(P)
for x in itertools.product(range(5),repeat=2):m1[find(stat(x))]+=1/25
for x in itertools.product(range(5),repeat=2):
 y=((x[0]+1)%5,x[1]); me[pairs.index((find(stat(x)),find(stat(y))))]+=1/25
u1=np.zeros(S); ue=np.ones(P)/P
for k,(i,j) in enumerate(pairs):u1[i]+=1/P
out={}
for label,a,b in [('C5^2_true_code',m1,me),('uniform_compatible_pair',u1,ue)]:
 H1=ent(a);He=ent(b);out[label]={'p_member':float(a[0]),'H1':H1,'He':He,'naive_H1_minus_D_over2_He':float(H1-0.5*D*He),'conditional_He_minus_H1':float(He-H1)}
print(json.dumps(out,indent=1))
(HERE/'bethe_entropy_calibration_attempt.json').write_text(json.dumps(out,indent=1)+'\n')
# also the d2 p-LP bound from the earlier exact LP
print('The linear p-LP bound at d=2 is p=0.5 (|S|<=24.5) from prior campaign.')
