#!/usr/bin/env python3
"""Exact rational Q verification: uniform p=1/49 on H={x0+2x1+3x2=0} is KKT at n=3,s=3/5
with m=179/6125, on-support Wp=m exactly for all x in H, off-support Wp>=m exactly."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from entropy_lib import states, OUT
S=states(3); H=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; Hs=set(H)
s=F(3,5); p=F(1,49)
def w(x,y):
    a=0
    for u,v in zip(S[x],S[y]):
        d=(u-v)%7
        if d in (1,6): a+=1
        elif d!=0: return F(0),0
    return s**a,a
m=F(0); on=[]
for x in H:
    acc=sum((p*w(x,y)[0] for y in H),F(0)); on.append(acc)
assert len(set(on))==1
m=on[0]
assert m==F(179,6125),(m,F(179,6125))
off=min(sum((p*w(z,y)[0] for y in H),F(0))-m for z in range(343) if z not in Hs)
E_num=F(0); E2_num=F(0)
for x in H:
    for y in H:
        ww,a=w(x,y)
        if ww: E_num+=p*p*ww*a; E2_num+=p*p*ww*a*a
lam=E_num/m; E2=E2_num/m
out=dict(s='3/5',m_num=m.numerator,m_den=m.denominator,m_float=float(m),on_support_uniform=len(set(on))==1,
         off_support_min_slack_num=off.numerator,off_support_min_slack_den=off.denominator,off_support_min_slack_float=float(off),
         E_num=lam.numerator,E_den=lam.denominator,E_float=float(lam),Lambda_float=float(lam/3),E2_float=float(E2))
print(out)
(OUT/'hyperplane_exact_3over5.json').write_text(json.dumps(out,indent=1)+'\n')
