#!/usr/bin/env python3
# Exact Sturm positivity certificate for C1(s)=P(s)/Q(s) on the n=2 branch intervals.
import pickle, sympy as sp, pathlib, math
from fractions import Fraction
HERE=pathlib.Path(__file__).resolve().parent
s=sp.symbols('s')

def load(nm,file):
    z=pickle.load(open(HERE/file,'rb')); T=z['T']; rec=z['rec']
    P=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[:T+1]))
    Q=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[T+1:]))
    return T, sp.Poly(sp.cancel(P),s), sp.Poly(sp.cancel(Q),s)

spec=[('S21','c1_crt60_S21.pkl',sp.Rational(5549,10000),sp.Rational(5636,10000)),
      ('S20','c1_crt20_S20.pkl',sp.Rational(5635,10000),sp.Rational(3,5))]
for nm,fn,lo,hi in spec:
    T,P,Q=load(nm,fn)
    print('==',nm,'T',T,'degP',P.degree(),'degQ',Q.degree(),flush=True)
    g=sp.gcd(P.as_expr(),Q.as_expr()); print('gcd',g,flush=True)
    # normalize sign by midpoint denominator
    mid=(lo+hi)/2
    if Q.eval(mid)<0: P=-P; Q=-Q; print('flipped sign to make Q>0',flush=True)
    print('Q(mid)',float(Q.eval(mid)),'P(mid)/Q(mid)',sp.N(P.eval(mid)/Q.eval(mid),20),flush=True)
    print('at lo',sp.N(P.eval(lo)/Q.eval(lo),20),'at hi',sp.N(P.eval(hi)/Q.eval(hi),20),flush=True)
    print('P(lo)==0?',P.eval(lo)==0,'P(hi)==0?',P.eval(hi)==0,'Q(lo)==0?',Q.eval(lo)==0,'Q(hi)==0?',Q.eval(hi)==0,flush=True)
    print('num roots P in (lo,hi):',P.count_roots(lo,hi),flush=True)
    print('num roots Q in (lo,hi):',Q.count_roots(lo,hi),flush=True)
    # independent numeric sample positivity
    import numpy as np
    bg=np.linspace(float(lo),float(hi),2001); vals=[float(P.eval(sp.Rational(float(x)).limit_denominator(10**6))/Q.eval(sp.Rational(float(x)).limit_denominator(10**6))) for x in bg]
    print('grid min',min(vals),'max',max(vals),flush=True)
