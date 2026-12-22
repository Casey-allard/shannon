#!/usr/bin/env python3
"""Rigorous rational interval arithmetic with certified exp/log (Fraction endpoints).
No external libraries; conservative Taylor enclosures.
"""
from fractions import Fraction as F

class IV:
    __slots__ = ('lo','hi')
    def __init__(self, lo, hi=None):
        lo = F(lo) if not isinstance(lo, F) else lo
        hi = lo if hi is None else (F(hi) if not isinstance(hi, F) else hi)
        if lo > hi: raise ValueError('bad interval')
        self.lo = lo; self.hi = hi
    def __repr__(self): return f'IV({float(self.lo):.15g},{float(self.hi):.15g};w={float(self.hi-self.lo):.2e})'
    def width(self): return self.hi-self.lo
    def __add__(self,o):
        o=o if isinstance(o,IV) else IV(o); return IV(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return IV(-self.hi,-self.lo)
    def __sub__(self,o):
        o=o if isinstance(o,IV) else IV(o); return IV(self.lo-o.hi,self.hi-o.lo)
    def __rsub__(self,o): return IV(o)-self
    def __mul__(self,o):
        o=o if isinstance(o,IV) else IV(o)
        vals=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi]
        return IV(min(vals),max(vals))
    __rmul__=__mul__
    def inv(self):
        if self.lo>0:
            return IV(1/self.hi,1/self.lo)
        if self.hi<0:
            return IV(1/self.hi,1/self.lo)
        raise ZeroDivisionError('interval contains zero')
    def __truediv__(self,o):
        o=o if isinstance(o,IV) else IV(o); return self*o.inv()
    def __rtruediv__(self,o): return IV(o)/self
    def __pow__(self,n):
        if not isinstance(n,int) or n<0: raise ValueError
        if n==0: return IV(1)
        # nonnegative interval power: monotone; handle even/odd generally
        if n%2==0:
            if self.lo>=0: return IV(self.lo**n,self.hi**n)
            if self.hi<=0: return IV(self.hi**n,self.lo**n)
            return IV(F(0),max(self.lo**n,self.hi**n))
        return IV(self.lo**n,self.hi**n)

ZERO=IV(0); ONE=IV(1)

def _atanh_log_unit(y, N=7):
    # log(y), y in [1,2); z=(y-1)/(y+1) in [0,1/3]
    z=(y-1)/(y+1)
    s=F(0); zp=z
    for n in range(N):
        s += zp/(2*n+1)
        zp *= z*z
    # remainder <= 2 z^(2N+1)/((2N+1)(1-z^2))
    rem=2*(z**(2*N+1))/((2*N+1)*(1-z*z)) if z>0 else F(0)
    return IV(2*s,2*s+rem)

_LN2=None
def ln2_iv(N=10):
    global _LN2
    if _LN2 is None:
        z=F(1,3); s=F(0); zp=z
        for n in range(N):
            s += zp/(2*n+1); zp *= z*z
        rem=2*(z**(2*N+1))/((2*N+1)*(1-z*z))
        _LN2=IV(2*s,2*s+rem)
    return _LN2

def ln_single(x, N=7):
    # x positive Fraction
    if x==1: return IV(0)
    k=0; y=x
    while y>=2: y/=2; k+=1
    while y<1: y*=2; k-=1
    ly=_atanh_log_unit(y,N)
    if k==0: return ly
    l2=ln2_iv()
    return ly + (l2*k)

def ilog(x, N=7):
    # x IV positive; log monotone
    if x.lo<=0: raise ValueError('log nonpositive')
    a=ln_single(x.lo,N); b=ln_single(x.hi,N)
    return IV(a.lo,b.hi)

def exp_pos_single(x, N=8):
    # x>=0 Fraction; exp(x)
    if x==0: return IV(1)
    m=0; t=x
    while t>F(1,2):
        t/=2; m+=1
    s=F(0); term=F(1)
    for k in range(N+1):
        if k>0: term=term*t/k
        s+=term
    # e^t <= 1/(1-t) for t<1; t<=1/2
    upper=s + (t**(N+1))/F(__import__('math').factorial(N+1)) * F(1)/(1-t)
    # if m==0, actual exp(x)=exp(t); upper bound above uses remainder bound; lower s; okay
    lo=s; hi=upper
    # raise to (2^m): exp(x)=exp(t)^(2^m)
    for _ in range(m):
        lo=lo*lo; hi=hi*hi
    return IV(lo,hi)

def exp_single(x, N=8):
    if x==0: return IV(1)
    if x<0:
        e=exp_pos_single(-x,N); return e.inv()
    return exp_pos_single(x,N)

def iexp(x, N=8):
    a=exp_single(x.lo,N); b=exp_single(x.hi,N)
    return IV(a.lo,b.hi)

def dec(x, nd=18):
    # decimal approximation of Fraction
    if isinstance(x,IV): return [dec(x.lo,nd),dec(x.hi,nd)]
    return f'{float(x):.{nd}g}'
