#!/usr/bin/env python3
"""phi(C)=minimum Shannon entropy on 7 symbols with collision C=sum r_j^2.
Enumerates all two-valued extremizers: m<=7 support, k atoms at b>a, m-k at a.
Also H2 bound -ln C and 1-C."""
import math

def phi(C):
    C=float(C)
    if C>=1.0-1e-15: return 0.0
    if C<=1.0/7.0+1e-15: return math.log(7)
    best=float('inf')
    for m in range(1,8):
        # all-equal support m: C=1/m
        if abs(C-1.0/m)<1e-12:
            best=min(best, math.log(m) if m>1 else 0.0)
        for k in range(1,m):
            l=m-k
            val=m*C-1.0
            if val<-1e-14: continue
            if val<0: val=0.0
            d=math.sqrt(val/(k*l))
            a=(1.0-k*d)/m
            b=a+d
            if a<-1e-12 or b<=0: continue
            if a<0: a=0.0
            H=0.0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=l*a*math.log(a)
            if H<best: best=H
    if best==float('inf'):
        # fallback: all-equal or boundary; should not happen in [1/7,1]
        best=-math.log(C) if C>0 else 0.0
    return best

def hdist(vec):
    s=0.0
    for t in vec:
        if t>1e-300: s-=t*math.log(t)
    return s
def collision(vec): return sum(t*t for t in vec)
if __name__=='__main__':
    for C in [1/7,.2,.3,.4,.5,.6,.7,.8,.9,1.0]:
        print(C,phi(C),'H2',-math.log(C),'1-C',1-C)
