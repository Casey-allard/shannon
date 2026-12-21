#!/usr/bin/env python3
"""Independent recomputation of w3's improved conditional bounds:
TRMI(1/8): F_s(x)+beta*x*ln(1/s) >= beta*L1(s) -> x_beta(s); integrate x/s.
EOH: F_s(x)=c*sqrt(x) -> x0(s); integrate x0/s.
"""
import json, math
from scipy.optimize import brentq
from scipy.integrate import quad
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); U1=1/(2*math.cos(math.pi/7))
def h2(x):
    if x<=0 or x>=1: return 0.0
    return -x*math.log(x)-(1-x)*math.log(1-x)
def F(s,x): return h2(x)+x*math.log(2*s)
# n=1 exact Branch A/B m1
def m1(s):
    if s<=(math.sqrt(5)-1)/2: return (1+s-s*s)/(5-s-s*s)
    return (1+s)/(4+2*s)
out={"theta":THETA,"u1":U1}
for label,beta,c in [("TRMI_1_8",0.125,None),("TRMI_1_7",1/7,None),("EOH",None,0.45)]:
    if beta is not None:
        def xb(s):
            L1=-math.log(m1(s))
            hi=2*s/(1+2*s)
            # G(x)=F(s,x)+beta*x*ln(1/s)-beta*L1 ; find root in (0,hi); G(0)<=0? check endpoints
            def G(x): return F(s,x)+beta*x*math.log(1/s)-beta*L1
            # G is concave? h2(x)+x*(const); likely crosses once upward then down; choose smallest positive root
            # find sign change on fine grid, return first root where G>=0 after
            N=2000
            prev=None; root=None
            for i in range(1,N+1):
                x=hi*i/N; g=G(x)
                if prev is not None and prev[1]<=0 and g>0:
                    root=brentq(G,prev[0],x,xtol=1e-15,rtol=1e-15); break
                prev=(x,g)
            if root is None:
                # maybe G(0)>0; return 0
                root=0.0 if G(hi)<1e3 else hi
            return root
        x1=xb(U1); x2=xb(0.6)
        integ,err=quad(lambda s: xb(s)/s,U1,0.6,epsabs=1e-11,epsrel=1e-10,limit=200)
        out[label]={"x_at_u1":x1,"x_at_3over5":x2,"integral":integ,"quad_err":err,
                    "conditional_Theta_bound":THETA*math.exp(-integ)}
    else:
        def x0(s):
            hi=2*s/(1+2*s)
            def G(x): return F(s,x)-c*math.sqrt(x)
            # largest root (smallest root? F>=c sqrt x for x>=x0 where x0 is smaller or larger root?)
            N=2000; roots=[]
            prev=None
            for i in range(1,N+1):
                x=hi*i/N; g=G(x)
                if prev is not None and prev[1]*g<0:
                    roots.append(brentq(G,prev[0],x,xtol=1e-15,rtol=1e-15))
                prev=(x,g)
            # choose root where G becomes positive (F>=c sqrt x)
            for r in roots:
                xx=min(hi,r+1e-9)
                if G(xx)>=-1e-12: return r
            return 0.0 if G(hi)>=0 else hi
        xa=x0(14/25); xb_=x0(0.6)
        integ,err=quad(lambda s: x0(s)/s,14/25,0.6,epsabs=1e-11,epsrel=1e-10,limit=200)
        out[label]={"x0_at_14over25":xa,"x0_at_3over5":xb_,"integral":integ,"quad_err":err,
                    "conditional_Theta_bound":THETA*math.exp(-integ)}
print(json.dumps(out,indent=2))
