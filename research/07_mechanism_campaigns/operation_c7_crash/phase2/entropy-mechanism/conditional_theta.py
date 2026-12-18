import math
from scipy.optimize import brentq
th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); u1=1/(2*math.cos(math.pi/7))
def h2(x): return -x*math.log(x)-(1-x)*math.log(1-x) if 0<x<1 else 0.0
def F(x,s): return h2(x)+x*math.log(2*s)
for s0 in [0.56,0.60]:
  for c in [0.14164,0.181535,0.215676]:
    x=brentq(lambda x: F(x,s0)-c,1e-12,0.5)
    I=x*math.log(s0/u1)
    print('s0',s0,'c',c,'x',round(x,5),'I',round(I,5),'Theta_ub',round(th*math.exp(-I),5))

