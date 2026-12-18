import math
from scipy.optimize import brentq
th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); u1=1/(2*math.cos(math.pi/7))
def h2(x): return -x*math.log(x)-(1-x)*math.log(1-x) if 0<x<1 else 0.0
def F(x,s): return h2(x)+x*math.log(2*s)
s0=.6; c=.013203; L=math.log(s0/u1); avg=c/L
x=brentq(lambda x: F(x,s0)-avg,1e-12,0.5); I=L*x
print('integrated IT-GAP c',c,'avg',avg,'x',x,'I',I,'Theta_ub',th*math.exp(-I))

