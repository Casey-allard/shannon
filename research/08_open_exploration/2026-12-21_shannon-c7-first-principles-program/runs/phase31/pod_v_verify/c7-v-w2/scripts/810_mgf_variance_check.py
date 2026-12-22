import math
import numpy as np
from scipy.optimize import linprog,brentq
n=3; mu=.5047094267657737; target=.9060567803390098; s=.6
c=-.5*math.log(s); f=np.array([math.exp(-c*a) for a in range(n+1)])
Aeq=np.array([[1.0]*(n+1), list(range(n+1)), [a*a for a in range(n+1)]])
def lp(V):
    r=linprog(-f,A_eq=Aeq,b_eq=np.array([1.0,mu,mu*mu+V]),bounds=[(0,1)]*(n+1),method='highs')
    assert r.success, r.message
    return -r.fun, r.x
Vstar=brentq(lambda V: lp(V)[0]-target,.80,1.2,xtol=1e-13,rtol=1e-14)
print("mu",mu,"target",target,"s",s,"f",f)
for V in [.25,.5,.8,.801378198220596,Vstar,1.2593966748310863]:
    m,x=lp(V); print("V",V,"max_mgf",m,"x",x)
print("Vstar",Vstar,"Vmax_universal=mu*(3-mu)",mu*(3-mu),"Vactual_S62",.801378198220596)
print("LP max mgf monotone in V? constraints nested; Vstar gives target; Var<=Vstar => mgf<=target conditional on mean mu and a in{0,1,2,3}.")
print("Variance bound at S62/n3 unproved; actual one point .801378< Vstar; universal mean-only Vmax 1.259>Vstar so mean-only LP too weak. No claim of proven variance/Renyi; root phase31 does not cite mgf threshold; carried side artifact.")
