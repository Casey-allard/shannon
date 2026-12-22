#!/usr/bin/env python3
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog, brentq
from entropy_lib import tensor_W, features, OUT
n=3; s=.6; mu=.5047094267657737; target=.9060567803390098
c=-.5*math.log(s); f=np.array([math.exp(-c*a) for a in range(n+1)])
def lp(V):
    Aeq=np.array([[1.0]*(n+1), list(range(n+1)), [a*a for a in range(n+1)]])
    beq=np.array([1.0,mu,mu*mu+V])
    r=linprog(-f,A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*(n+1),method='highs')
    return -r.fun
Vstar=brentq(lambda V: lp(V)-target,.80,1.2)
out=dict(S62_mu=mu,S62_target=target,V_threshold=Vstar,V_actual_S62=.801378198220596,Vmax_universal=9*(.16823647558859142)*(1-.16823647558859142),
         note='If one proves Var_q(a)<=V_threshold at n=3,s=3/5 (both bounds are on a in {0,1,2,3} with mean mu), the LP mgf bound gives RENYI(3/2) at S62; universal mean-only Vmax is too large.')
(OUT/'mgf_variance_threshold.json').write_text(json.dumps(out,indent=1)+'\n')
print(out)
