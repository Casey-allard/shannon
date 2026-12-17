import math, numpy as np
from q_lp_general import qlp
from arith_common import *
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
for M in (11,10):
    qlp(2,M,tlim=300,useQ=True,usepos=True,mu=0.018786)
for M in (36,35):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    lams=np.array([(T[j,0]+T[j,1]*e1+T[j,2]*e2)/2 for j in range(T.shape[0])])
    mu=lams[lams>1e-9].min(); print("M",M,"mu",mu,flush=True)
    qlp(3,M,tlim=1200,useQ=True,usepos=True,mu=mu)
    qlp(3,M,tlim=1200,useQ=False,usepos=True,mu=mu)
    qlp(3,M,tlim=1200,useQ=True,usepos=False,mu=mu)