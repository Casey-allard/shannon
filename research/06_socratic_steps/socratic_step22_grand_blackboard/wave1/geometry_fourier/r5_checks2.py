#!/usr/bin/env python3
# Round-5 extra: (i) tight cone {0,6,9} of the d=2 theta-ceiling inequality;
# (ii) quotient-consistent twisted C14 SDP = 2*theta(C7).
import numpy as np, json, itertools
import cvxpy as cp
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
CH='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy'
THETA=3.3176672073940954
G=np.load(CH+'/r4_G_matrix.npy'); V=np.load(CH+'/r4_lp_vertices.npy')
j=json.load(open(CH+'/r4_lp_vertices.json')); free=j['free']; i0=j['i0']; edges=j['edges']
A=np.zeros((len(V),10)); A[:,free]=V; A[:,i0]=1.0; A[:,edges]=0.0
D=np.array([4.,4.,4.,8.,8.,8.,1.,4.,4.,4.]); th2=THETA**2
res={}
for supp in [(0,6),(0,9),(6,9),(0,6,9)]:
    worst=0.0
    for tup in itertools.product(range(1,20), repeat=len(supp)):
        q=np.zeros(10); q[list(supp)]=tup; q=q/q.sum()
        k=(q@G)**2; b=q@np.diag(1/D)@q; v=(A@k).max()/b
        worst=max(worst,v) if False else worst
    # just random grid instead
    rng=np.random.default_rng(1); mn=1e9; mx=0
    for _ in range(20000):
        w=rng.dirichlet(np.ones(len(supp))); q=np.zeros(10); q[list(supp)]=w
        k=(q@G)**2; b=q@np.diag(1/D)@q; v=(A@k).max()/b; mn=min(mn,v); mx=max(mx,v)
    print('support',supp,'min',mn,'max',mx,'theta2',th2)
    res[str(supp)]={'min':float(mn),'max':float(mx)}
# quotient-consistent twisted SDP: X=[[B,B],[B,B]]; tr X=1 -> tr B=1/2; edges zero; max sum X
# equivalent to C7 theta on B with tr B=1/2: max 2 sum B = 2*sum with tr=1? sum B with tr 1/2 = theta/2 -> 2* = theta
B=cp.Variable((7,7), symmetric=True)
cons=[B>>0, cp.trace(B)==0.5]
for i in range(7):
    cons.append(B[i,(i+1)%7]==0)
prob=cp.Problem(cp.Maximize(2*cp.sum(B)),cons); prob.solve(solver=cp.CLARABEL)
print('quotient-consistent twisted SDP value =', prob.value, ' 2*theta(C7)=',2*THETA)
res['quotient_twisted']=float(prob.value); res['two_theta']=2*THETA
json.dump(res, open(HERE+'/r5_checks2.json','w'), indent=1)
print('saved')