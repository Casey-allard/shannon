import json, numpy as np, cvxpy as cp
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']; D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
lam=0.750943
y=cp.Variable(10)
cons=[y>=0, cp.sum(y)==1, (P.T-lam*np.eye(10))@y>=0]
pr=cp.Problem(cp.Minimize(cp.sum(cp.multiply(y,y)/D)), cons)
try:
    pr.solve(solver='CLARABEL')
    print('status',pr.status,'val',pr.value)
except Exception as e: print('err',e)
# feasible check with known y from random search
yv=np.array([4.4e-4,1e-5,5.5e-4,5.6e-4,5.55e-3,4.971e-1,1.5e-4,3.7e-4,3e-5,4.9524e-1])
print('feasible?',np.min((P.T-lam*np.eye(10))@yv), 'sum',yv.sum(), 'Q',np.sum(yv**2/D))
