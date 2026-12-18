import json, numpy as np, cvxpy as cp
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']; D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
for lam in [0.6,0.7,0.7509430201204985,0.8,0.9,1.0]:
    y=cp.Variable(10); obj=cp.sum_squares(cp.multiply(y,1.0/np.sqrt(D)))
    cons=[y>=0, cp.sum(y)==1, (P.T-lam*np.eye(10))@y>=0]
    pr=cp.Problem(cp.Minimize(obj),cons)
    try:
        pr.solve(solver='CLARABEL'); print(lam, pr.status, pr.value)
    except Exception as e: print(lam,'ERR',str(e)[:200])
