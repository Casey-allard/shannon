import json, numpy as np, cvxpy as cp
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']; D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
best=(1e9,None,None)
for lam in np.linspace(s+0.01,1.0,120):
    y=cp.Variable(10)
    obj=cp.sum_squares(cp.multiply(y, 1.0/np.sqrt(D)))
    cons=[y>=0, cp.sum(y)==1, (P.T-lam*np.eye(10))@y>=0]
    pr=cp.Problem(cp.Minimize(obj), cons)
    try: pr.solve(solver='CLARABEL')
    except Exception: continue
    if pr.status not in ('optimal','optimal_inaccurate') or pr.value is None: continue
    B=(1-s)/(lam-s)/float(pr.value)
    if B<best[0]: best=(B,lam,np.asarray(y.value).copy())
print('cvxpy envelope best',best[0],'lam',best[1])
yy=best[2]; print('y',np.round(yy,5)); print('lam check',np.min(P.T@yy/yy),'Deff',1/np.sum(yy**2/D))
json.dump(dict(best=float(best[0]),lam=float(best[1]),y=yy.tolist()), open('results/w2_profile_envelope.json','w'), indent=1)
