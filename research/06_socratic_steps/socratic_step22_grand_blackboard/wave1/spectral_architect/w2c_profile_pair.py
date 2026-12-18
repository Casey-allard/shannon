import json, numpy as np
from scipy.optimize import minimize_scalar
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']; D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
i,j=5,9
def B(t):
    y=np.zeros(10); y[i]=t; y[j]=1-t
    lam=min((P.T@y)[i]/t, (P.T@y)[j]/(1-t))
    Q=t*t/D[i]+(1-t)**2/D[j]
    return (1-s)/(lam-s)/Q
r=minimize_scalar(lambda t: B(t), bounds=(0.05,0.95), method='bounded', options=dict(xatol=1e-12))
print('1D pair optimum',r.fun,'t',r.x)
y=np.zeros(10); y[i]=r.x; y[j]=1-r.x
print('lambda',np.min((P.T@y)[y>0]/y[y>0]),'Deff',1/np.sum(y*y/D))
print('claimed 21.9758, our 18.0482; improvement %.3f'%(21.97583682974007/r.fun))
