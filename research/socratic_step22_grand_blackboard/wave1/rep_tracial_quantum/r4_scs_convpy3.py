
import cvxpy as cp, numpy as np, scipy.sparse as sp, scs
X=cp.Variable((3,3), symmetric=True)
prob=cp.Problem(cp.Minimize(cp.trace(X)), [X >> 0, X[0,0]>=1])
data, chain, inv=prob.get_problem_data(cp.SCS)
d=data['dims']
print('zero',d.zero,'nonneg',d.nonneg,'psd',d.psd,'soc',d.soc)
cone={'z':int(d.zero),'l':int(d.nonneg),'s':[int(x) for x in d.psd]}
sol=scs.solve(data,cone,verbose=False)
print(sol['info']['status'], sol['info'].get('pobj'), sol['x'])
