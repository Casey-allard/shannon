
import cvxpy as cp, numpy as np, scipy.sparse as sp, scs
X=cp.Variable((3,3), symmetric=True)
prob=cp.Problem(cp.Minimize(cp.trace(X)), [X >> 0, X[0,0]>=1])
data, chain, inv=prob.get_problem_data(cp.SCS)
print('cone dict keys: need construct cone from dims')
print(data['dims'])
d=data['dims']
cone={'z':int(d.zero),'l':int(d.nonneg),'s':list(d.soc) if hasattr(d,'soc') else []}
# cvxpy SCS dims fields
print([a for a in dir(d) if not a.startswith('_')])
