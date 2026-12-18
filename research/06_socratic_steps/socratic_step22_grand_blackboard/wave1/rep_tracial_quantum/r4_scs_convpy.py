
import cvxpy as cp, numpy as np, scipy.sparse as sp
X=cp.Variable((3,3), symmetric=True)
prob=cp.Problem(cp.Minimize(cp.trace(X)), [X >> 0, X[0,0]>=1])
data, chain, inv = prob.get_problem_data(cp.SCS)
print(data.keys())
print('A shape', data['A'].shape, 'b', data['b'], 'c', data['c'])
print('cone', data['cone'] if 'cone' in data else None)
print('A dense:'); print(np.round(data['A'].toarray(),3))
print(data['dims'] if 'dims' in data else '')
print('chain', chain)
