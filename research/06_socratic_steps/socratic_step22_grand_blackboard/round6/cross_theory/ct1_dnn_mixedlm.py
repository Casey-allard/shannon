import json, sys
import numpy as np
import cvxpy as cp

W = '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/'
theta = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
u1 = 1/(2*np.cos(np.pi/7))

A7 = np.zeros((7,7))
for i in range(7):
    A7[i,(i+1)%7] = 1.0; A7[i,(i-1)%7] = 1.0
I7 = np.eye(7)
L7 = I7 + u1*A7
Q7 = I7 + A7
M = np.kron(L7, Q7)
Psi = 7 + theta
lam = 1.0/Psi
p = np.load(W + 'spectral_architect/results/w3_best_2_1.npy')
print('n=2 k=1: Psi = 7+theta =', repr(Psi), ' lam =', repr(lam))
print('p: sum', p.sum(), ' energy', repr(float(p@M@p)), ' 1/E', repr(1.0/float(p@M@p)), ' nnz>1e-12', int((p>1e-12).sum()))

def dnn_test(S, name):
    n = S.shape[0]
    P = cp.Variable((n,n), symmetric=True)
    N = cp.Variable((n,n), symmetric=True)
    cons = [P >> 0, N >= 0, P + N == S]
    prob = cp.Problem(cp.Minimize(0), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception as e:
        print(name, 'solver error', type(e).__name__, str(e)[:200]); return None
    st = prob.status
    print(name, 'status =', st)
    if st in ('optimal','optimal_inaccurate') and P.value is not None:
        Pv = np.array(P.value); Nv = np.array(N.value)
        ev = np.linalg.eigvalsh((Pv+Pv.T)/2).min()
        print('   min eig P =', ev, ' min N entry =', Nv.min(), ' res =', np.abs(Pv+Nv-S).max())
        return st, ev, Nv.min()
    return st

S = M - lam*np.ones((49,49))
print('S = M - lam J: min', S.min(), 'max', S.max(), ' eigs min', np.linalg.eigvalsh(S).min())
dnn_test(S, 'DNN mixed-LM (2,1) at lam=1/(7+theta):')

for nm, Mm, l in [('(1,0) L', L7, 1.0/theta), ('(1,1) I+A', Q7, 1.0/3.0)]:
    S1 = Mm - l*np.ones((7,7))
    dnn_test(S1, 'DNN mixed-LM ' + nm + ' at lam=' + repr(l) + ':')

for eps in [1e-5, 1e-3, 1e-2]:
    dnn_test(M - (lam*(1-eps))*np.ones((49,49)), 'DNN mixed-LM (2,1) at lam*(1-%g):'%eps)