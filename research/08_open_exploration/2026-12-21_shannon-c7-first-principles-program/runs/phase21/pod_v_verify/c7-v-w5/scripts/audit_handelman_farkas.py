import json,numpy as np,os
base='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/'
A=np.load(base+'handel586_A140.npy'); q=np.load(base+'handel586_q140.npy')
d=json.load(open(base+'02_handelman586.json')); y=np.array(d['farkas']['y'])
print('A',A.shape,'q',q.shape,'q range',q.min(),q.max(),'A range',A.min(),A.max())
print('y len',len(y),'norm',np.linalg.norm(y),'At y min',np.min(A.T@y),'q.y',float(q@y))
print('reported min_ATy',d['farkas']['min_ATy'],'reported q.y',d['farkas']['q_dot_y'])
# feasibility check via scipy linprog
from scipy.optimize import linprog
res=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=q,bounds=[(0,None)]*A.shape[1],method='highs'); print('primal status',res.status,res.success,res.message)
# tolerance-perturbed feasibility (allow tiny violation)
for eps in (0.0,1e-10,1e-8,1e-6):
 r=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=q+eps,bounds=[(0,None)]*A.shape[1],method='highs'); print('rhs+eps',eps,r.status,r.success)
# rank A/q augmented
print('rank A',np.linalg.matrix_rank(A,tol=1e-9),'rank [A q]',np.linalg.matrix_rank(np.hstack([A,q[:,None]]),tol=1e-9))
