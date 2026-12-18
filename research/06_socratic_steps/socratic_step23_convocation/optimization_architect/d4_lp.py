import numpy as np, json, math, time
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
d=4; TH=THETA**d
meta=json.load(open(HERE+'/meta4.json')); ty=meta['ty']; i0=meta['i0']; em=np.array(meta['em'],bool)
G=np.load(HERE+'/G4.npy'); D=np.load(HERE+'/N4.npy')
n=len(ty); print('n',n,'i0',i0,'edges',np.where(em)[0].tolist())
Drows=np.array([m for m in range(n) if m!=i0])
A_ub=-G[Drows]; b_ub=np.zeros(len(Drows))
E=np.eye(n)[i0][None,:]; beq=np.array([1.0])
bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
r=linprog(-np.ones(n),A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=beq,bounds=bounds,method='highs')
print('LP status', r.status, 'value', -r.fun if r.status==0 else None, 'theta^4', TH, 'ratio', (-r.fun/TH if r.status==0 else None))
if r.status==0:
    a=r.x; print('aopt nonzero', [(i,round(float(v),4)) for i,v in enumerate(a) if v>1e-8])
    np.save(HERE+'/aopt4_sum.npy', a)
# check d3 LP reproduction with same code
meta3=json.load(open(HERE+'/meta3.json')); ty3=meta3['ty']; i03=meta3['i0']; em3=np.array(meta3['em'],bool)
G3=np.load(HERE+'/G3.npy'); n3=20
Drows3=np.array([m for m in range(n3) if m!=i03]); E3=np.eye(n3)[i03][None,:]; bounds3=[(0.0,0.0) if em3[i] else (0.0,None) for i in range(n3)]
r3=linprog(-np.ones(n3),A_ub=-G3[Drows3],b_ub=np.zeros(n3-1),A_eq=E3,b_eq=beq,bounds=bounds3,method='highs')
print('d3 LP', -r3.fun if r3.status==0 else r3.message, 'theta^3', THETA**3)