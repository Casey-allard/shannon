import numpy as np, json, math
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); TH=THETA**4
meta=json.load(open(HERE+'/meta4.json')); i0=meta['i0']; em=np.array(meta['em'],bool); n=35
G=np.load(HERE+'/G4.npy'); D=np.load(HERE+'/N4.npy')
S=np.load(HERE+'/d4_cert_S.npy'); lam=np.load(HERE+'/d4_cert_lam.npy'); P=np.load(HERE+'/d4_cert_P.npy'); N=np.load(HERE+'/d4_cert_N.npy')
Drows=np.array([m for m in range(n) if m!=i0])
print('lam', lam); print('support', np.where(lam>1e-6)[0], lam[lam>1e-6])
print('lambda sum', lam.sum())
for i,a in enumerate(S):
    print(i,'a_i0',round(float(a[i0]),6),'min a',float(a.min()),'min Ga (non-i0)',round(float((G[Drows]@a).min()),12),'edge max',float(a[em].max()) if em.any() else 0)
print('P mineig', np.linalg.eigvalsh((P+P.T)/2)[0], 'N min', N.min())
M=sum(lam[i]*(G@np.diag(S[i])@G.T-TH*np.diag(1.0/D)) for i in range(len(S)))
print('resid |P+N-M|', np.abs(P+N-M).max(), 'P sym', np.abs(P-P.T).max(), 'N sym', np.abs(N-N.T).max())
triv=[i for i in range(n) if np.allclose(G[i],1.0)]
q=np.zeros(n); q[triv[0]]=1.0; K=(q@G)**2
print('triv row',triv,'K@a0',float(K@S[0]),'theta4',TH,'Dtriv',D[triv[0]])
print('D values', D.astype(int))
print('q^T Dinv q at triv', float((q**2/D).sum()))
print('sum D', D.sum())
print('min eig M', np.linalg.eigvalsh(M)[0], 'max eig N', N.max())
