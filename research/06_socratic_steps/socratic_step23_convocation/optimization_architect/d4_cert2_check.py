import numpy as np, json, math
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); TH=THETA**4
G=np.load(HERE+'/G4.npy'); D=np.load(HERE+'/N4.npy')
lam=np.load(HERE+'/d4_cert2_lam.npy'); P=np.load(HERE+'/d4_cert2_P.npy'); N=np.load(HERE+'/d4_cert2_N.npy'); S=np.load(HERE+'/d4_cert2_S.npy')
n=35; Dinv=np.diag(1.0/D)
As=np.stack([G@np.diag(a)@G.T for a in S])
M=sum(lam[i]*(As[i]-TH*Dinv) for i in range(len(S)))
print('lam repr', repr(lam.tolist()))
print('lam sum', lam.sum(), 'Pmineig', np.linalg.eigvalsh((P+P.T)/2)[0], 'Nmin', N.min(), 'resid', np.abs(P+N-M).max())
print('S shapes', S.shape, 'a sums', S.sum(1))
print('P diag min', np.diag(P).min(), 'N max', N.max())
print('trace P', np.trace(P), '|N|', np.sum(N))
print('is M symmetric?', np.abs(M-M.T).max())
