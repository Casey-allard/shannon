
import itertools, numpy as np
V=list(itertools.product(range(7),repeat=2)); z=np.exp(2j*np.pi/7)
x=2*np.cos(np.pi/7); a2=x-1; a3=2*x-x*x; a1={0:1.0,1:0.0,2:a2,3:a3}
a_full=np.array([a1[min(d[0],7-d[0])]*a1[min(d[1],7-d[1])] for d in V])
M=np.array([[z**(xi[0]*d[0]+xi[1]*d[1]) for d in V] for xi in V])
zero=[i for i in range(49) if abs((M@a_full)[i])<1e-8]
Z=np.vstack([M[zero,1:].real, M[zero,1:].imag])
print('zero count',len(zero),'rank Z',np.linalg.matrix_rank(Z,tol=1e-8),'dim',48-np.linalg.matrix_rank(Z,tol=1e-8))
print('zero freq', [V[i] for i in zero][:50])
