import numpy as np,itertools
N=6
V=list(itertools.combinations(range(N),2)); n=len(V)
A=np.zeros((n,n),int)
for i,j in itertools.combinations(range(n),2):
    if set(V[i])&set(V[j]): A[i,j]=A[j,i]=1
ev=np.linalg.eigvalsh(A).round(8)
print('J(6,2) n=15 degree',A.sum(1)[0],'eig',ev.tolist())
print('Hoffman bound',15*(-ev[0])/(A.sum(1)[0]-ev[0]))
# alpha via brute force
for k in range(1,8):
    if not any(all(A[i,j]==0 for i,j in itertools.combinations(S,2)) for S in itertools.combinations(range(n),k)):
        print('alpha',k-1); break
# one-chord component: state (x,c) -> (x+d,c), d in c, emission d; max rho
import math
print('simple chord-offset component rho max',max(abs(1+np.exp(2j*math.pi*k/7)) for k in range(7)))
