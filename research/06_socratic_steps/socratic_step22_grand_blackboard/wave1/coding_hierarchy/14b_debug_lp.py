import json, itertools, numpy as np
X=list(itertools.product(range(7),repeat=2)); N=49
def typ(diff): return tuple(sorted((min(a%7,(-a)%7) for a in diff), reverse=True))
types=sorted(set(typ((a,b)) for a in range(7) for b in range(7)), reverse=True)
tid={t:i for i,t in enumerate(types)}; T=len(types)
A=np.zeros((T,N,N))
for i,x in enumerate(X):
    for j,y in enumerate(X):
        A[tid[typ(((x[0]-y[0])%7,(x[1]-y[1])%7))],i,j]=1.0
words=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json'))['words']
S=[tuple(w) for w in words]; M=len(S)
a=np.zeros(T)
for u in S:
    for v in S:
        a[tid[typ(((u[0]-v[0])%7,(u[1]-v[1])%7))]]+=1.0
a_norm=a/M
print('a0:', a_norm[tid[(0,0)]], 'sum a:', a_norm.sum(), 'M=',M)
Xa=sum(a_norm[i]*A[i] for i in range(T))
ev=np.linalg.eigvalsh((Xa+Xa.T)/2)
print('Xa eig min/max', ev[0], ev[-1])
print('edge a:', a_norm[tid[(1,0)]], a_norm[tid[(1,1)]])
print('a:', np.round(a_norm,4).tolist())