import numpy as np
rng=np.random.default_rng(0)
u1=1/(2*np.cos(np.pi/7))
def LQ(n=7):
    A=np.zeros((n,n));
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=1
    return np.eye(n)+u1*A, np.eye(n)+A
L,Q=LQ()

def apply_kron(v, mats):
    # v is vector of shape (7,)*d; apply mats[i] along axis i
    d=len(mats); t=v.reshape((7,)*d)
    for i,m in enumerate(mats):
        t=np.tensordot(m, t, axes=([1],[i]))
        t=np.moveaxis(t,0,i)
    return t.reshape(-1)

def qform(p, d, k):
    mats=[L if i<d-k else Q for i in range(d)]
    return p @ apply_kron(p, mats)

for d in [2,3]:
  N=7**d
  worst=1e9; worstp=None; nviol=0
  for t in range(200):
    p=rng.dirichlet(np.ones(N))
    vals=[qform(p,d,k) for k in range(d+1)]
    for k in range(1,d):
        r=vals[k]**2/(vals[k-1]*vals[k+1])
        if r<worst: worst=r; worstp=(t,k,vals)
        if r<1-1e-12: nviol+=1
  print('d',d,'pointwise logconcavity: min ratio',worst,'nviol',nviol)
  if worst<1: print('worst info',worstp[0],worstp[1],worstp[2])