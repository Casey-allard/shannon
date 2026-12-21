import time, numpy as np
D=8; Q=7; N=Q**D; SHAPE=(Q,)*D
rng=np.random.default_rng(1)
pts=rng.integers(0,Q,size=(500,D))
# method A: np.ix_ with 3-index lists
allowed=np.ones(SHAPE,dtype=bool)
t=time.time()
for p in pts:
    idx=tuple(np.array([(x-1)%Q,x,(x+1)%Q]) for x in p)
    allowed[np.ix_(*idx)]=False
print('np.ix_ 500',time.time()-t, 'remaining',int(allowed.sum()))
# method B: slices with roll of allowed? no
# method C: accumulate batch and box sum
allowed=np.ones(N,dtype=bool).reshape(SHAPE)
cand=np.zeros(SHAPE,dtype=np.float32)
flat=(pts[:,0]*7**7+pts[:,1]*7**6+pts[:,2]*7**5+pts[:,3]*7**4+pts[:,4]*7**3+pts[:,5]*7**2+pts[:,6]*7+pts[:,7])
cand.reshape(-1)[flat]=1.0
def box3(a):
    for j in range(8):
        a=np.roll(a,1,axis=j)+a+np.roll(a,-1,axis=j)
    return a
t=time.time(); cov=box3(cand); print('box3 batch 500', time.time()-t)
A=allowed.reshape(-1); C=cov.reshape(-1)
A &= (C<0.5)
print('remaining',int(A.sum()))
# method D: flat indices computed vectorized for batch: nc = (pts[:,None,:]+OFF3[None,:,:])%Q ; flat=... ; allowed.reshape(-1)[flat]=False
OFF3=np.stack(np.meshgrid(*([np.arange(-1,2)]*D),indexing='ij'),-1).reshape(-1,D).astype(np.int64)
STR=np.array([Q**(D-1-i) for i in range(D)],dtype=np.int64)
allowed=np.ones(SHAPE,dtype=bool)
t=time.time()
for chunk in np.array_split(pts, 10):
    nc=(chunk[:,None,:]+OFF3[None,:,:])%Q
    idx=(nc*STR).sum(axis=2)
    allowed[idx.ravel()]=False
print('vectorized chunks 500',time.time()-t,'remaining',int(allowed.sum()))
# method E: one shot all 500= 500*6561=3.3M indices
allowed=np.ones(SHAPE,dtype=bool)
t=time.time()
nc=(pts[:,None,:]+OFF3[None,:,:])%Q
idx=(nc*STR).sum(axis=2)
allowed[idx.ravel()]=False
print('one shot 500',time.time()-t,'remaining',int(allowed.sum()))
