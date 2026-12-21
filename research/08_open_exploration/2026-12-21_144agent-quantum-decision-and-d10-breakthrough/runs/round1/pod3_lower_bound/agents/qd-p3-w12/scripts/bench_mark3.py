import time, numpy as np
D=8; Q=7; N=Q**D; SHAPE=(Q,)*D
rng=np.random.default_rng(1)
pts=rng.integers(0,Q,size=(500,D))
OFF3=np.stack(np.meshgrid(*([np.arange(-1,2)]*D),indexing='ij'),-1).reshape(-1,D).astype(np.int64)
STR=np.array([Q**(D-1-i) for i in range(D)],dtype=np.int64)
for bs in (100,500,1000):
    allowed=np.ones(N,dtype=bool)
    t=time.time()
    for chunk in np.array_split(pts, max(1,500//bs)):
        nc=(chunk[:,None,:]+OFF3[None,:,:])%Q
        idx=(nc*STR).sum(axis=2)
        allowed[idx.ravel()]=False
    print('vectorized marking', len(pts), 'pts', time.time()-t, 'remaining', int(allowed.sum()))
# mark then also test box3 with different implementations
a=np.random.rand(*SHAPE).astype(np.float32)
def box3_roll(a):
    for j in range(D):
        a=np.roll(a,1,axis=j)+a+np.roll(a,-1,axis=j)
    return a
t=time.time(); r=box3_roll(a); print('roll',time.time()-t)
def box3_slice(a):
    orig=a
    for j in range(D):
        idx=[slice(None)]*D
        idx[j]=slice(0,1)
        idxm=[slice(None)]*D
        idxm[j]=slice(-1,None)
        # need shifts: out = a + roll+ + roll-
        left_right = np.concatenate([a.take([Q-1],axis=j), a, a.take([0],axis=j)], axis=j)
        # left_right length Q+2 ; sum three consecutive: positions 0..Q-1,1..Q,2..Q+1
        s=left_right.take(range(0,Q),axis=j)+left_right.take(range(1,Q+1),axis=j)+left_right.take(range(2,Q+2),axis=j)
        a=s
    return a
t=time.time(); r2=box3_slice(a); print('slice concat',time.time()-t, np.allclose(r,r2))
# scipy uniform_filter
try:
    from scipy.ndimage import uniform_filter
    t=time.time(); r3=uniform_filter(a,size=3,mode='wrap')*27; print('uniform_filter',time.time()-t, np.allclose(r,r3,atol=1e-3))
except Exception as e:
    print('scipy err', e)
# float32 exp
t=time.time(); s=1/(1+np.exp(-a)); print('exp f32',time.time()-t)
