import time, numpy as np
shape=(7,)*8
N=7**8
a=np.random.rand(*shape).astype(np.float32)
def box3(a):
    for j in range(8):
        a=np.roll(a,1,axis=j)+a+np.roll(a,-1,axis=j)
    return a
t=time.time(); r=box3(a); print('float32 3tap', time.time()-t, r.dtype, r.shape, float(r.ravel()[0]))
# in-place-ish with slicing
def box3_fast(a):
    out=a.copy()
    for j in range(8):
        b=np.roll(a,1,axis=j); b+=a; b+=np.roll(a,-1,axis=j)
        a=b
    return a
t=time.time(); r=box3_fast(a); print('float32 3tap b', time.time()-t)
c=(a+1j*a).astype(np.complex64)
def box3c(a):
    for j in range(8):
        a=np.roll(a,1,axis=j)+a+np.roll(a,-1,axis=j)
    return a
t=time.time(); r=box3c(c); print('complex64 3tap', time.time()-t, r.dtype)
z=(a+1j*a).astype(np.complex128)
t=time.time(); r=box3c(z); print('complex128 3tap', time.time()-t, r.dtype)
# sigmoid cost
t=time.time(); s=1/(1+np.exp(-a)); print('exp float32', time.time()-t)
t=time.time(); sc=1/(1+np.exp(-c)); print('exp complex64', time.time()-t)
