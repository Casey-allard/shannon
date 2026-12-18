import numpy as np, math
base='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'
def applyW(p,s,n=5):
    q=p.reshape((7,)*n)
    for ax in range(n):
        q=q+s*(np.roll(q,1,axis=ax)+np.roll(q,-1,axis=ax))
    return q.ravel()
for name in ['dir1','sparse500']:
    S=np.load(base+'sp5_locmin_%s_S.npy'%name); v=np.load(base+'sp5_locmin_%s.npy'%name); v=v/v.sum()
    p=np.zeros(7**5); p[S]=v
    Wp=applyW(p,0.60); m=float(p@Wp); supp=p>1e-14
    print(name,'m',m,'on-support max|Wp-m|',np.abs(Wp[supp]-m).max(),'dual min slack', (Wp-m).min(), 'num dual viol',(Wp<m-1e-10).sum())
