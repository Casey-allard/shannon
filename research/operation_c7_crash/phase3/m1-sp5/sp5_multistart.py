import numpy as np, math, time, json, os
u1=1/(2*math.cos(math.pi/7)); S_LIST=[u1,0.56,0.58,0.60]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s): return np.eye(7)+s*A
def tapply(vec,W,n=5):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
OUT={}
for sv in S_LIST:
    key='%.6f'%sv; W=Wmat(sv); eta=1/(2*(1+2*sv)**5)
    p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
    m5=float(p5@tapply(p5,W,5)); rng=np.random.default_rng(int(1e6*sv)+7)
    seeds=[]
    seeds.append(('uniform',np.ones(7**5)/7**5))
    seeds.append(('product',p5.copy()))
    for sig in [0.05,0.2]:
        q=p5*(1+sig*rng.normal(size=7**5)); q=np.maximum(q,0); q/=q.sum(); seeds.append(('pert%.2f'%sig,q))
    for j in range(4): seeds.append(('dir1_%d'%j, rng.dirichlet(np.ones(7**5))))
    for j in range(2): seeds.append(('dir.2_%d'%j, rng.dirichlet(np.ones(7**5)*0.2)))
    q=np.zeros(7**5); idx=rng.choice(7**5,500,replace=False); q[idx]=1.0/500; seeds.append(('sparse500',q))
    q=np.zeros(7**5); idx=rng.choice(7**5,3000,replace=False); q[idx]=1.0/3000; seeds.append(('sparse3000',q))
    rows=[]
    for nm,p0 in seeds:
        p=p0.copy(); best=1e9; t0=time.time()
        for it in range(1,20001): p=proj(p-eta*2*tapply(p,W,5))
        m=float(p@tapply(p,W,5)); rows.append(dict(name=nm,m=m,diff=m-m5,t=time.time()-t0,supp=int((p>1e-12).sum())))
        print('s %.4f %-10s m %.9f diff %+.3e supp %d t %.1f'%(sv,nm,m,m-m5,rows[-1]['supp'],rows[-1]['t']),flush=True)
    OUT['%.6f'%sv]=dict(m5=m5,rows=rows)
    with open('sp5_multistart.json','w') as f: json.dump(OUT,f,indent=1)
print('DONE')