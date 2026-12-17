import numpy as np, math, os, json, time
BASE=os.path.dirname(os.path.abspath(__file__))
u1=1/(2*math.cos(math.pi/7))
S_LIST=[u1,0.56,0.58,0.60]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(sv): return np.eye(7)+sv*A
z=np.load(os.path.join(BASE,'../../phase1/itgap-proof/minimizers_grid.npz'))
res={}
for sv in S_LIST:
    key=('%.6f'%sv)
    p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float)
    S1=np.where(p1>1e-13)[0]; S2=np.where(p2>1e-13)[0]
    p5=np.kron(np.kron(p1,p2),p2)
    S=(S1[:,None,None]*2401 + S2[None,:,None]*49 + S2[None,None,:]).ravel()
    assert len(np.unique(S))==len(S1)*len(S2)**2
    assert p5[S].min()>0
    comp=np.ones(7**5,bool); comp[S]=False
    print('s %.6f |S| %d  p5[S]min %.2e  p5[comp]max %.2e  sum %.12f'%(sv,len(S),p5[S].min(),p5[comp].max(),p5.sum()))
    W=Wmat(sv); W2=np.kron(W,W)
    H=np.kron(np.kron(W[np.ix_(S1,S1)],W2[np.ix_(S2,S2)]),W2[np.ix_(S2,S2)])
    k=H.shape[0]; pS=p5[S]; m=float(pS@(H@pS))
    H1=H.sum(axis=1); s1=H1.sum(); t0=time.time()
    Am=H.copy(); Am-=H1[:,None]/k; Am-=H1[None,:]/k; Am+=s1/(k*k)
    w,V=np.linalg.eigh(Am)
    print('  k %d time %.1fs lowest 12:'%(k,time.time()-t0), np.array2string(w[:12], precision=8, suppress_small=False))
    print('  highest 2:', w[-2:])
    zc=int((np.abs(w)<1e-8).sum()); print('  nzero(<1e-8):',zc)
    if zc>0:
        vv=V[:,0].reshape(len(S1),len(S2),len(S2)); print('   zero block norms:', np.round([np.linalg.norm(vv[i]) for i in range(len(S1))],4))
    res[key]=dict(k=k, eig_low=[float(x) for x in w[:16]], eig_high=[float(x) for x in w[-2:]], nzero=zc)
with open(os.path.join(BASE,'sp5_hessian_dense.json'),'w') as f: json.dump(res,f,indent=1)
print('DONE')