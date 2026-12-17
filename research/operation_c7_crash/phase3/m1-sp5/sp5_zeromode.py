import numpy as np, math, os, json
BASE=os.path.dirname(os.path.abspath(__file__))
u1=1/(2*math.cos(math.pi/7)); S_LIST=[u1,0.56,0.58,0.60]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(sv): return np.eye(7)+sv*A
z=np.load(os.path.join(BASE,'../../phase1/itgap-proof/minimizers_grid.npz'))
for sv in S_LIST:
    key=('%.6f'%sv)
    p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float)
    p5=np.kron(np.kron(p1,p2),p2)
    S1=np.where(p1>1e-13)[0]; S2=np.where(p2>1e-13)[0]
    S=(S1[:,None,None]*2401 + S2[None,:,None]*49 + S2[None,None,:]).ravel()
    W=Wmat(sv); W2=np.kron(W,W)
    H=np.kron(np.kron(W[np.ix_(S1,S1)],W2[np.ix_(S2,S2)]),W2[np.ix_(S2,S2)])
    k=H.shape[0]; pS=p5[S]
    H1=H.sum(axis=1); s1=H1.sum()
    Am=H.copy(); Am-=H1[:,None]/k; Am-=H1[None,:]/k; Am+=s1/(k*k)
    w,V=np.linalg.eigh(Am)
    v=V[:,0].reshape(len(S1),len(S2),len(S2))
    print('==== s %.6f  zero eig %.2e'%(sv,w[0]))
    # check block structure: compare slices
    print(' slice norms', np.round([np.linalg.norm(v[i]) for i in range(len(S1))],4))
    print(' corr with p2(a)p2(b):', np.corrcoef(v[0].ravel(), (p2[S2][:,None]*p2[S2][None,:]).ravel())[0,1])
    # rank / SVD structure
    u,sq,vt=np.linalg.svd(v[0]); print(' svd vals of block0:', np.round(sq[:5],5))
    # is v equal across S1 blocks?
    for i in range(1,len(S1)): print('   ||v[%d]-v[0]||'%i, np.linalg.norm(v[i]-v[0]), ' ||v[%d]+v[0]||'%i, np.linalg.norm(v[i]+v[0]))
    # does v factorize as outer product? compare to p2-related direction
    # test candidate: variation of p1 marginal (only first block nonzero?) etc.
    # Check inner products with candidates:
    #   a) d = (p1 variation) x p2 x p2 : lie in span of delta_{S1} x p2 x p2
    #   b) exchange last two blocks: v(a,b)-v(b,a)
    anti=(v-v.transpose(0,2,1)).ravel(); sym=(v+v.transpose(0,2,1)).ravel()
    print(' antisym norm %.4f sym norm %.4f'%(np.linalg.norm(anti),np.linalg.norm(sym)))
    print(' v[0] norm %.4f, rowsums: norm %.4f max %.4f'%(np.linalg.norm(v[0]), np.linalg.norm(v[0].sum(1)), np.abs(v[0].sum(1)).max()))
    # check whether v purely depends on a (i.e. constant in b):
    mean_over_b=np.broadcast_to(v.mean(axis=2,keepdims=True),v.shape); print(' const-in-b frac %.4f'%(np.linalg.norm(mean_over_b)/np.linalg.norm(v)))
    # check whether v is block-constant on S1 x (all a,b): 
    mean_over_a=np.broadcast_to(v.mean(axis=1,keepdims=True),v.shape); print(' const-in-a frac %.4f'%(np.linalg.norm(mean_over_a)/np.linalg.norm(v)))
    # evaluate f along flat direction and entropy range
    d=np.zeros(7**5); d[S]=V[:,0]; Hfun=lambda q: float(-(q[q>0]*np.log(q[q>0])).sum())
    ws=float(pS@H@pS); H0=Hfun(pS)
    # find range t: p5+td >=0
    ratios=-pS/(d[S]+1e-300); pos=[r for r in ratios if r>0]; neg=[r for r in ratios if r<0]
    tlo=max(-1e9, min(neg) if neg else -1e9); thi=min(pos) if pos else 1e9
    print(' t range (%.6g, %.6g)'%(tlo,thi))
    for t in [tlo*0.5, tlo*0.9, 0.0, thi*0.5, thi*0.9]:
        q=pS+t*d[S]; q=np.maximum(q,0); q/=q.sum()
        print('   t %.4g  f-m %.2e  H %.6f  Delta %.6f'%(t, float(q@H@q)-ws, Hfun(q), (Hfun(q)+math.log(ws))/5))