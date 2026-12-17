import numpy as np, math, json
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s):
    W=np.eye(7)+s*A; return np.kron(W,W)
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
sstar=0.5635461759667169
def formula(S,s):
    W=Wmat(s); WS=W[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S))); m=1.0/u.sum()
    p=np.zeros(49); p[S]=m*u
    return p,m
def vals(s):
    S=S56 if s<sstar else S58
    p,m=formula(S,s); q=p[p>0]; H=float(-(q*np.log(q)).sum())
    return m,H,(H+math.log(m))/2
ss=np.linspace(u1,0.6,2001)
M=np.array([vals(s)[0] for s in ss]); D=np.array([vals(s)[2] for s in ss])
# concavity of m: second divided difference
d1=np.diff(M)/np.diff(ss); print('max slope increase of m:', (np.diff(d1)).max(), 'at', ss[np.argmax(np.diff(d1))+1])
# log concavity margin: d/ds of slope of log m ; second difference
lv=np.log(M); dl=np.diff(lv)/np.diff(ss); print('max slope increase of log m:', (np.diff(dl)).max(), 'at', ss[np.argmax(np.diff(dl))+1])
print('min of curvature of log m (5pt):', np.min(np.diff(dl)))
# at endpoints of window values of (log m)''
for i in [0,1,500,1000,1500,2000]:
    print('i',i,'s',ss[i],'m',M[i],'D',D[i],'dv',dl[min(i,len(dl)-1)])
# random-start check at .58 and .6: does anything beat formula?
def applyW(p,s):
    q=p.reshape(7,7); W=np.eye(7)+s*A; return (W@q@W.T).ravel()
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(p,s,iters=20000):
    eta=1.0/(2*(1+2*s)**2); y=p.copy(); t=1.0
    for it in range(iters):
        gy=applyW(y,s); pn=proj_simplex(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p); p=pn; y=yn; t=tn
        if np.abs(pn-y).max()<1e-14: break
    return p
rng=np.random.default_rng(0)
for s in [0.58,0.60]:
    best=1e9
    for trial in range(30):
        p0=rng.dirichlet(np.ones(49))
        p=minquad(p0,s); v=float(p@applyW(p,s))
        best=min(best,v)
    print('s',s,'formula m',vals(s)[0],'random-start best',best,'diff',best-vals(s)[0])

