import numpy as np, math
np.set_printoptions(precision=6, suppress=True, linewidth=220)
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    for j in range(49):
        d=np.abs(digits[i]-digits[j]); d=np.minimum(d,7-d); a[i,j]=np.sum(d==1)

for s,S in [(u1,S56),(0.58,S58),(0.6,S58)]:
    WW=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=WW[np.ix_(S,S)]; ns=len(S); ones=np.ones(ns)
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    ps=p[S]
    Q=(p[:,None]*p[None,:]*WW)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(WW*a).dot(p)/m; hS=h[S]; uvec=hS-E
    varh=float(np.sum(ps*uvec**2))
    K=(ps[None,:]*WS)/m
    sp=np.sqrt(ps); Ks=sp[:,None]*K/sp[None,:]
    ev,vec=np.linalg.eigh((Ks+Ks.T)/2)
    coef=(vec.T@(sp*uvec))**2
    print('\n=== s=%.4f: varh=%.5f Kuu=%.5f Kuu/varh=%.4f'%(s,varh,float(np.sum(ps*uvec*(K@uvec))),float(np.sum(ps*uvec*(K@uvec)))/varh))
    print('eigenvalues ascending:',np.round(ev,4))
    print('weights on eigvecs (sorted by ev):',np.round(coef/varh,4))
    print('top weights:',[(round(float(ev[i]),4),round(float(coef[i]/varh),4)) for i in np.argsort(-coef)[:10]])
    print('u values:',np.round(uvec,3))
    print('h range',hS.min(),hS.max(),'std',np.sqrt(varh))
