import numpy as np, math
np.set_printoptions(precision=10, suppress=True)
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

def stats(s,S):
    WW=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=WW[np.ix_(S,S)]; ns=len(S); ones=np.ones(ns)
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    Q=(p[:,None]*p[None,:]*WW)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E; VE=Var-E
    h=(WW*a).dot(p)/m; hS=h[S]; uvec=hS-E
    ps=p[S]; K=(ps[None,:]*WS)/m
    varh=float(np.sum(ps*uvec**2)); Kuu=float(np.sum(ps*uvec*(K@uvec)))
    R_lb=m*varh**2/(s*s*Kuu)
    need=VE*s*s/(2*m)
    # eigen decomposition of K (p-symmetric): use sqrt p similarity
    sp=np.sqrt(ps); Ks=sp[:,None]*K/sp[None,:]; ev=np.linalg.eigvalsh((Ks+Ks.T)/2)
    return dict(m=m,E=E,Var=Var,VE=VE,varh=varh,Kuu=Kuu,R_lb=R_lb,need=need,ratio=R_lb/need,ev=ev,
                comp=Kuu/varh, cond=2*m*m*varh**2 - VE*s**4*Kuu)

print('s       VE       varh     Kuu      R_lb     need     ratio   2m2varh2/VE s4Kuu  Kuu/varh')
for s in [u1,0.56,0.565,0.57,0.58,0.59,0.60]:
    S=S56 if s<sstar else S58
    t=stats(s,S)
    print('%.4f %+.5f %.5f %.5f %.5f %.5f %.3f   %.4f   %.3f'%(s,t['VE'],t['varh'],t['Kuu'],t['R_lb'],t['need'],t['ratio'],t['ratio'],t['comp']))
    print('   ev:',np.round(t['ev'],4))

# components
s=0.58; S=S58; WW=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=WW[np.ix_(S,S)]
# adjacency of allowed edges
import scipy.sparse.csgraph as csg
adj=(WS>0).astype(int)
ncomp,lab=csg.connected_components(adj,directed=False)
print('ncomp',ncomp,'sizes',np.bincount(lab))
for c in range(ncomp):
    print('comp',c,[ (S[i]//7,S[i]%7) for i in range(len(S)) if lab[i]==c])
