import numpy as np, math
np.set_printoptions(precision=8, suppress=True)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
z=np.load('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')

def full_stats(n,s,p):
    q=p.reshape((7,)*n)
    WW=np.eye(7)+s*A
    for _ in range(n-1): WW=np.kron(WW,np.eye(7)+s*A)
    digits=np.array(np.unravel_index(np.arange(7**n),(7,)*n)).T
    # a on pairs: count per coordinate
    a=np.zeros((7**n,7**n),dtype=np.int8)
    for i in range(7**n):
        d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
    Q=(p[:,None]*p[None,:]*WW)/float(p@WW@p)
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(WW*a).dot(p)/float(p@WW@p); u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(WW@(p*u)))/float(p@WW@p)
    # K^{-1}u: K=diag(p)WW/m on support
    S=np.where(p>1e-12)[0]; ps=p[S]; Ws=WW[np.ix_(S,S)]; K=(ps[None,:]*Ws)/float(p@WW@p)
    us=u[S]; ones=np.ones(len(S))
    # solve K v = u with sum p v=0: use least squares: K has eigenvalue 1; u sum p =0
    # v = K^+ u via augmented system
    M=np.block([[K, ones[:,None]],[ps[None,:], np.zeros((1,1))]])
    sol=np.linalg.solve(M,np.concatenate([us,[0.0]]))
    v=sol[:-1]
    Rinner=float(ps@(us*v))
    return dict(E=E,VE=VE,varh=varh,Kuu=Kuu,Rinner=Rinner,m=float(p@WW@p))

for s in [u1,0.6]:
    p1=z['p1_%.6f'%s]; p2=z['p2_%.6f'%s].reshape(7,7)
    print('\n=== s=%.4f ==='%s)
    for n in [1,2,3]:
        if n==1: p=p1.copy()
        elif n==2: p=p2.ravel().copy()
        else: p=np.kron(p1,p2.ravel()).ravel()
        t=full_stats(n,s,p)
        cs=2*t['varh']**2/t['Kuu']
        print('n=%d m=%.8f E=%.5f VE=%+.5f varh=%.5f Kuu=%.5f <u,Kinv u>=%.5f  Phi=%.5f  CSratio=%.3f'%(
            n,t['m'],t['E'],t['VE'],t['varh'],t['Kuu'],t['Rinner'],t['VE']-2*t['Rinner'],cs/max(t['VE'],1e-30)))
    # n=5 via block additivity of n=1 and n=2
    t1=full_stats(1,s,p1.copy()); t2=full_stats(2,s,p2.ravel().copy()); t3=full_stats(3,s,np.kron(p1,p2.ravel()).ravel())
    print('n=5 block sums: VE=%.5f varh=%.5f Kuu=%.5f Rinner=%.5f Phi=%.5f'%(t1['VE']+2*t2['VE'],t1['varh']+2*t2['varh'],t1['Kuu']+2*t2['Kuu'],t1['Rinner']+2*t2['Rinner'],t1['VE']+2*t2['VE']-2*(t1['Rinner']+2*t2['Rinner'])))
    print('  n3 additivity check: VE3-(VE1+VE2)=%.2e varh3-...=%.2e Kuu3-...=%.2e R3-...=%.2e'%(
        t3['VE']-(t1['VE']+t2['VE']), t3['varh']-(t1['varh']+t2['varh']), t3['Kuu']-(t1['Kuu']+t2['Kuu']), t3['Rinner']-(t1['Rinner']+t2['Rinner'])))
