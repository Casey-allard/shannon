import numpy as np, math
np.set_printoptions(precision=10, suppress=True)
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]

def W(n,s):
    A=np.zeros((7,7))
    for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
    W1=np.eye(7)+s*A
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,W1)
    return R
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    for j in range(49):
        d=np.abs(digits[i]-digits[j]); d=np.minimum(d,7-d); a[i,j]=np.sum(d==1)

def calc(s,S):
    WW=W(2,s); WS=WW[np.ix_(S,S)]; v=np.ones(len(S))
    u=np.linalg.solve(WS,v); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    Q=(p[:,None]*p[None,:]*WW)/m
    E=(Q*a).sum(); E2=(Q*a*a).sum(); Var=E2-E*E
    h=(Q*a).sum(1)/Q.sum(1); mu=E
    # K on S: K_xy=p_y W_xy/m
    ps=p[S]; Ws=WS
    K=(ps[None,:]*Ws)/m
    # spectrum of K (similar to symmetric)
    ev=np.linalg.eigvals(K); ev=np.sort(ev.real)[::-1]
    # check reversible with p
    # W' and g
    Wp=(a*WW/s)@p
    mprime=float(p@Wp)
    g=Wp[S]-mprime
    Minv=np.linalg.inv(WS)
    M=Minv-np.outer(Minv@v,Minv@v)/(v@Minv@v)
    R=float(g@M@g)
    # variance parts
    varh=E-0 # placeholder
    varh=float(np.sum(p[S]*(h[S]-mu)**2))
    # E_p Var(a|X) = E[a^2]-E[h^2]
    eh2=float(np.sum(p[S]*h[S]**2))
    condvar=E2-eh2
    # bounds
    evWS=np.linalg.eigvalsh(WS)
    # lambda_min on T: solve generalized? restrict basis orthonormal to 1
    B=np.linalg.qr(np.column_stack([np.ones(len(S))]+[np.eye(len(S))[:,i] for i in range(1,len(S))]))[0]
    # annihilator of 1: build via difference matrix
    D=np.zeros((len(S)-1,len(S)))
    for i in range(len(S)-1): D[i,i]=1; D[i,-1]=-1
    Rq=np.linalg.qr(D.T)[0]
    WT=Rq.T@WS@Rq
    lamT=np.linalg.eigvalsh(WT)
    gnorm=float(g@g)
    R_cs=gnorm/max(lamT[0],1e-300)
    R_cs2=gnorm/(max(evWS[1],1e-300))
    return dict(m=m,E=E,Var=Var,varE=Var-E,R=R,varh=varh,condvar=condvar,
                evK=ev,lamT=lamT, evWS=evWS, R_cs=R_cs,R_cs2=R_cs2,
                bound_h=varh/(1-ev[1]), normg=gnorm, p=p, h=h)

for s in [u1,0.56,0.565,0.57,0.58,0.59,0.60]:
    S=S56 if s<sstar else S58
    t=calc(s,S)
    print('\ns=%.4f S%d m=%.6f varE=%+.5f R=%.5f 2mR/s2=%.4f'%(s,len(S),t['m'],t['varE'],t['R'],2*t['m']*t['R']/s**2))
    print('  E=%.5f Var=%.5f varh=%.5f condvar=%.5f'%(t['E'],t['Var'],t['varh'],t['condvar']))
    print('  top evK:',np.round(t['evK'][:8],5),' min evK:',np.round(t['evK'][-3:],5))
    print('  lamT min,max: %.5f %.5f ; eigWS min: %.5f'%(t['lamT'][0],t['lamT'][-1],t['evWS'][0]))
    print('  gnorm=%.5f R=%.5f R_cs=%.5f R_cs2=%.5f varh/(1-lam2)=%.5f'%(t['normg'],t['R'],t['R_cs'],t['R_cs2'],t['bound_h']))
    print('  need: varE/s2=%.5f ; 2m/s2 * varh/(1-lam2)= %.5f'%(t['varE']/s**2, 2*t['m']/s**2*t['bound_h']))