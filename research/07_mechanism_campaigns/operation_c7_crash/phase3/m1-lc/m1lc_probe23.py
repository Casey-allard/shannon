import numpy as np, math, itertools, json
np.set_printoptions(precision=8, suppress=True)
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
S1=[0,1,2,3,5]  # n=1 min-entropy minimizer at u1; verify stays optimal on [u1,.6]
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]

def getW(n,s):
    W1=np.eye(7)+s*A
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,W1)
    return R

def n1_stats(s):
    W=getW(1,s); S=S1; WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(7); p[S]=m*u
    Wp=W@p; assert abs(Wp[S]-m).max()<1e-12 and (Wp-m).min()>-1e-10
    a=np.zeros((7,7)); 
    for i in range(7): a[i,(i+1)%7]=1; a[i,(i-1)%7]=1
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a).dot(p)/m; uu=h-E
    varh=float(p@(uu*uu)); K=(p[:,None]*W)/m
    sp=np.sqrt(p); Ks=np.diag(sp)@K@np.diag(1/np.maximum(sp,1e-30))
    evK=np.linalg.eigvalsh((Ks+Ks.T)/2); evW=np.linalg.eigvalsh(WS)
    Kt=K[np.ix_(S,S)]
    # solve K v = u on S with centering
    Ks2=Kt; us=uu[S]; ps=p[S]; nu=len(S)
    M=np.block([[Ks2,np.ones((nu,1))],[ps[None,:],np.zeros((1,1))]])
    v=np.linalg.solve(M,np.concatenate([us,[0.0]]))[:-1]
    Rinner=float(ps@(us*v))
    return dict(m=m,E=E,VE=VE,varh=varh,Kuu=float(np.sum(ps*us*(Ks2@us))),Rinner=Rinner,
                f2=float((VE-2*Rinner)/s**2), evKmin=float(evK.min()), evKmax=float(evK.max()), evWmin=float(evW.min()),
                ok=bool((np.abs(Wp[S]-m).max()<1e-12) and ((Wp-m).min()>-1e-10)))

def n2_stats(s):
    S=S56 if s<sstar else S58
    W=getW(2,s); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    Wp=W@p; kkt=max(np.abs(Wp[S]-m).max(), max(0.0,(m-Wp).max()))
    digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
    a=np.zeros((49,49),dtype=np.int8)
    for i in range(49):
        d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a).dot(p)/m; uu=h-E
    ps=p[S]; varh=float(ps@(uu[S]**2)); Kuu=float((ps*uu[S])@(WS@(uu[S])))
    K=(ps[None,:]*WS)/m; sp=np.sqrt(ps); Ks=(sp[:,None]*K)/sp[None,:]
    evK=np.linalg.eigvalsh((Ks+Ks.T)/2)
    M=np.block([[K,np.ones((len(S),1))],[ps[None,:],np.zeros((1,1))]])
    v=np.linalg.solve(M,np.concatenate([uu[S],[0.0]]))[:-1]
    Rinner=float(ps@(uu[S]*v))
    return dict(m=m,E=E,VE=VE,varh=varh,Kuu=Kuu,Rinner=Rinner, f2=float((VE-2*Rinner)/s**2),
                evKmin=float(evK.min()), evKmax=float(evK.max()), herr=2*varh-VE,
                cs=2*varh*varh/Kuu-VE, kkt=kkt, Wmin=float(np.linalg.eigvalsh(WS)[0]))

sg=[u1,0.56,0.565,0.57,0.58,0.59,0.60]
print('n=1:  s, m, E, VE, varh, Kuu, Rinner, f2, evKmin, evWmin, ok')
for s in sg:
    t=n1_stats(s); print('%.4f %.8f %.5f %+.5f %.5f %.5f %.5f %+.5f %.4f %.4f %s'%(s,t['m'],t['E'],t['VE'],t['varh'],t['Kuu'],t['Rinner'],t['f2'],t['evKmin'],t['evWmin'],t['ok']))
print()
print('n=2: s, VE, varh, Kuu, Rinner, f2, evKmin, 2varh-VE, CS, kkt, Wmin')
for s in sg:
    t=n2_stats(s); print('%.4f %+.5f %.5f %.5f %.5f %+.5f %.5f %.5f %.3f %.1e %.5f'%(s,t['VE'],t['varh'],t['Kuu'],t['Rinner'],t['f2'],t['evKmin'],t['herr'],t['cs'],t['kkt'],t['Wmin']))

# dense grid min of 2varh-VE and min eigenvalue K for n=2
mins={'herr':1e9,'evKmin':1e9,'f2max':-1e9}
for s in np.linspace(u1+1e-4,0.6,200):
    t=n2_stats(s)
    mins['herr']=min(mins['herr'],t['herr']); mins['evKmin']=min(mins['evKmin'],t['evKmin']); mins['f2max']=max(mins['f2max'],t['f2'])
print('dense n=2: min(2varh-VE)=%.5f min evK=%.5f max (logm)\'\'=%.5f'%(mins['herr'],mins['evKmin'],mins['f2max']))
