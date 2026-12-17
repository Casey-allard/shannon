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

def calc(s,S):
    WW=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=WW[np.ix_(S,S)]; ns=len(S); ones=np.ones(ns)
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    Q=(p[:,None]*p[None,:]*WW)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); varE=E2-E*E
    h=(WW*a).dot(p)/m  # (W*a) @ p / m
    hS=h[S]; mu=E; uvec=hS-mu
    # K action on S
    ps=p[S]; K=(ps[None,:]*WS)/m
    Ku=K@uvec
    varh=float(np.sum(ps*uvec**2))
    Kuu=float(np.sum(ps*uvec*Ku))
    R_lb=float(m*varh**2/(s*s*Kuu))
    # actual R
    Wp=(a*WW/s)@p; mp=float(p@Wp); g=Wp[S]-mp
    Minv=np.linalg.inv(WS); M=Minv-np.outer(Minv@ones,Minv@ones)/(ones@Minv@ones)
    R=float(g@M@g)
    need=varE*s*s/(2*m)
    # also f = conditional variance w(x)=Var(a|X=x)
    a2h=((WW*(a*a)).dot(p))/m
    wS=a2h[S]-hS*hS
    wS=wS-np.sum(ps*wS)  # center
    def RLB(f):
        ff=float(np.sum(ps*f*f)); fKf=float(np.sum(ps*f*(K@f)))
        return m*ff*ff/(s*s*fKf) if fKf>0 else 0
    # combine subspace span{u,w}
    U=np.column_stack([uvec,wS]); G=U.T@(ps[:,None]*U); H=U.T@(ps[:,None]*(K@U))
    # max_f (2/s <u,f> - <f,Kf>) over f in span: = ...
    # generalized: f=U beta: 2/s beta^T U^T p u - beta^T H beta. max = (1/s^2) (U^T p u)^T H^{-1} (U^T p u)
    b=U.T@(ps*uvec)
    try:
        Hinv=np.linalg.inv(H); Rb=float(m*(b@Hinv@b)/s**2)
    except Exception:
        Rb=np.nan
    return dict(m=m,s=s,E=E,varE=varE,varh=varh,Kuu=Kuu,R=R,R_lb=R_lb,need=need,Rb=Rb,varh_over=varh, w=wS)

print('s      varE     needR    R       R_lb(u)  Rb(span u,w)  ratio_lb  Kuu/varh')
for s in [u1,0.56,0.565,0.57,0.58,0.59,0.60]:
    S=S56 if s<sstar else S58
    t=calc(s,S)
    print('%.4f %+.5f %.5f %.5f %.5f %.5f   %.3f  %.4f'%(s,t['varE'],t['need'],t['R'],t['R_lb'],t['Rb'],t['R_lb']/t['need'], t['Kuu']/t['varh']))