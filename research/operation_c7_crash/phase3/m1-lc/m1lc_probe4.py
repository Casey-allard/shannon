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

def Wmat(s):
    W1=np.eye(7)+s*A
    return np.kron(W1,W1)

def calc(s,S):
    WW=Wmat(s); WS=WW[np.ix_(S,S)]; v=np.ones(len(S))
    u=np.linalg.solve(WS,v); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    Q=(p[:,None]*p[None,:]*WW)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    h=(Q*a).sum(1)/m  # since sum_y q(x,y)=p_x, h=E[a|X]= (1/(m p_x)) sum_y a p_x p_y W / m? check below
    # proper: h_x = sum_y q(x,y) a_xy / p_x  = sum_y p_y W_xy a_xy / m
    h2=(WW*a).dot(p)/m
    h=h2[S]
    mu=E
    Wp=(a*WW/s)@p
    mprime=float(p@Wp)
    g=Wp[S]-mprime
    Minv=np.linalg.inv(WS)
    M=Minv-np.outer(Minv@v,Minv@v)/(v@Minv@v)
    R=float(g@M@g)
    # test vectors
    vv=h-mu
    LB_h=2*float(g@vv)-float(vv@WS@vv)
    # restrict to single-coordinate-function subspace U
    # basis: for each coord c and value t: indicator(x_c=t) (centered)
    U=[]
    for c in range(2):
        for t in range(7):
            f=np.zeros(49); 
            mask=(digits[:,c]==t)
            f[mask]=1.0
            uu=f[S]
            if uu.sum()==0: continue
            # center under uniform? use project out 1
            uu=uu-uu.mean()
            U.append(uu)
    U=np.array(U).T
    # orthonormalize columns
    Qb,_=np.linalg.qr(U)
    Qb=Qb[:,np.abs(np.diag(_))>1e-12]
    R_U=float(np.linalg.trace(Qb.T@M@Qb)) # not needed
    # compute R restricted: solve in subspace: min? R=max_v 2gv-vWv over U
    gu=Qb.T@g; Wu=Qb.T@WS@Qb
    au=np.linalg.solve(Wu,gu); Rsub=float(gu@au)
    # all stuff
    return dict(m=m,E=E,Var=Var,varE=Var-E,R=R,LB_h=LB_h,Rsub=Rsub,h=h,g=g,WS=WS,p=p,S=S)

for s in [u1,0.56,0.565,0.57,0.58,0.59,0.60]:
    S=S56 if s<sstar else S58
    t=calc(s,S)
    need=t['varE']*s*s/(2*t['m'])
    print('s=%.4f need R>=%.5f ; R=%.5f ; LB_h=%.5f ; Rsub=%.5f ; ratio LB/need %.2f'%(s,need,t['R'],t['LB_h'],t['Rsub'],t['LB_h']/need))