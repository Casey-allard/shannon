import numpy as np, math, itertools
np.set_printoptions(precision=10, suppress=True)
u1=1/(2*math.cos(math.pi/7))

def W1(s):
    A=np.zeros((7,7))
    for i in range(7):
        A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
    return np.eye(7)+s*A

def build_a(n):
    N=7**n
    digits=np.array([np.unravel_index(i,(7,)*n) for i in range(N)])
    D=np.zeros((N,N),dtype=np.int8)
    for i in range(N):
        for j in range(N):
            d=np.abs(digits[i]-digits[j]); d=np.minimum(d,7-d)
            D[i,j]=np.sum(d==1)
    return digits,D

def Wmat(n,s):
    W=np.eye(7)+s*np.array([[0,1,0,0,0,0,1],[1,0,1,0,0,0,0],[0,1,0,1,0,0,0],[0,0,1,0,1,0,0],[0,0,0,1,0,1,0],[0,0,0,0,1,0,1],[1,0,0,0,0,1,0]],float)
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,W)
    return R

def branch(S,s,W):
    WS=W[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S)))
    m=1.0/u.sum()
    p=np.zeros(W.shape[0]); p[S]=m*u
    return p,m,u

def envelope(n,s,S,a):
    W=Wmat(n,s)
    p,m,u=branch(S,s,W)
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    Wprime_p=((a*W)/s)@p
    mprime=float(p@Wprime_p)
    g=Wprime_p[S]-mprime
    WS=W[np.ix_(S,S)]
    Minv=np.linalg.inv(WS)
    v=np.ones(len(S))
    M=Minv-np.outer(Minv@v,Minv@v)/(v@Minv@v)
    resp=float(g@M@g)
    f2=(Var-E)/(s*s)-2*resp/m
    f1=(Var-E)/(s*s)-resp/m
    return dict(m=m,p=p,E=E,Var=Var,varE=Var-E,resp=resp,f2=f2,f1=f1,mprime=mprime)

# n=1 terms
print('=== n=1 envelope terms (support phases) ===')
for s,S in [(0.5549581320873712,[0,1,2,3,5]),(0.58,[0,1,2,3,5]),(0.60,[0,1,2,3,5]),(0.61,[0,1,2,3,5]),(0.63,[0,1,3,5]),(0.8,[0,1,3,5]),(0.95,[0,1,3,5]),(1.0,[0,2,4])]:
    W=Wmat(1,s); a=np.zeros((7,7),dtype=np.int8)
    for i in range(7):
        a[i,(i+1)%7]=1; a[i,(i-1)%7]=1
    t=envelope(1,s,S,a)
    # numeric second derivative of log m
    h=1e-5
    Wp=Wmat(1,s+h); Wm=Wmat(1,s-h)
    mp=branch(S,s+h,Wp)[1]; mm=branch(S,s-h,Wm)[1]
    num=(math.log(mp)-2*math.log(t['m'])+math.log(mm))/h**2
    print('s %.5f S%d E %.6f Var %.6f Var-E %.6f resp %.6f f2 %.6f f1 %.6f num %.6f'%(s,len(S),t['E'],t['Var'],t['varE'],t['resp'],t['f2'],t['f1'],num))

print()
print('=== n=2 envelope terms ===')
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
sstar=0.5635461759667169
digits,a=build_a(2)
for s in [0.5549581320873712,0.56,0.562,0.565,0.57,0.58,0.59,0.60]:
    S=S56 if s<sstar else S58
    t=envelope(2,s,S,a)
    h=1e-5
    Sp=S56 if s+h<sstar else S58
    Sm=S56 if s-h<sstar else S58
    mp=branch(Sp,s+h,Wmat(2,s+h))[1]; mm=branch(Sm,s-h,Wmat(2,s-h))[1]
    num=(math.log(mp)-2*math.log(t['m'])+math.log(mm))/h**2
    print('s %.5f S%d E %.6f Var %.6f Var-E %+.6f resp %.6f | (Var-E)/s2 %+.5f 2resp/m %.5f | f2 %+.6f f1 %+.6f num %+.6f'%(s,len(S),t['E'],t['Var'],t['varE'],t['resp'],t['varE']/s**2,2*t['resp']/t['m'],t['f2'],t['f1'],num))
