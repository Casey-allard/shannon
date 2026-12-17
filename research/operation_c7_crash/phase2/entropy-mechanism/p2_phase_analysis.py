import numpy as np, math
from scipy.optimize import brentq
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s):
    W=np.eye(7)+s*A
    return np.kron(W,W)
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
def formula(S,s):
    W=Wmat(s); WS=W[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S))); m=1.0/u.sum()
    p=np.zeros(49); p[S]=m*u
    return p,m

# find boundary where S56 KKT fails
def u48(s):
    p,m=formula(S56,s); return p[48]
for s in [0.560,0.561,0.562,0.563,0.564,0.565]:
    print('s',s,'p48',u48(s))
sstar=brentq(u48,0.560,0.565,xtol=1e-15); print('sstar',sstar)
# dual conditions around boundary
for s in [sstar-1e-6,sstar+1e-6]:
    for S in [S56,S58]:
        p,m=formula(S,s); Wp=Wmat(s)@p
        comp=[x for x in range(49) if x not in S]
        print('s %.8f S%d m %.10f umin %.2e dualgap %.2e'%(s,len(S),m,p[S].min(),Wp[comp].min()-m))

def Delta(s,S):
    p,m=formula(S,s); q=p[p>0]; H=float(-(q*np.log(q)).sum())
    return (H+math.log(m))/2, H, m, p
print('Delta at endpoints:')
for S in [S56,S58]:
    for s in ([u1,sstar] if S==S56 else [sstar,0.6]):
        D,H,m,p=Delta(s,S); print(' S%d s %.8f D %.8f'%(len(S),s,D))
# derivative sign: numerical
ss=np.linspace(u1+1e-7,0.6,400)
Ds=[]
for s in ss:
    S=S56 if s<sstar else S58
    D,_,_,_=Delta(s,S); Ds.append(D)
Ds=np.array(Ds)
print('min Delta', Ds.min(),'at s',ss[Ds.argmin()])
print('monotone decreasing?', np.all(np.diff(Ds)<0))
# print a few
for i in range(0,400,50): print('  %.5f %.6f'%(ss[i],Ds[i]))

