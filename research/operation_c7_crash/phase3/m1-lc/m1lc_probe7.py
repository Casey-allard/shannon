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
    W1=np.eye(7)+s*A; return np.kron(W1,W1)
def f2_at(s,S):
    WW=Wmat(s); WS=WW[np.ix_(S,S)]; v=np.ones(len(S))
    u=np.linalg.solve(WS,v); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    Q=(p[:,None]*p[None,:]*WW)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); varE=E2-E*E
    Wp=(a*WW/s)@p; mp=float(p@Wp); g=Wp[S]-mp
    Minv=np.linalg.inv(WS); M=Minv-np.outer(Minv@v,Minv@v)/(v@Minv@v)
    R=float(g@M@g)
    return varE/s**2-2*R/m
print('Near sstar:')
for s in [0.5630,0.5634,0.56350,0.56352,0.56354,0.563545,0.563546,0.5635461,0.56354617,0.56354618,0.563547,0.56355,0.56356,0.5636,0.5638,0.564]:
    vals=[]
    for S in [S56,S58]:
        try: vals.append(f2_at(s,S))
        except Exception as e: vals.append(float('nan'))
    print('%.8f  S21 %+10.5f  S20 %+10.5f'%(s,vals[0],vals[1]))
print()
print('grid max f2 on [u1,.60]:')
mx=-1e9; amx=None
for s in np.linspace(u1+.0001,0.6,2000):
    S=S56 if s<sstar else S58
    v=f2_at(s,S)
    if v>mx: mx=v; amx=s
print('max f2',mx,'at',amx)
