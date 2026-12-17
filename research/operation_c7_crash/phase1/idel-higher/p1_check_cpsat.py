import json, math, itertools
import numpy as np

# load M=10 CP-SAT solution (saved)
sol=json.load(open("pc_M10_sol.json"))
M=10
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
Nhat={(0,0):M*M}
for i,xi in enumerate(reps):
    for r,rk in enumerate((1,2,4)):
        X=sol[i][r]
        v=(X[0]+X[1]*e1+X[2]*e2)/2.0
        for sgn in (1,-1):
            Nhat[tuple((sgn*rk*t)%7 for t in xi)]=v
assert len(Nhat)==49
zeta=np.exp(2j*np.pi/7)
a=np.array([[(M*M+sum(v*zeta**(-(xi[0]*d0+xi[1]*d1)) for xi,v in Nhat.items() if xi!=(0,0)))/(49*M) for d1 in range(7)] for d0 in range(7)]).real
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
print("max|a| on D",max(abs(a[tuple(d)]) for d in Dset))
print("min a",a.min(),"max a",a.max(),"a00",a[0,0],"sum",a.sum())
print("negatives",[(tuple(d),round(a[tuple(d)],3)) for d in itertools.product(range(7),repeat=2) if a[tuple(d)]<-1e-8][:20])

# check the 10-code's triple assignment satisfies model equations
C10=[(0,2),(1,0),(1,4),(2,2),(3,4),(3,6),(4,1),(5,3),(5,5),(6,0)]
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]
def ev(nn):
    out=[0,0,0]
    for m in range(7):
        w=sum(nn[a]*nn[(a+m)%7] for a in range(7))
        for k in range(3): out[k]+=w*V[m][k]
    return tuple(out)
X=[]
for i,xi in enumerate(reps):
    nn=[sum(1 for x in C10 if sum(xi[k]*x[k] for k in range(2))%7==aa) for aa in range(7)]
    X.append((ev(tuple(nn)), ev(tuple(nn[(4*aa)%7] for aa in range(7))), ev(tuple(nn[(2*aa)%7] for aa in range(7)))))
# check a from this
Nhat2={(0,0):M*M}
for i,xi in enumerate(reps):
    for r,rk in enumerate((1,2,4)):
        Xr=X[i][r]; v=(Xr[0]+Xr[1]*e1+Xr[2]*e2)/2.0
        for sgn in (1,-1): Nhat2[tuple((sgn*rk*t)%7 for t in xi)]=v
a2=np.array([[(M*M+sum(v*zeta**(-(xi[0]*d0+xi[1]*d1)) for xi,v in Nhat2.items() if xi!=(0,0)))/(49*M) for d1 in range(7)] for d0 in range(7)]).real
print("10-code recon: max|a| on D",max(abs(a2[tuple(d)]) for d in Dset), "min",a2.min(),"max",a2.max())
