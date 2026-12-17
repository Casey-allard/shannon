import numpy as np, itertools
from scipy.optimize import linprog
pts=[(i,j) for i in range(7) for j in range(7)]
B=set(d for d in itertools.product([0,1,6],repeat=2) if d!=(0,0))
cls=[]; seen=set()
for d in pts:
    if d in B or d==(0,0): continue
    neg=((-d[0])%7,(-d[1])%7); key=tuple(sorted([d,neg]))
    if key in seen: continue
    seen.add(key); cls.append(key)
N=len(cls)
def cosrow(xi):
    return np.array([np.cos(2*np.pi*(xi[0]*a[0][0]+xi[1]*a[0][1])/7)+np.cos(2*np.pi*(xi[0]*a[1][0]+xi[1]*a[1][1])/7) for a in cls])
def solve(delta=None, xi=None):
    A=[];b=[]
    for xx in pts:
        A.append(-cosrow(xx)); b.append(1.0)
    if delta is not None:
        A.append(-cosrow(tuple(xi))+2*delta**2*np.ones(N)); b.append(1.0-delta**2)
    res=linprog(-2*np.ones(N), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0,None)]*N, method='highs')
    return (1-res.fun if res.success else None), res
val,res=solve()
print("base LP", round(val,5), "theta^2", round((7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)))**2,5))
x=res.x
for xi in [(3,0),(3,3),(1,0),(1,1),(1,3),(3,6),(0,1),(1,2)]:
    ah=1+cosrow(xi)@x
    print("xi",xi,"a_hat",round(ah,3),"ratio",round(ah/val,3))
print()
for xi in [(0,1),(1,0),(1,1),(1,2),(1,3)]:
    out=[]
    for delta in [0.5,0.6,0.7,0.7115,0.74,0.7741]:
        v,_=solve(delta,xi); out.append((delta,round(v,3) if v else None))
    print("xi",xi,out)
