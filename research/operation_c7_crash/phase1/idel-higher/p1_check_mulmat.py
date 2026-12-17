import itertools, math, numpy as np
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]
def mulmat(mu):
    p,q,r=mu
    return [[p, -r+2*q, -q+r],[q, p, -r],[r, q-r, p-q-r]]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
Ds=[(1,0),(0,1),(1,1),(1,6)]
M=10
C10=[(0,2),(1,0),(1,4),(2,2),(3,4),(3,6),(4,1),(5,3),(5,5),(6,0)]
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
for d in Ds:
    ms=[sum(reps[i][k]*d[k] for k in range(2))%7 for i in range(8)]
    for comp in range(3):
        s=0
        for i in range(8):
            for r,rk in enumerate((1,2,4)):
                MM=mulmat(V[(ms[i]*rk)%7])
                s+=sum(MM[comp][j]*X[i][r][j] for j in range(3))
        print(d,comp,s,"target",-2*M*M if comp==0 else 0)
for comp in range(3):
    print("sum",comp,sum(X[i][r][comp] for i in range(8) for r in range(3)),"target",(49*M-M*M) if comp==0 else 0)
