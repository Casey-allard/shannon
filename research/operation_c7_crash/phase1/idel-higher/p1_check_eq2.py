import itertools, math, numpy as np
C10=[(0,2),(1,0),(1,4),(2,2),(3,4),(3,6),(4,1),(5,3),(5,5),(6,0)]
M=10
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]
def ev(nn):
    out=[0,0,0]
    for m in range(7):
        w=sum(nn[a]*nn[(a+m)%7] for a in range(7))
        for k in range(3): out[k]+=w*V[m][k]
    return tuple(out)
def val(e): return e[0]+e[1]*2*math.cos(2*math.pi/7)+e[2]*2*math.cos(4*math.pi/7)
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
Xs=[]
for i,xi in enumerate(reps):
    nn=[sum(1 for x in C10 if sum(xi[k]*x[k] for k in range(2))%7==a) for a in range(7)]
    X=[]
    for r,mult in enumerate((4,2)):  # sigma_2 = nn[4a], sigma_4=nn[2a]
        pass
    X1=ev(tuple(nn)); X2=ev(tuple(nn[(4*a)%7] for a in range(7))); X4=ev(tuple(nn[(2*a)%7] for a in range(7)))
    Xs.append((X1,X2,X4))
    print(i,xi,"vals",[round(val(X1)/2,4),round(val(X2)/2,4),round(val(X4)/2,4)])
# check equations
ds=[(1,0),(0,1),(1,1),(1,6)]
for d in ds:
    for comp in range(3):
        s=0
        for i,xi in enumerate(reps):
            m=(xi[0]*d[0]+xi[1]*d[1])%7
            for r in (1,2,4):
                s+= V[(m*r)%7][comp]*Xs[i][{1:0,2:1,4:2}[r]][comp]
        print(d,comp,s,"rhs",-2*M*M if comp==0 else 0)
# sum eq
for comp in range(3):
    print("sumcomp",comp,sum(Xs[i][r][comp] for i in range(8) for r in range(3)),"target",2*(49*M-M*M) if comp==0 else 0)

print("--- per-class numeric vs evec for d=(1,0) ---")
d=(1,0)
for i,xi in enumerate(reps):
    m=(xi[0]*d[0]+xi[1]*d[1])%7
    num=0; vec=[0,0,0]
    for r in (1,2,4):
        xr=Xs[i][{1:0,2:1,4:2}[r]]
        num+=val(xr)*math.cos(2*math.pi*r*m/7)
        for comp in range(3): vec[comp]+=V[(m*r)%7][comp]*xr[comp]
    print(i,"m",m,"num",round(num,4),"vecval",round(val(tuple(vec)),4),"vec",vec)
