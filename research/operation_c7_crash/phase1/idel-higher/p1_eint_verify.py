import numpy as np, math, itertools
a=np.load("eint_best_a.npy")
Q=7
V=list(itertools.product(range(Q),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%Q for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%Q for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
def cosrow(xi): return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])
def canon(t): return min(tuple((k*x)%Q for x in t) for k in range(1,7))
canonmap={canon(v):i for i,v in enumerate(reps)}
reps_idx={(i,k):canonmap[canon(tuple((k*x)%Q for x in xi))] for i,xi in enumerate(reps) for k in (1,2,4)}
R=np.array([cosrow(reps[reps_idx[(i,k)]]) for i in range(8) for k in (1,2,4)])
M=11
Ahat=np.vstack([cosrow(xi) for xi in V])
print("a in [0,1]:",a.min(),a.max())
print("a_D:",a[Dr])
print("sum rule 2sum =",2*a.sum(),"target",M-1)
print("ahat min:",(1+Ahat@a).min())
print("triples:")
T=np.array([M*(1+R[3*i:3*i+3]@a) for i in range(8)])
for i in range(8):
    e1=T[i].sum(); e2=T[i,0]*T[i,1]+T[i,1]*T[i,2]+T[i,2]*T[i,0]; e3=T[i].prod()
    print(i,np.round(T[i],4),"e1",e1,"e2",e2,"e3",e3,"dist",abs(e1-round(e1))+abs(e2-round(e2))+abs(e3-round(e3)))
print("max violation of LP ineq:",min((1+Ahat@a).min(), a.min(), 1-a.max()))
