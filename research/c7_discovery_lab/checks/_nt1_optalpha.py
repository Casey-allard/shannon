
import itertools, numpy as np
from scipy.optimize import linprog
V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
def neg(d): return ((-d[0])%7,(-d[1])%7)
pairs=[]; seen=set()
for d in V:
    if d in seen: continue
    o={d,neg(d)}; seen|=o; pairs.append(min(o))
nk=len(pairs); pidx={d:i for i,d in enumerate(pairs)}
Aeq=[];beq=[]
r=np.zeros(nk); r[0]=1; Aeq.append(r); beq.append(1.)
for d in sorted(D):
    if d==neg(d): continue
    r=np.zeros(nk); r[pidx[min(d,neg(d))]]=1; Aeq.append(r); beq.append(0.)
Aub=[];bub=[]
for xi in V:
    r=np.zeros(nk); r[0]=1.
    for i,p in enumerate(pairs[1:],1): r[i]=2*np.cos(2*np.pi*(xi[0]*p[0]+xi[1]*p[1])/7)
    Aub.append(-r); bub.append(0.)
Aub=np.array(Aub); bub=np.array(bub)
c=np.zeros(nk); c[0]=1.
for i,p in enumerate(pairs[1:],1): c[i]=2.
res=linprog(-c,A_ub=Aub,b_ub=bub,A_eq=np.array(Aeq),b_eq=np.array(beq),bounds=[(0,None)]*nk,method='highs')
a=res.x; print('opt',-res.fun)
af=np.array([a[pidx[min(d,neg(d))]] for d in V])
al=np.array([sum(af[i]*z**(xi[0]*d[0]+xi[1]*d[1]) for i,d in enumerate(V)) for xi in V])
print('alpha max imag',abs(al.imag).max())
print('alpha real sorted',np.round(np.sort(al.real),6)[:20],np.round(np.sort(al.real),6)[-20:])
seen2=set(); reps=[]
for xi in V:
    if xi==(0,0) or xi in seen2: continue
    orb={tuple((k*a0)%7 for a0 in xi) for k in range(1,7)}; seen2|=orb; reps.append(xi)
for r_ in reps: print(r_, al[V.index(r_)].real, al[V.index(tuple((2*x)%7 for x in r_))].real if False else '')
print('nonzero alpha count',np.sum(al.real>1e-8))
print('a nonzero',[(pairs[i],round(a[i],5)) for i in range(nk) if a[i]>1e-8])
