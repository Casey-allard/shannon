
import itertools, numpy as np
from scipy.optimize import linprog

def md(d): return (d[0]%7, d[1]%7)
V=[(i,j) for i in range(7) for j in range(7)]
D=set(md(d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0))
def neg(d): return ((-d[0])%7,(-d[1])%7)
pairs=[]; seen=set()
for d in V:
    if d in seen: continue
    o={d,neg(d)}; seen|=o; pairs.append(min(o))
idx={d:i for i,d in enumerate(pairs)}
nk=len(pairs)

Aeq=[]; beq=[]
row=np.zeros(nk); row[0]=1; Aeq.append(row); beq.append(1.0)
for d in sorted(D):
    r=np.zeros(nk); r[idx[min(d,neg(d))]]=1; Aeq.append(r); beq.append(0.0)
Aeq=np.array(Aeq); beq=np.array(beq)

Aub=[]; bub=[]
for xi in V:
    r=np.zeros(nk); r[0]=1.0
    for i,p in enumerate(pairs[1:],1):
        r[i]=2*np.cos(2*np.pi*(xi[0]*p[0]+xi[1]*p[1])/7)
    Aub.append(-r); bub.append(0.0)
Aub=np.array(Aub); bub=np.array(bub)
c=np.zeros(nk); c[0]=1.0
for i,p in enumerate(pairs[1:],1): c[i]=2.0
res=linprog(-c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0,None)]*nk, method='highs')
opt=-res.fun
print('opt',opt)


def sample(eqval, n=80, seed=0):
    # constraints Aeq a=beq, c.a=eqval
    A2=np.vstack([Aeq,c]); b2=np.r_[beq,eqval]
    points=[]; rng=np.random.default_rng(seed)
    for k in range(n):
        obj=rng.normal(size=nk)
        rr=linprog(-obj,A_ub=Aub,b_ub=bub,A_eq=A2,b_eq=b2,bounds=[(0,None)]*nk,method='highs')
        if rr.success: points.append(rr.x)
    P=np.array(points)
    if len(P)==0: return P, None
    M=P-P.mean(0)
    rank=np.linalg.matrix_rank(M, tol=1e-7)
    return P, rank

P,r=sample(opt,60)
print('opt face rank from',len(P),'samples:',r)
# also check extreme point dimension relation: count active constraints from a base point?
P2,r2=sample(11.0,60,seed=1)
print('M=11 slice rank from',len(P2),'samples:',r2)
# find max possible sum with one constraint? no
# count active constraints at opt solution: a_d=0
print('a at LP sol zeros:', [pairs[i] for i in range(nk) if res.x[i]<1e-9])
print('num zero a at opt', sum(res.x<1e-9))
# sample opt face points
if r is not None:
    print('rank of opt face',r)
