import itertools, math, numpy as np
from scipy.optimize import linprog, minimize

Q=7
V=list(itertools.product(range(7),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%7 for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
def cosrow(xi): return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])
R=np.array([cosrow(tuple((k*x)%7 for x in reps[i])) for i in range(8) for k in (1,2,4)])
# triple coordinate matrix: x_i=1+R[i]@a; y_i=1+R[i2]@a; w_i=1+R[i4]@a where i2 = index of 2xi class...
def canon(t):
    return min(tuple((k*x)%7 for x in t) for k in range(1,7))
canonmap={canon(v):i for i,v in enumerate(reps)}
reps_idx={}
for i,xi in enumerate(reps):
    for k in (1,2,4):
        t=tuple((k*x)%7 for x in xi)
        reps_idx[(i,k)]=canonmap[canon(t)]
M=11
Ahat=np.vstack([cosrow(xi) for xi in V])
# constraints for minimize: equalities a[Dr]=0, 2sum a = M-1
Aeq=np.zeros((5,24)); beq=np.zeros(5)
for r,j in enumerate(Dr): Aeq[r,j]=1
Aeq[4,:]=2.0; beq[4]=M-1

def triples(a):
    out=[]
    for i in range(8):
        out.append([M*(1+R[3*i+r]@a) for r in range(3)])
    return np.array(out)

def F(a):
    T=triples(a)
    e1=T.sum(1); e2=(T[:,0]*T[:,1]+T[:,1]*T[:,2]+T[:,2]*T[:,0]); e3=T.prod(1)
    s=np.sin(np.pi*e1)**2 + np.sin(np.pi*e2)**2 + np.sin(np.pi*e3)**2
    return float(s.sum())

cons=[{'type':'eq','fun':lambda a: Aeq@a-beq},
      {'type':'ineq','fun':lambda a: 1+Ahat@a},
      {'type':'ineq','fun':lambda a: a},
      {'type':'ineq','fun':lambda a: 1-a}]
def rand_feasible(rng):
    # random objective LP
    c=rng.normal(size=24)
    res=linprog(c,A_ub=-Ahat,b_ub=np.ones(len(V)),A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*24,method='highs')
    if res.success: return res.x
    return None

rng=np.random.default_rng(0)
best=1e9
for trial in range(30):
    x0=rand_feasible(rng)
    if x0 is None: print('no feasible start'); break
    r=minimize(F,x0,method='SLSQP',constraints=cons,options={'maxiter':2000,'ftol':1e-12})
    print(trial,'F',r.fun, 'succ',r.success,r.message[:40])
    if r.fun<best: best=r.fun; np.save("eint_best_so_far.npy", r.x); print(" best",best, 'at', np.round(r.x,4))
    if r.fun<1e-10:
        np.save("eint_best_a.npy", r.x); print("saved eint_best_a"); break
print("best F",best)