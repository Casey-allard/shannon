import itertools, math, numpy as np
from scipy.optimize import linprog, minimize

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
R=np.array([cosrow(tuple((k*x)%7 for x in reps[i])) for i in range(8) for k in (1,2,4)])
Ahat=np.vstack([cosrow(xi) for xi in V])
M=11
# T from e1-restricted solution
Tfix=np.array([55.,13.,13.,48.,41.,13.,13.,13.])
Aeq=np.zeros((13,24)); beq=np.zeros(13)
for r,j in enumerate(Dr): Aeq[r,j]=1
Aeq[4,:]=2.0; beq[4]=M-1
for i in range(8):
    Aeq[5+i,:]=M*R[3*i:3*i+3].sum(0); beq[5+i]=Tfix[i]-3*M
print("rank Aeq",np.linalg.matrix_rank(Aeq))

def triples(a):
    return np.array([M*(1+R[3*i:3*i+3]@a) for i in range(8)])

def makeF(kinds):
    def F(a):
        T=triples(a)
        e1=T.sum(1); e2=(T[:,0]*T[:,1]+T[:,1]*T[:,2]+T[:,2]*T[:,0]); e3=T.prod(1)
        val=0.0
        if 'e2' in kinds: val+=np.sin(np.pi*e2)**2
        if 'e3' in kinds: val+=np.sin(np.pi*e3)**2
        if 'e1' in kinds: val+=np.sin(np.pi*e1)**2
        return float(np.sum(val))
    return F

def rand_face(rng):
    c=rng.normal(size=24)
    res=linprog(c,A_ub=-Ahat,b_ub=np.ones(len(V)),A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*24,method='highs')
    return res.x if res.success else None
cons=[{'type':'eq','fun':lambda a: Aeq@a-beq},
      {'type':'ineq','fun':lambda a: 1+Ahat@a},
      {'type':'ineq','fun':lambda a: a},
      {'type':'ineq','fun':lambda a: 1-a}]
rng=np.random.default_rng(1)
for kinds in (('e2',),('e3',),('e2','e3')):
    F=makeF(kinds); best=1e9
    for trial in range(15):
        x0=rand_face(rng)
        if x0 is None: print('no start'); break
        r=minimize(F,x0,method='SLSQP',constraints=cons,options={'maxiter':1500,'ftol':1e-13})
        best=min(best,r.fun)
    print(kinds,"best",best,flush=True)
