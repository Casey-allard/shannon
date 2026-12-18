import numpy as np, math, itertools
from scipy.optimize import linprog
def ent(p):
    q=p[p>1e-15]; return float(-(q*np.log(q)).sum())
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
def build_A(n):
    # real constraint rows: Re and Im of p_hat(xi) for xi in A_n, with representatives
    grid=np.array(list(itertools.product(range(7),repeat=n)))
    cls=np.minimum(grid,7-grid)
    mask=np.all(cls<=2,axis=1) & np.any(grid!=0,axis=1)
    xi=grid[mask]
    # dedupe xi and -xi: canonical by tuple min
    seen=set(); reps=[]
    for w in map(tuple,xi):
        neg=tuple((-x)%7 for x in w)
        if neg in seen or w in seen: continue
        seen.add(w); reps.append(w)
    rows=[]
    idx=np.arange(7**n)
    for w in reps:
        ang=2*np.pi*(grid@np.array(w))/7
        rows.append(np.cos(ang)); rows.append(np.sin(ang))
    return np.array(rows), np.array(reps)
rng=np.random.default_rng(0)
out={}
for n in [1,2]:
    R,reps=build_A(n); N=7**n
    Aeq=np.vstack([R, np.ones(N)]); beq=np.r_[np.zeros(len(R)),1.0]
    print('n',n,'constraints rows',len(Aeq),'dim',N-1-len(R))
    best=[]; p0=np.load('../../phase0/information-theory/'+('q1_p1.npy' if n==1 else 'p2star.npy')).ravel()
    print(' p0 H',ent(p0),'support',(p0>1e-12).sum())
    for t in range(400):
        c=rng.normal(size=N)
        r=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs')
        if r.status==0: best.append((ent(r.x), (r.x>1e-12).sum(), r.x.copy()))
    best.sort(key=lambda z:z[0])
    print(' lowest H vertices:', [(round(h,4),s) for h,s,_ in best[:10]])
    print(' highest H vertices:', [(round(h,4),s) for h,s,_ in best[-5:]])
    np.save('M%d_lowestH_vertex.npy'%n, best[0][2])
    out[n]=dict(lowest=float(best[0][0]), supports=[int(s) for _,s,_ in best[:10]])
print(out)