import numpy as np, math, itertools
from scipy.optimize import linprog
p2=np.load('../../phase0/information-theory/p2star.npy').ravel()
n=2; N=49
grid=np.array(list(itertools.product(range(7),repeat=n))); cls=np.minimum(grid,7-grid)
mask=np.all(cls<=2,axis=1)&np.any(grid!=0,axis=1); xi=grid[mask]
seen=set(); reps=[]
for w in map(tuple,xi):
    neg=tuple((-x)%7 for x in w)
    if neg in seen or w in seen: continue
    seen.add(w); reps.append(w)
rows=[]
for w in reps:
    ang=2*np.pi*(grid@np.array(w))/7; rows.append(np.cos(ang)); rows.append(np.sin(ang))
Aeq=np.vstack([np.array(rows), np.ones(N)]); beq=np.r_[np.zeros(len(rows)),0.0]
lb=np.where(p2>1e-12, -1.0, 0.0); ub=np.ones(N)
c=-np.log(np.maximum(p2,1e-300)); c[p2<=0]=1000.0
r=linprog(c, A_eq=Aeq, b_eq=beq, bounds=list(zip(lb,ub)), method='highs')
print('status', r.status, r.message)
print('min directional derivative (linearized)', r.fun)
v=r.x; print('max v',v.max(),'min v',v.min(),'Av',np.abs(Aeq@v).max())
def ent(p): q=p[p>0]; return float(-(q*np.log(q)).sum())
for eps in [1e-5,1e-4,1e-3,1e-2]:
    q=p2+eps*v; q=np.maximum(q,0); q=q/q.sum()
    print('eps',eps,'H',ent(q),'deltaH',ent(q)-ent(p2),'feas',np.abs(Aeq@q).max())