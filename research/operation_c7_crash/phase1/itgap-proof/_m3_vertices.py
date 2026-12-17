import numpy as np, math, itertools, time
from scipy.optimize import linprog
def ent(p): q=p[p>1e-15]; return float(-(q*np.log(q)).sum())
n=3; N=343; grid=np.array(list(itertools.product(range(7),repeat=n))); cls=np.minimum(grid,7-grid)
mask=np.all(cls<=2,axis=1)&np.any(grid!=0,axis=1); xi=grid[mask]
seen=set(); reps=[]
for w in map(tuple,xi):
    neg=tuple((-x)%7 for x in w)
    if neg in seen or w in seen: continue
    seen.add(w); reps.append(w)
print('reps',len(reps))
rows=[]
for w in reps:
    ang=2*np.pi*(grid@np.array(w))/7; rows.append(np.cos(ang)); rows.append(np.sin(ang))
Aeq=np.vstack([np.array(rows), np.ones(N)]); beq=np.r_[np.zeros(len(rows)),1.0]
p3=np.load('../../phase0/information-theory/p3_best.npy').ravel()
print('p3 H',ent(p3),'supp',(p3>1e-12).sum())
rng=np.random.default_rng(5); best=(ent(p3),p3.copy()); t0=time.time()
for t in range(30):
    r=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs')
    if r.status==0:
        h=ent(r.x)
        print(t,round(h,5),'supp',(r.x>1e-12).sum(),'resid',round(float(np.abs(Aeq@r.x-beq).max()),12),flush=True)
        if h<best[0]: best=(h,r.x.copy())
print('best H',best[0],'time',time.time()-t0)
np.save('M3_lowestH_vertex.npy',best[1])