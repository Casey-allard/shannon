import numpy as np, math, cvxpy as cp
rows=[l for l in open('/home/callard/shannon/search/upper/c7_cube_33_orbits.txt').read().splitlines() if l.strip() and not l.startswith('#')]
f=rows[0].split(); masks=[int(h,16) for h in f[3:10]]
pts=np.array([(s,b//7,b%7) for s,mk in enumerate(masks) for b in range(49) if (mk>>b)&1])
for i in range(3):
    q=np.bincount(pts[:,i],minlength=7)/33
    print(i, q, -sum(q[q>0]*np.log(q[q>0])), q.min(), q.max())
