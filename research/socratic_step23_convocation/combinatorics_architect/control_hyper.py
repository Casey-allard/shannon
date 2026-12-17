import numpy as np, itertools, collections
rng=np.random.default_rng(0)
dirs=[(1,t) for t in range(7)]+[(0,1)]
verts=np.array([(a,b) for a in range(7) for b in range(7)])
def maxline(A):
    return max(int(np.bincount((A@np.array(u))%7,minlength=7).max()) for u in dirs)
# random 10-subsets of Z7^2
vals=[maxline(verts[rng.choice(49,10,replace=False)]) for _ in range(3000)]
print('random 10-subset maxline', collections.Counter(vals))
# greedy independent set in C7^2: random order greedy
def adj(a,b): return max(min((a[0]-b[0])%7,(b[0]-a[0])%7), min((a[1]-b[1])%7,(b[1]-a[1])%7))<=1
def greedy():
    order=rng.permutation(49); S=[]; blocked=np.zeros(49,bool)
    for v in order:
        if blocked[v]: continue
        S.append(verts[v])
        for w in range(49):
            if w!=v and adj(verts[v],verts[w]): blocked[w]=True
    return np.array(S)
g=[greedy() for _ in range(200)]
g=[a for a in g if len(a)>0]
print('greedy sizes',collections.Counter(len(a) for a in g))
print('greedy maxline',collections.Counter(maxline(a) for a in g))
print('greedy maxline frac', [round(maxline(a)/len(a),2) for a in g[:20]])
