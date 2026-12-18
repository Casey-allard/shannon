import numpy as np, itertools, random, collections
w=np.exp(2j*np.pi/7)
def load_optima():
    C=[]
    for line in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt'):
        v=[int(t) for t in line.split()]
        C.append([(t//7,t%7) for t in v])
    return C
def maxbias(P):
    best=0
    for e in itertools.product(range(7),repeat=2):
        if e==(0,0): continue
        s=abs(sum(w**(e[0]*x[0]+e[1]*x[1]) for x in P))/len(P)
        best=max(best,s)
    return best
C=load_optima()
P=C[0]
vals={}
for e in itertools.product(range(7),repeat=2):
    s=abs(sum(w**(e[0]*x[0]+e[1]*x[1]) for x in P))/10
    vals[e]=round(s,4)
print('top 12', sorted(vals.items(), key=lambda kv:-kv[1])[:12])
print('orbit (1,3) multiples:', [(k*1%7,k*3%7,vals[(k*1%7,k*3%7)]) for k in range(1,7)])
d2=collections.Counter()
for P in C:
    arr=np.zeros((7,7))
    for e in itertools.product(range(7),repeat=2):
        s=abs(sum(w**(e[0]*x[0]+e[1]*x[1]) for x in P))/10
        arr[e]=s
    e=np.unravel_index(arr.argmax(),(7,7))
    key=(round(arr[e],4), round(arr[(2*e[0])%7,(2*e[1])%7],2), round(arr[(4*e[0])%7,(4*e[1])%7],2))
    d2[key]+=1
print('top/Galois classes:', d2.most_common(10))
adj=np.zeros((49,49),bool)
for i in range(49):
    for j in range(49):
        if i==j: continue
        a=(i//7,i%7); b=(j//7,j%7)
        if all((b[k]-a[k])%7 in (0,1,6) for k in range(2)): adj[i,j]=True
def bias_set(S):
    pts=[(v//7,v%7) for v in S]
    return maxbias(pts)
best=2.0; bestS=None
random.seed(0); np.random.seed(0)
for it in range(60):
    S=set()
    while len(S)<9:
        cand=[v for v in range(49) if v not in S and all(not adj[v,u] for u in S)]
        if not cand: break
        S.add(random.choice(cand))
    if len(S)<9: continue
    cur=bias_set(S); T=.05
    for step in range(2000):
        v=random.choice(list(S)); rem=S-{v}
        cand=[u for u in range(49) if u not in S and all(not adj[u,x] for x in rem)]
        if not cand: continue
        u=random.choice(cand); S2=rem|{u}; nb=bias_set(S2)
        if nb<cur or random.random()<np.exp(-(nb-cur)/T): S=S2; cur=nb
        T*=.998
        if cur<best: best=cur; bestS=S.copy(); print(' new best min bias 9-set', best, sorted(bestS), flush=True)
print('final best min bias for 9-set', best)