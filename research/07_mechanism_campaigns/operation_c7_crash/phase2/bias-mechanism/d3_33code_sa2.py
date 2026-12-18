import json, numpy as np, itertools, random
rng=np.random.default_rng(0); random.seed(0)
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
V=[tuple(v) for v in d['vertices']]
w=np.exp(2j*np.pi/7)
ells=np.array([e for e in itertools.product(range(7),repeat=3) if e!=(0,0,0)])
W=np.zeros((len(ells),343),dtype=complex)
for i,(a,b,c) in enumerate(ells):
    for x in range(7):
        for y in range(7):
            for z in range(7): W[i,49*x+7*y+z]=w**((a*x+b*y+c*z)%7)
def idx(v): return 49*v[0]+7*v[1]+v[2]
S0=np.array(sorted(idx(v) for v in V))
adjset=[set() for _ in range(343)]
for x in range(343):
    v=(x//49,(x//7)%7,x%7)
    for dd in itertools.product([-1,0,1],repeat=3):
        if dd==(0,0,0): continue
        u=tuple((v[k]+dd[k])%7 for k in range(3)); adjset[x].add(49*u[0]+7*u[1]+u[2])
def biasvec(S): return np.abs(W[:,S].sum(axis=1))/33
def is_ind(S):
    S=set(int(x) for x in S)
    return all(y not in adjset[x] for x in S for y in S if x<y)
def sa(start, maximize=True, iters=12000, seed=0, T0=.02):
    random.seed(seed); S=set(int(x) for x in start); cur=float(biasvec(np.array(sorted(S))).max())
    if not maximize: cur=-cur
    best=cur; bestS=set(S); T=T0
    for it in range(iters):
        v=random.choice(tuple(S)); rem=S-{v}
        cand=[u for u in range(343) if u not in S and all(u not in adjset[t] for t in rem)]
        if not cand: continue
        u=random.choice(cand); S2=rem|{u}
        b=float(biasvec(np.array(sorted(S2))).max()); nb=b if maximize else -b
        if nb>cur or random.random()<np.exp((nb-cur)/T): S=S2; cur=nb
        if cur>best: best=cur; bestS=set(S)
        T*=.9995
    return (best if maximize else -best), bestS
out={}
for maximize in [True, False]:
    for seed in range(3):
        b,S=sa(S0,maximize=maximize,iters=8000,seed=seed)
        top=tuple(int(x) for x in ells[int(biasvec(np.array(sorted(S))).argmax())])
        print('maximize' if maximize else 'minimize', 'seed',seed,'bias',round(b,5),'top',top,'ind',is_ind(S), flush=True)
        out['%s_%d'%('max' if maximize else 'min', seed)]={'bias':b,'top':top,'S':sorted(int(x) for x in S)}
json.dump(out,open('d3_33code_sa_results.json','w'))