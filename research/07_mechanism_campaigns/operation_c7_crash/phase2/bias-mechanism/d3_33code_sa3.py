import json, numpy as np, itertools, random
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
    S=set(int(x) for x in S); return all(y not in adjset[x] for x in S for y in S if x<y)
i223=list(map(tuple,ells)).index((2,2,3))
def sa_max(start, which, iters=20000, seed=0, T0=.05):
    random.seed(seed); S=set(int(x) for x in start); T=T0
    bv=biasvec(np.array(sorted(S))); cur=float(bv.max() if which is None else bv[which]); best=cur; bestS=set(S)
    for it in range(iters):
        v=random.choice(tuple(S)); rem=S-{v}
        cand=[u for u in range(343) if u not in S and all(u not in adjset[t] for t in rem)]
        if not cand: continue
        u=random.choice(cand); S2=rem|{u}
        bv=biasvec(np.array(sorted(S2))); nb=float(bv.max() if which is None else bv[which])
        if nb>cur or random.random()<np.exp((nb-cur)/T): S=S2; cur=nb
        if cur>best: best=cur; bestS=set(S)
        T*=.9997
    return best,bestS
out={}
for seed in range(4):
    b,S=sa_max(S0,i223,iters=15000,seed=seed,T0=.05)
    top=tuple(int(x) for x in ells[int(biasvec(np.array(sorted(S))).argmax())])
    print('223 seed',seed,'bias',round(b,5),'top',top,'ind',is_ind(S), flush=True)
    out['223_%d'%seed]={'bias':b,'top':top,'S':sorted(int(x) for x in S)}
for seed in range(2):
    b,S=sa_max(S0,None,iters=15000,seed=100+seed,T0=.05)
    top=tuple(int(x) for x in ells[int(biasvec(np.array(sorted(S))).argmax())])
    print('all seed',seed,'bias',round(b,5),'top',top,'ind',is_ind(S), flush=True)
    out['all_%d'%seed]={'bias':b,'top':top,'S':sorted(int(x) for x in S)}
json.dump(out,open('d3_33code_sa3.json','w'))