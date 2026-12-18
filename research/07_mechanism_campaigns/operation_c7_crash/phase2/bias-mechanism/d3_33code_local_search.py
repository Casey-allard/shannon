import json, numpy as np, itertools, random, time
rng=np.random.default_rng(0); random.seed(0)
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
V=[tuple(v) for v in d['vertices']]
w=np.exp(2j*np.pi/7)
ells=np.array([e for e in itertools.product(range(7),repeat=3) if e!=(0,0,0)])
# W[ell, idx] with idx = x*49+y*7+z
W=np.zeros((len(ells),343),dtype=complex)
for i,(a,b,c) in enumerate(ells):
    for x in range(7):
        for y in range(7):
            for z in range(7):
                W[i,49*x+7*y+z]=w**((a*x+b*y+c*z)%7)
def idx(v): return 49*v[0]+7*v[1]+v[2]
S=np.array(sorted(idx(v) for v in V))
def biasvec(S):
    return np.abs(W[:,S].sum(axis=1))/33
b0=biasvec(S)
o=np.argsort(b0)[::-1]
print('witness top 15 biases:')
for i in o[:15]: print('  ',tuple(ells[i]), round(b0[i],5))
i223=list(map(tuple,ells)).index((2,2,3)); i113=list(map(tuple,ells)).index((1,1,3))
print('bias at (1,1,3)',b0[i113],' at (2,2,3)',b0[i223])
adj=[[] for _ in range(343)]
for x in range(343):
    v=(x//49,(x//7)%7,x%7)
    for dd in itertools.product([-1,0,1],repeat=3):
        if dd==(0,0,0): continue
        u=tuple((v[k]+dd[k])%7 for k in range(3)); adj[x].append(49*u[0]+7*u[1]+u[2])
adjset=[set(a) for a in adj]
def local_search(obj, iters=12000, seed=0):
    S=set(int(x) for x in np.sort(rng.choice(343,33,replace=False)))
    # make independent by greedy from random
    while True:
        bad=[(x,y) for x in S for y in S if x<y and y in adjset[x]]
        if not bad: break
        x,y=random.choice(bad); S.discard(y)
        # add a random compatible vertex if size<33
        while len(S)<33:
            cand=[u for u in range(343) if u not in S and all(u not in adjset[v] for v in S)]
            if not cand: break
            S.add(random.choice(cand))
        if len(S)<33: break
    cur=obj(np.array(sorted(S))); best=cur; bestS=set(S); T=.02
    for it in range(iters):
        v=random.choice(tuple(S)); rem=S-{v}
        cand=[u for u in range(343) if u not in S and all(u not in adjset[t] for t in rem)]
        if not cand: continue
        u=random.choice(cand); S2=rem|{u}
        nb=obj(np.array(sorted(S2)))
        if nb>cur or random.random()<np.exp((nb-cur)/T): S=S2; cur=nb
        if cur>best: best=cur; bestS=set(S); print('   new best', round(best,5), flush=True)
        T*=.9995
    return best,bestS
def obj_global(S): b=biasvec(S); return float(b.max())
def obj_orbit(S,i): return float(biasvec(S)[i])
print('--- SA maximize global bias from witness ---')
bs=biasvec(S); print('initial',bs.max())
best,bestS=local_search(obj_global, iters=8000); print('best global bias',best)
print('--- SA maximize bias at (2,2,3) ---')
best2,bestS2=local_search(obj_orbit, iters=8000, seed=1) if False else (None,None)
# need obj with index: wrap
def obj223(S): return float(biasvec(S)[i223])
best2,bestS2=local_search(obj223, iters=8000); print('best bias at (2,2,3)',best2)
print('top biases of best223 code:')
bv=biasvec(np.array(sorted(bestS2))); oo=np.argsort(bv)[::-1]
for i in oo[:8]: print('   ',tuple(ells[i]), round(bv[i],5))