import json, numpy as np, itertools, random
w=np.exp(2j*np.pi/7)
ells=np.array([e for e in itertools.product(range(7),repeat=3) if e!=(0,0,0)])
W=np.zeros((len(ells),343),dtype=complex)
for i,(a,b,c) in enumerate(ells):
    for x in range(7):
        for y in range(7):
            for z in range(7): W[i,49*x+7*y+z]=w**((a*x+b*y+c*z)%7)
adjset=[set() for _ in range(343)]
for x in range(343):
    v=(x//49,(x//7)%7,x%7)
    for dd in itertools.product([-1,0,1],repeat=3):
        if dd==(0,0,0): continue
        u=tuple((v[k]+dd[k])%7 for k in range(3)); adjset[x].add(49*u[0]+7*u[1]+u[2])
def biasvec(S): return np.abs(W[:,S].sum(axis=1))/len(S)
def is_ind(S):
    S=set(int(x) for x in S); return all(y not in adjset[x] for x in S for y in S if x<y)
out=json.load(open('d3_33code_sa_results.json'))
for k,v in out.items():
    S=set(v['S']); print(k,'size',len(S),'ind',is_ind(S),'bias',round(v['bias'],5),'top',v['top'], 'toptype', tuple(sorted(abs(t) for t in v['top'])))
# random greedy sizes
random.seed(0)
sizes=[]
for t in range(30):
    order=list(range(343)); random.shuffle(order); S=set()
    for x in order:
        if all(x not in adjset[y] for y in S): S.add(x)
    sizes.append(len(S))
print('random greedy sizes', sorted(sizes)[-10:], 'max', max(sizes), 'mean', sum(sizes)/len(sizes))