import numpy as np, itertools, math, json, sys, time
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask
THETA = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
def gmat(d, ty, N):
    xs = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    # type of each d in Z7^d as (n0,n1,n2,n3)
    mags = np.minimum(xs, 7-xs)
    cnt = np.stack([(mags==a).sum(1) for a in range(4)], axis=1)
    tmap = {t:i for i,t in enumerate(ty)}
    cidx = np.array([tmap[tuple(c)] for c in cnt])
    G = np.zeros((len(ty), len(ty)))
    for mi, m in enumerate(ty):
        w = []
        for a in range(4): w += [a]*m[a]
        phase = (xs @ np.array(w)) % 7
        ch = np.exp(2j*np.pi*phase/7)
        for ti in range(len(ty)):
            G[mi,ti] = ch[cidx==ti].sum().real / N[ti]
    return G
for d in (3,4):
    t0=time.time(); ex=build_K(d, exact=True); print('d',d,'buildK sec',round(time.time()-t0,2))
    ty=ex['types']; N=ex['N']; K=ex['K']
    print('  ntypes',len(ty),'Nsum',N.sum(),'7^d',7**d)
    i0=ty.index(tuple([d]+[0]*3)); print('  i0',i0,ty[i0])
    G = gmat(d, ty, N)
    print('  G shape', G.shape, 'max imag part?')
    # symmetry checks
    print('  G[:,i0] vs 1: ', np.abs(G[:,i0]-1).max())
    print('  relation G vs K/N_col:', np.abs(G - K/N[None,:]).max())
    print('  relation phi(K/N_row) vs G:', np.abs(K/N[:,None] - G).max(), np.abs(K/N[:,None] - G.T).max())
    # find if G equals phi up to row permutation
    phi=K/N[:,None]
    # compare sorted row patterns hash
    from collections import defaultdict
    def rowhash(M): return [tuple(np.round(np.sort(r),6)) for r in M]
    hs=defaultdict(list)
    for i,h in enumerate(rowhash(G)): hs[h].append(i)
    ok=sum(1 for i,h in enumerate(rowhash(phi)) if h in hs)
    print('  rows of phi matched in G (sorted):', ok, '/', len(ty))
    np.save(f'/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/G{d}.npy', G)
    np.save(f'/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/N{d}.npy', N)
    json.dump({'ty':[list(t) for t in ty], 'i0':i0, 'em':edge_mask(ty).astype(int).tolist()}, open(f'/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/meta{d}.json','w'))
    np.save(f'/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/phi{d}.npy', phi)
print('done')