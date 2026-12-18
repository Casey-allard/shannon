import itertools, json, numpy as np, time

def census(p, n):
    t0=time.time()
    N = p**n
    coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
    strides = np.array([p**(n-1-i) for i in range(n)], dtype=np.int64)
    d = np.minimum(coords, p - coords)
    is_edge = np.all(d <= 1, axis=1) & np.any(coords != 0, axis=1)
    inv = {k: pow(k, -1, p) for k in (1, 2, 3)}
    def ctr(S):
        k = len(S); c = (inv[k] * coords[list(S)].sum(0)) % p
        return tuple(sorted(int(x) for x in ((coords[list(S)] - c) % p @ strides)))
    # adjacency list of non-edge graph
    nb = [set() for _ in range(N)]
    for i in range(N):
        for j in range(i+1, N):
            if not is_edge[int((coords[j]-coords[i]) % p @ strides)]:
                nb[i].add(j); nb[j].add(i)
    pair_reps = set(); tri_reps = set()
    for i in range(N):
        js = sorted(x for x in nb[i] if x > i)
        for a in range(len(js)):
            j = js[a]; pair_reps.add(ctr((i, j)))
            for b in range(a+1, len(js)):
                k = js[b]
                if k in nb[j]: tri_reps.add(ctr((i, j, k)))
    # full G orbit counts via B_n canonicalization of translation reps
    perms = list(itertools.permutations(range(n)))
    signs = list(itertools.product([1, -1], repeat=n))
    def canon(rep):
        best = None
        pts = coords[list(rep)]
        for pm in perms:
            q = pts[:, list(pm)]
            for sg in signs:
                im = tuple(sorted(int(x) for x in ((q * np.array(sg)) % p @ strides)))
                if best is None or im < best: best = im
        return best
    o2 = len({canon(r) for r in pair_reps})
    o3 = len({canon(r) for r in tri_reps})
    r = dict(p=p, n=n, N=N, K2=len(pair_reps), K3=len(tri_reps), K=1+len(pair_reps)+len(tri_reps),
             orbit_counts={1:1, 2:o2, 3:o3}, secs=round(time.time()-t0,1))
    return r

out = {}
for (p,n) in [(5,2),(5,3),(7,2),(7,3)]:
    r = census(p,n); out[f'C{p}^{n}'] = r; print(r, flush=True)
out['C7^4_level2_only'] = dict(K2=1161, note='Stage41: 1161 states = 1 + 1160 pair classes; full level-3 states not enumerated')
json.dump(out, open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/results/state_census.json','w'), indent=2)
print('wrote state_census.json')