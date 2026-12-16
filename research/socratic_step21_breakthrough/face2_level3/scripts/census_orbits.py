import itertools, numpy as np

def census(n, p=7):
    N = p**n
    coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int32)
    strides = np.array([p**(n-1-i) for i in range(n)], dtype=np.int32)
    d = np.minimum(coords, p-coords)
    is_edge = np.all(d <= 1, axis=1) & np.any(coords != 0, axis=1)
    # stabilizer B_n = {±1}^n x S_n
    perms = list(itertools.permutations(range(n)))
    signs = list(itertools.product([1,-1], repeat=n))
    # build B_n action table
    b = np.zeros((len(perms)*len(signs), N), dtype=np.int32)
    for bi,(pm,sg) in enumerate((pm,sg) for pm in perms for sg in signs):
        b[bi] = ((coords[:, list(pm)] * np.array(sg)) % p @ strides)
    # independent 3-sets, centroid-gauge
    # centroid:= 3^{-1} sum  (for p=5,7 and n arbitrary: use integer inverse mod p of 3)
    inv3 = pow(3,-1,p)
    # translate so centroid 0: since translation-invariant, canonical rep = centered
    def centered(S):
        c = (inv3 * sum(coords[x] for x in S)) % p
        return tuple(sorted(int((coords[x]-c) % p @ strides) for x in S))
    ind3 = set()
    for a in range(N):
        xa = coords[a]
        for bb in range(a+1, N):
            if is_edge[int((coords[bb]-xa)%p @ strides)]: continue
            for c in range(bb+1, N):
                if is_edge[int((coords[c]-xa)%p @ strides)]: continue
                if is_edge[int((coords[c]-coords[bb])%p @ strides)]: continue
                ind3.add(centered((a,bb,c)))
    # orbits under B_n (on centered reps)
    seen=set(); orbs=[]
    for T in ind3:
        if T in seen: continue
        orb=set()
        for bi in range(len(b)):
            key = centered(tuple(int(b[bi,x]) for x in T))
            orb.add(key)
        seen |= orb
        orbs.append(len(orb))
    # pairs (level-2) orbits
    ind2 = set()
    for a in range(N):
        for bb in range(a+1,N):
            if is_edge[int((coords[bb]-coords[a])%p @ strides)]: continue
            ind2.add(centered((a,bb)))
    seen2=set(); orbs2=[]
    for T in ind2:
        if T in seen2: continue
        orb=set()
        for bi in range(len(b)):
            key = centered(tuple(int(b[bi,x]) for x in T))
            orb.add(key)
        seen2 |= orb; orbs2.append(len(orb))
    print(f'p={p} n={n}: N={N} |ind3 centered|={len(ind3)} |B-orbit3|={len(orbs)} sizes(sample {sorted(orbs)[:5]}... max {max(orbs) if orbs else 0}) |pair orbits|={len(orbs2)} |pair centered reps|={len(ind2)}')
    return len(ind3),len(orbs),len(orbs2)

census(2,7)
census(3,7)
census(2,5)
census(3,5)
census(2,7)