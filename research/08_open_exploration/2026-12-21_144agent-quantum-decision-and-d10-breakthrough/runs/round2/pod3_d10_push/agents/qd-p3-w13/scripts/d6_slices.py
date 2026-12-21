"""Alternate d5 codes from projections/fibres of the d6 M=1120 seed.

Slice the d6 seed by the 6th coordinate x6=c (each slice is an independent set
in Z7^5 after dropping x6).  Adjacent slices c,c+1 are already cross-independent
in Z7^5 (because they were cross-independent already in Z7^6).  Non-adjacent
slices carry no d6 constraint and may have d5 conflicts after projection.
Union of consecutive cyclic slices 0,1,2 (or any 3 consecutive): only the two
end slices can conflict; max independent subset = total - max bipartite matching
(Konig).  We compute exact maximum matchings with scipy's Hopcroft-Karp.
"""
import sys, os, json, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from d5_tools import *

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'outputs')
D6_FILE = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"

def load_d6():
    with open(D6_FILE) as f: obj=json.load(f)
    pts = obj['points'] if isinstance(obj,dict) and 'points' in obj else obj
    return np.array(pts, dtype=np.int64)

def conflict_matrix(A, B):
    """bool (len(A),len(B)) for d5 confusability."""
    A = np.asarray(A, dtype=np.int64); B = np.asarray(B, dtype=np.int64)
    diff = np.abs(A[:, None, :] - B[None, :, :])
    cyc = np.minimum(diff, 7 - diff)
    return np.all(cyc <= 1, axis=2)

def max_matching(conf):
    m, n = conf.shape
    if m == 0 or n == 0 or not conf.any():
        return 0, None
    # maximum_bipartite_matching doesn't accept explicit zeros; permute to 1s
    g = csr_matrix(conf.astype(np.int8))
    match = maximum_bipartite_matching(g, perm_type='column')
    # count matched left vertices
    matched = int(np.sum(match >= 0))
    return matched, match

def extract_independent_set(A, B, conf, match, target=367, rng=None):
    """From A union B minus a minimum vertex cover choose target independent points.
    Standard: left unmatched + right unreachable alternating?  Simpler greedy from
    a larger independent set given by removing matched left?  We use Konig cover
    via alternating paths from unmatched left vertices."""
    m, n = conf.shape
    # match maps left i -> right j or -1
    left_match = match
    # build right->left
    right_match = -np.ones(n, dtype=np.int64)
    for i, j in enumerate(left_match):
        if j >= 0: right_match[j] = i
    # alternating reachability from unmatched left
    reachL = np.zeros(m, dtype=bool); reachR = np.zeros(n, dtype=bool)
    from collections import deque
    dq = deque()
    for i in range(m):
        if left_match[i] < 0:
            reachL[i] = True; dq.append(i)
    while dq:
        i = dq.popleft()
        # follow non-matching edges? For Konig: from left via unmatched edges to right,
        # from right via matched edge to left.
        js = np.flatnonzero(conf[i])
        for j in js:
            if left_match[i] == j: continue
            if not reachR[j]:
                reachR[j] = True
                i2 = right_match[j]
                if i2 >= 0 and not reachL[i2]:
                    reachL[i2] = True; dq.append(i2)
    # min vertex cover = (L \ reachL) union (R intersect reachR)
    keepA = reachL            # keep left vertices in reachL
    keepB = ~reachR           # keep right vertices not in reachR
    indA = A[keepA]; indB = B[keepB]
    ind = np.concatenate([indA, indB], axis=0)
    # should be independent
    ok, pair = check_independent([tuple(x) for x in ind.tolist()])
    assert ok, pair
    return ind

def main():
    d6 = load_d6()
    print("d6 shape", d6.shape, flush=True)
    slices = {}
    for c in range(7):
        s = d6[d6[:, 5] == c][:, :5]
        slices[c] = s
        print("slice", c, "size", len(s), flush=True)
    results = []
    # 1) all pairs of slices shift 0
    for a in range(7):
        for b in range(a+1, 7):
            A = slices[a]; B = slices[b]
            conf = conflict_matrix(A, B)
            mm, match = max_matching(conf)
            total = len(A) + len(B)
            results.append({"kind":"pair","a":a,"b":b,"sizes":[len(A),len(B)],
                            "edges":int(conf.sum()),"matching":mm,"max_independent":total-mm})
    results.sort(key=lambda r: -r['max_independent'])
    print("Top pairs:", [(r['a'],r['b'],r['sizes'],r['matching'],r['max_independent']) for r in results[:8]], flush=True)
    # 2) triples of consecutive slices (a,a+1,a+2): only a vs a+2 conflicts (mod 7)
    triples=[]
    for a in range(7):
        c1 = (a+1)%7; c2=(a+2)%7
        A=slices[a]; B=slices[c1]; C=slices[c2]
        conf = conflict_matrix(A, C)
        mm, match = max_matching(conf)
        total=len(A)+len(B)+len(C)
        triples.append({"kind":"triple","slices":[a,c1,c2],"sizes":[len(A),len(B),len(C)],
                        "edges_ac":int(conf.sum()),"matching_ac":mm,"max_independent":total-mm})
        print("triple",a,c1,c2,"sizes",len(A),len(B),len(C),"match AC",mm,"max indep",total-mm, flush=True)
    results.extend(triples)
    # materialize the best triple/pair if >=367
    best = max(results, key=lambda r: r['max_independent'])
    print("BEST", best, flush=True)
    if best['max_independent'] >= 367:
        if best['kind']=='triple':
            a,c1,c2=best['slices']
            A=slices[a]; B=slices[c1]; C=slices[c2]
            conf=conflict_matrix(A,C); mm,match=max_matching(conf)
            ind=extract_independent_set(A,C,conf,match)
            full=np.concatenate([ind,B],axis=0)
            ok,pair=check_independent([tuple(x) for x in full.tolist()])
            print("full independent",ok,len(full))
            assert ok
            rng=np.random.default_rng(0)
            # choose 367 subset to maximise t: try random removals of excess
            excess=len(full)-367
            bestsub=None; bestt=-1
            for trial in range(50):
                idx=np.sort(rng.choice(len(full), size=367, replace=False))
                sub=full[idx]
                cen=census([tuple(x) for x in sub.tolist()])
                if cen['t']>bestt:
                    bestt=cen['t']; bestsub=sub.copy()
            print("triple subset t",bestt)
            np.save(os.path.join(OUT,'d6_triple_best_M367.npy'), np.array(sorted(bestsub.tolist()),dtype=np.int64))
            results.append({"kind":"materialized_triple","t":bestt,"M":367})
        else:
            a,b=best['a'],best['b']; A=slices[a]; B=slices[b]
            conf=conflict_matrix(A,B); mm,match=max_matching(conf)
            ind=extract_independent_set(A,B,conf,match)
            rng=np.random.default_rng(0)
            bestt=-1; bestsub=None
            for trial in range(100):
                idx=np.sort(rng.choice(len(ind), size=367, replace=False))
                sub=ind[idx]; cen=census([tuple(x) for x in sub.tolist()])
                if cen['t']>bestt: bestt=cen['t']; bestsub=sub.copy()
            print("pair subset t",bestt)
            np.save(os.path.join(OUT,'d6_pair_best_M367.npy'), np.array(sorted(bestsub.tolist()),dtype=np.int64))
            results.append({"kind":"materialized_pair","t":bestt,"M":367})
    with open(os.path.join(OUT,'d6_slices_results.json'),'w') as f: json.dump(results,f,indent=1)

if __name__=='__main__':
    main()
