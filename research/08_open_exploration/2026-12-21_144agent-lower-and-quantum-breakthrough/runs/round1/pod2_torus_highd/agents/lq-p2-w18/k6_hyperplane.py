#!/usr/bin/env python3
"""k=6 hyperplane construction: 10 dissociated columns u_i in U=F7^4, 11th w outside U.
P (5x11). F = T u (T+w) u (T-w), T = ternary sums of u_i. Inspect |T| and 4-cliques in A=G\\F."""
import itertools, json, time
import numpy as np
import qcore as Q

def get_space(n):
    N = 7 ** n
    POW = (7 ** np.arange(n, dtype=np.int64))
    idx = np.arange(N, dtype=np.int64)
    co = np.zeros((N, n), dtype=np.int64)
    t = idx.copy()
    for j in range(n):
        co[:, j] = t % 7; t //= 7
    return N, POW, co

N4, POW4, CO4 = get_space(4)
N5, POW5, CO5 = get_space(5)
B = Q.gen_B()

def build_dissociated_4(rng, ncols=10, C=1):
    """Greedy ternary-sum growth in F7^4; return vs (10 encoded cols) and T (S_10 bool over N4)."""
    S = np.zeros(N4, dtype=bool); S[0] = True
    vs = []
    for step in range(ncols):
        comp = np.nonzero(~S)[0]
        if len(comp) == 0:
            return None, S
        Sidx = np.nonzero(S)[0]; Sco = CO4[Sidx]
        if C == 1:
            v = int(rng.choice(comp))
        else:
            cand = comp[rng.choice(len(comp), size=min(len(comp), C), replace=False)]
            best = None; bestv = None
            for vv in cand:
                vv = int(vv); vco = CO4[vv]
                add = ((Sco + vco) % 7) @ POW4
                sub = ((Sco - vco) % 7) @ POW4
                val = int(S.sum() + (~S[add]).sum() + (~S[sub]).sum())
                if best is None or val < best:
                    best = val; bestv = vv
            v = bestv
        vco = CO4[v]
        S[((Sco + vco) % 7) @ POW4] = True
        S[((Sco - vco) % 7) @ POW4] = True
        vs.append(v)
    return vs, S

def embed4_to_5(vals4):
    # coords4 (0..6) -> coords5 same + leading 0 => same encoded base7 integer
    return np.array(vals4, dtype=np.int64)

def analyze_T(T_bool4, vs):
    """F = T u (T+w) u (T-w) in F7^5 with w=2401 (5th coord 1)."""
    T = np.nonzero(T_bool4)[0]
    w = 7 ** 4
    # embed T in F7^5 same encoding (5th digit 0)
    T5 = T.astype(np.int64)
    # coords of T in 5D
    co = np.zeros((len(T5), 5), dtype=np.int64)
    tt = T5.copy()
    for j in range(5):
        co[:, j] = tt % 7; tt //= 7
    wco = np.array([0, 0, 0, 0, 1], dtype=np.int64)
    Tp = ((co + wco) % 7) @ POW5
    Tm = ((co - wco) % 7) @ POW5
    Fenc = np.unique(np.concatenate([T5, Tp, Tm]))
    inF = np.zeros(N5, dtype=bool); inF[Fenc] = True
    Aenc = np.nonzero(~inF)[0]
    return int(len(Fenc)), Aenc, inF

def count_cliques(Aenc, inF):
    n = 5
    Ac = np.zeros((len(Aenc), n), dtype=np.int64)
    t = Aenc.copy()
    for j in range(n):
        Ac[:, j] = t % 7; t //= 7
    na = len(Aenc)
    # 4-clique: triples a<b<c with all pairwise diffs allowed
    # build adjacency bit masks
    masks = []
    for i in range(na):
        enc = ((Ac[i] - Ac) % 7) @ POW5
        M = ~inF[enc]
        masks.append(M)
    tri = 0; quad = 0; quad_ex = []
    for i in range(na):
        Mi = masks[i]
        js = np.nonzero(Mi)[0]
        for j in js:
            if j <= i: continue
            Mij = Mi & masks[j]
            ks = np.nonzero(Mij)[0]
            for k in ks:
                if k <= j: continue
                tri += 1
                # c > k adjacent to i,j,k
                cs = np.nonzero(Mij & masks[k])[0]
                for c in cs:
                    if c <= k: continue
                    quad += 1
                    if len(quad_ex) < 10:
                        quad_ex.append([int(Aenc[i]), int(Aenc[j]), int(Aenc[k]), int(Aenc[c])])
    return tri, quad, quad_ex

if __name__ == "__main__":
    rng = np.random.default_rng(31415)
    best = None
    t0 = time.time()
    for attempt in range(60):
        vs, T = build_dissociated_4(rng, ncols=10, C=1)
        if vs is None:
            continue
        Tsize = int(T.sum())
        rec = {"attempt": attempt, "Tsize": Tsize, "A_upper": N5 - 3 * Tsize}
        if best is None or Tsize < best[0]:
            best = (Tsize, vs, T)
        if attempt < 10 or Tsize < 2401:
            print(json.dumps(rec), flush=True)
        if Tsize < 2401:
            break
    print("best Tsize", best[0], "vs", best[1], "elapsed", round(time.time() - t0, 1))
    Tsize, vs, T = best
    P = np.zeros((5, 11), dtype=np.int64)
    for i, v in enumerate(vs):
        P[0:4, i] = CO4[int(v)]
    P[4, 10] = 1
    print("P rank", Q.f7_rank(P))
    Fsize, Aenc, inF = analyze_T(T, vs)
    print("Fsize", Fsize, "Aenc", len(Aenc))
    # check H valid via B
    M = (B.astype(np.int64) @ P.T) % 7
    enc = M @ POW5
    print("H∩B count (nonzero):", int(np.sum(enc == 0)) - 1)
    tri, quad, qex = count_cliques(Aenc, inF)
    print("triangles among A:", tri, "4-cliques:", quad, qex[:5])
    with open("k6_hyper_best.json", "w") as f:
        json.dump({"vs4": best[1], "Tsize": int(Tsize), "P": P.tolist(),
                   "Fsize": int(Fsize), "A_size": int(len(Aenc)),
                   "triangles": tri, "quad": quad, "quad_ex": qex}, f)
