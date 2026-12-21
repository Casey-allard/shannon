#!/usr/bin/env python3
"""Search valid k=6 H (dissociated 11-column sets in F7^5); measure |F|, |A|, triangles, 4-cliques."""
import itertools, json, sys, time
import numpy as np
import qcore as Q

N5 = 7 ** 5
POW5 = (7 ** np.arange(5, dtype=np.int64))
IDX5 = np.arange(N5, dtype=np.int64)
CO5 = np.zeros((N5, 5), dtype=np.int64)
_t = IDX5.copy()
for _j in range(5):
    CO5[:, _j] = _t % 7
    _t //= 7
B = Q.gen_B()

def gen_dissociated(rng, ncols=11, choose="random"):
    S = np.zeros(N5, dtype=bool); S[0] = True
    vs = []
    for step in range(ncols):
        comp = np.nonzero(~S)[0]
        if len(comp) == 0:
            return None
        Sidx = np.nonzero(S)[0]
        Sco = CO5[Sidx]
        if choose == "random":
            v = int(rng.choice(comp))
        else:
            cand = comp[rng.choice(len(comp), size=min(len(comp), 8), replace=False)]
            best = None; bestv = None
            for vv in cand:
                vv = int(vv)
                vco = CO5[vv]
                add = ((Sco + vco) % 7) @ POW5
                sub = ((Sco - vco) % 7) @ POW5
                val = int(S.sum() + (~S[add]).sum() + (~S[sub]).sum())
                if best is None or val < best:
                    best = val; bestv = vv
            v = bestv
        vco = CO5[v]
        S[((Sco + vco) % 7) @ POW5] = True
        S[((Sco - vco) % 7) @ POW5] = True
        vs.append(v)
    return vs

def P_from_vs(vs):
    C = np.zeros((11, 5), dtype=np.int64)
    for i, v in enumerate(vs):
        v = int(v)
        for j in range(5):
            C[i, j] = v % 7; v //= 7
    return C.T.copy()

def complement_stats(P):
    M = (B.astype(np.int64) @ P.T) % 7
    enc = M @ POW5
    Fenc = np.unique(enc)
    inF = np.zeros(N5, dtype=bool); inF[Fenc] = True
    Aenc = np.nonzero(~inF)[0]
    return int(len(Fenc)), Aenc, inF

def triangle_count(Aenc, inF):
    Ac = np.zeros((len(Aenc), 5), dtype=np.int64)
    t = Aenc.copy()
    for j in range(5):
        Ac[:, j] = t % 7; t //= 7
    na = len(Aenc)
    M = np.zeros((na, na), dtype=bool)
    for i in range(na):
        enc = ((Ac[i] - Ac) % 7) @ POW5
        M[i] = ~inF[enc]
    # triangles: i<j<k pairwise allowed
    cnt = 0; tri = []
    for i in range(na):
        js = np.nonzero(M[i])[0]
        for j in js:
            if j <= i: continue
            ks = np.nonzero(M[i] & M[j])[0]
            for k in ks:
                if k <= j: continue
                cnt += 1
                if len(tri) < 5:
                    tri.append([int(Aenc[i]), int(Aenc[j]), int(Aenc[k])])
    return cnt, tri

if __name__ == "__main__":
    n_samples = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 900
    mode = sys.argv[3] if len(sys.argv) > 3 else "random"
    rng = np.random.default_rng(seed)
    t0 = time.time()
    stats = []
    best = None
    for t in range(n_samples):
        vs = gen_dissociated(rng, choose=mode)
        if vs is None:
            continue
        P = P_from_vs(vs)
        if Q.f7_rank(P) != 5:
            continue
        Fsize, Aenc, inF = complement_stats(P)
        rec = {"t": t, "F": Fsize, "A": int(len(Aenc))}
        if best is None or len(Aenc) > best[0]:
            best = (len(Aenc), vs, P, rec)
            tri, tri_list = triangle_count(Aenc, inF) if len(Aenc) >= 60 else (0, [])
            rec["tri"] = tri
            rec["tri_list"] = tri_list
        stats.append(rec)
        print(json.dumps(rec), flush=True)
    print("elapsed", round(time.time() - t0, 1))
    if stats:
        As = [s["A"] for s in stats]
        print("A min/mean/max", min(As), round(sum(As)/len(As), 1), max(As))
        print("best vs", best[1], "A=", best[0])
        with open("k6_search_best.json", "w") as f:
            json.dump({"best_A": best[0], "vs": best[1], "P": best[2].tolist(),
                       "stats": stats, "seed": seed, "mode": mode}, f)
