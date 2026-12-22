#!/usr/bin/env python3
"""Reconstruct n21 D7721 signed kernel D from K, verify baseline, analyze structure."""
import itertools, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
P = 7; N = 21
K = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)

def rref7(M):
    M = np.array(M, dtype=np.int64) % 7
    nr, nc = M.shape; r = 0; piv = []
    for c in range(nc):
        pr = next((i for i in range(r, nr) if M[i, c]), None)
        if pr is None: continue
        if pr != r: M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(nr):
            if i != r and M[i, c]:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % 7
        piv.append(c); r += 1
        if r == nr: break
    return M[:r], piv

def hitting_bad(K, chunk=65536):
    # all nonzero coefficient vectors in F7^7 via int16 loops of mixed radix
    cnt = 0; total = 0
    for c0 in range(7):
        for c1 in range(7):
            for c2 in range(7):
                for c3 in range(7):
                    for c4 in range(7):
                        for c5 in range(7):
                            for c6 in range(7):
                                if not (c0 or c1 or c2 or c3 or c4 or c5 or c6): continue
                                v = (c0*K[0] + c1*K[1] + c2*K[2] + c3*K[3] + c4*K[4] + c5*K[5] + c6*K[6]) % 7
                                total += 1
                                if not np.any((v==3)|(v==4)): cnt += 1
    return cnt, total

def buildD(K, split=10):
    n = K.shape[1]; nL = split; nR = n - split
    t0 = time.time()
    DL = np.array(list(itertools.product((0,1,6), repeat=nL)), dtype=np.int8)
    DR = np.array(list(itertools.product((0,1,6), repeat=nR)), dtype=np.int8)
    WL = (DL != 0).sum(1).astype(np.int16); WR = (DR != 0).sum(1).astype(np.int16)
    pow7 = (7 ** np.arange(6, -1, -1)).astype(np.int64)
    def keys(D, Kpart, neg=False):
        V = (D.astype(np.int64) @ (Kpart.astype(np.int64).T)) % 7
        if neg: V = (7 - V) % 7
        return (V * pow7).sum(1)
    kL = keys(DL, K[:, :nL]); kR = keys(DR, K[:, nL:], neg=True)
    oL = np.argsort(kL, kind="stable"); oR = np.argsort(kR, kind="stable")
    sL = kL[oL]; sR = kR[oR]
    common = np.intersect1d(sL, sR)
    li0 = np.searchsorted(sL, common, "left"); li1 = np.searchsorted(sL, common, "right")
    ri0 = np.searchsorted(sR, common, "left"); ri1 = np.searchsorted(sR, common, "right")
    na = li1 - li0; nb = ri1 - ri0; counts = na * nb
    total = int(counts.sum())
    grp = np.repeat(np.arange(len(common)), counts)
    starts = np.cumsum(counts) - counts
    pos = np.arange(total, dtype=np.int64) - np.repeat(starts, counts)
    nb_g = nb[grp]; a_off = pos // nb_g; b_off = pos % nb_g
    Aidx = oL[li0[grp] + a_off]; Bidx = oR[ri0[grp] + b_off]
    D = np.hstack([DL[Aidx], DR[Bidx]]).astype(np.int8)
    wt = (WL[Aidx] + WR[Bidx]).astype(np.int8)
    # sort rows lexicographically for canonical artifact
    rank = np.zeros(total, dtype=np.int64)
    for j in range(n):
        rank = rank * 3 + (D[:, j].astype(np.int64) + 1)
    ordr = np.argsort(rank)
    return D[ordr], wt[ordr], {"combine_seconds": round(time.time()-t0, 2),
        "n_keys_left": int(len(kL)), "n_keys_right": int(len(kR)),
        "n_common_keys": int(len(common)), "sum_counts": total}

if __name__ == "__main__":
    t0 = time.time()
    R, piv = rref7(K)
    res = {"K": K.tolist(), "RREF_equal_K": bool(np.array_equal(R, K % 7)),
           "rank": len(piv), "pivots": [int(x) for x in piv]}
    print("RREF rank", len(piv), "pivots", piv, "K is RREF:", res["RREF_equal_K"], flush=True)
    bad, total = hitting_bad(K)
    res["hitting_bad"] = int(bad); res["nonzero_codewords"] = int(total)
    print("hitting bad", bad, "of", total, flush=True)
    D, wt, meta = buildD(K)
    res["buildD"] = meta
    res["D_size"] = int(D.shape[0]); res["n"] = int(D.shape[1])
    res["weight_hist"] = {int(w): int(c) for w, c in zip(*np.unique(wt, return_counts=True))}
    res["wt_max"] = int(wt.max()); res["wt_min"] = int(wt.min())
    print("D", D.shape, "weight hist", res["weight_hist"], "meta", meta, flush=True)
    # verify every D row satisfies K d = 0 and D is unique
    syn = (D.astype(np.int64) @ K.T) % 7
    res["all_in_kernel"] = bool(not np.any(syn))
    res["rows_unique"] = bool(len(np.unique(D, axis=0)) == len(D))
    # verify all ternary vectors in kernel found: count should equal 1 + number of nonzero kernel signed vectors
    np.save(os.path.join(OUT, "D7721.npy"), D)
    np.save(os.path.join(OUT, "wt7721.npy"), wt)
    # baseline metrics
    u1 = 1.0/(2.0*math.cos(math.pi/7.0))
    w = np.exp(wt.astype(np.float64)*math.log(u1)); Z = float(w.sum()); p = w / Z
    res["u1"] = u1; res["Z"] = Z
    Ea = float(wt @ p); target = Ea * math.log(1.0/u1)
    res["Ea"] = Ea; res["target"] = target
    Cfull = float(p @ p); res["Cfull"] = Cfull
    res["Rfull"] = float(-math.log(Cfull) - target)
    # trie baseline
    def phi_scalar(C):
        if C >= 1.0: return 0.0
        if C <= 1.0/7.0: return math.log(7.0)
        best = float("inf")
        for m in range(2, 8):
            val = m*C - 1.0
            if val < -1e-13: continue
            val = max(val, 0.0)
            for k in range(1, m):
                l = m - k
                dd = math.sqrt(val/(k*l))
                a = (1.0 - k*dd)/m
                if a < -1e-12: continue
                b = a + dd
                if b <= 0.0: continue
                H = -k*b*math.log(b)
                if a > 1e-300: H -= l*a*math.log(a)
                if H < best: best = H
        if best == float("inf"): raise ValueError(C)
        return best
    phi_cache = {}
    def phi_vec(C):
        C = np.asarray(C, dtype=np.float64)
        flat = C.reshape(-1); out = np.empty_like(flat)
        for i, c in enumerate(flat.tolist()):
            v = phi_cache.get(c)
            if v is None:
                v = phi_scalar(c); phi_cache[c] = v
            out[i] = v
        return out.reshape(C.shape)
    dig = D.astype(np.int64).copy(); dig[dig == 6] = -1; dig = dig + 1
    parent = np.zeros(len(D), dtype=np.int64); mass = np.array([1.0])
    EL = np.zeros(N); EP = np.zeros(N); EC = np.zeros(N)
    for lev in range(N):
        key = parent * 3 + dig[:, lev]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk)).astype(np.float64)
        par = (uk // 3).astype(np.int64)
        mp = mass[par]; ratio = mc / mp
        C = np.bincount(par, weights=ratio*ratio, minlength=len(mass)).astype(np.float64)
        Cc = np.clip(C, 1.0/7.0, 1.0)
        EC[lev] = float(mass @ Cc); EL[lev] = float(mass @ (-np.log(Cc)))
        EP[lev] = float(mass @ phi_vec(Cc))
        parent = inv.astype(np.int64); mass = mc
    res["Rphi"] = float(EP.sum() - target)
    res["R2"] = float(EL.sum() - target)
    res["RJ"] = float(-np.log(EC).sum() - target)
    res["EP_identity"] = EP.tolist(); res["EL_identity"] = EL.tolist()
    res["E_phi_direct"] = float(EP.sum()); res["E_R2_direct"] = float(EL.sum())
    res["seconds"] = round(time.time()-t0, 2)
    print(json.dumps({k: res[k] for k in ["D_size","weight_hist","all_in_kernel","rows_unique","Z","Ea","target","Cfull","Rphi","R2","RJ","Rfull","seconds"]}, indent=1), flush=True)
    with open(os.path.join(OUT, "01_build_D.json"), "w") as f:
        json.dump(res, f, indent=1)
