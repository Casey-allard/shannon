#!/usr/bin/env python3
"""p92-w2 independent exploration: generate n21 D7721, verify baseline, study
pair-agreement / closure structure relevant to exact order DP."""
import json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
P = 7
K21 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)

def trit_table(m):
    idx = np.arange(3 ** m, dtype=np.int64)
    A = np.empty((len(idx), m), dtype=np.int8)
    z = idx.copy()
    for j in range(m - 1, -1, -1):
        A[:, j] = (z % 3).astype(np.int8) - 1
        z //= 3
    return A

def mitm_D(K, split=None):
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    a = n // 2 if split is None else split[0]
    b = n - a
    L = trit_table(a); R = trit_table(b)
    SL = (L.astype(np.int64) @ K[:, :a].T) % P
    SR = (R.astype(np.int64) @ K[:, a:].T) % P
    pw = np.array([P ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    lk = ((-SL) % P) @ pw
    rk = SR @ pw
    o = np.argsort(rk, kind="stable")
    rs = rk[o]
    lo = np.searchsorted(rs, lk, side="left")
    hi = np.searchsorted(rs, lk, side="right")
    cnt = hi - lo
    total = int(cnt.sum())
    li = np.repeat(np.arange(len(lk), dtype=np.int64), cnt)
    cum = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    ri = o[lo[li] + cum]
    D = np.hstack([L[li], R[ri]]).astype(np.int8)
    chk = (D.astype(np.int64) @ K.T) % P
    assert not np.any(chk)
    code = row_keys(D)
    o2 = np.argsort(code, kind="stable")
    return D[o2]

def row_keys(D):
    D = np.asarray(D, dtype=np.int64)
    code = np.zeros(D.shape[0], dtype=np.int64)
    for j in range(D.shape[1]):
        code = code * 3 + (D[:, j] + 1)
    return code

def phi_scalar(C):
    """Exact min Shannon entropy over 7-symbol distributions with collision C."""
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return math.log(7.0)
    best = float("inf")
    for m in range(2, 8):
        val = m * C - 1.0
        if val < -1e-13:
            continue
        val = max(val, 0.0)
        for k in range(1, m):
            l = m - k
            dd = math.sqrt(val / (k * l))
            a = (1.0 - k * dd) / m
            if a < -1e-12:
                continue
            a = max(a, 0.0); b = a + dd
            if b <= 0.0:
                continue
            H = -k * b * math.log(b)
            if a > 1e-300:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    return best

_PC = {}
def phi_vec(C):
    C = np.asarray(C, dtype=np.float64)
    flat = C.reshape(-1)
    out = np.empty_like(flat)
    for i, c in enumerate(flat.tolist()):
        v = _PC.get(c)
        if v is None:
            v = phi_scalar(c); _PC[c] = v
        out[i] = v
    return out.reshape(C.shape)

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)

def trie_levels(D, order, p):
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    dig = (D[:, order] + 1).astype(np.int64)
    parent = np.zeros(m, dtype=np.int64)
    mass = np.array([1.0])
    EP = []; EL = []; EC = []; nodes = []
    for lev in range(n):
        key = parent * 3 + dig[:, lev]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk))
        par = uk // 3
        mp = mass[par]
        ratio = mc / mp
        C = np.bincount(par, weights=ratio * ratio, minlength=len(mass))
        Cc = np.clip(C, 1.0 / 7.0, 1.0)
        EP.append(float(mass @ phi_vec(Cc)))
        EL.append(float(mass @ (-np.log(Cc))))
        EC.append(float(mass @ Cc))
        nodes.append(len(uk))
        parent = inv; mass = mc
    return np.array(EP), np.array(EL), np.array(EC), np.array(nodes)

def main():
    t0 = time.time()
    D = mitm_D(K21, split=(10, 11))
    m, n = D.shape
    wt = np.count_nonzero(D, axis=1).astype(np.int64)
    hist = {int(i): int(c) for i, c in enumerate(np.bincount(wt, minlength=n + 1)) if c}
    print("D shape", D.shape, "Z rows", m, "distinct rows", len(np.unique(row_keys(D))), "t", time.time()-t0)
    print("weight hist", hist)
    w = np.exp(wt * math.log(U1)); Z = float(w.sum()); p = w / Z
    Ea = float(p @ wt); target = Ea * LN1U
    EP, EL, EC, nodes = trie_levels(D, np.arange(n), p)
    Rphi = float(EP.sum()) - target
    R2 = float(EL.sum()) - target
    RJ = float(-np.log(EC).sum()) - target
    print("target %.17g Rphi %.17g R2 %.17g RJ %.17g" % (target, Rphi, R2, RJ))
    print("identity nodes", nodes.tolist())
    # check phi m<=3 vs full
    rng = np.random.default_rng(0)
    Cs = np.concatenate([np.linspace(0.34, 0.999, 200), rng.uniform(1/3, 1, 500)])
    def phi_upto(C, mm):
        best = float("inf")
        for m_ in range(2, mm+1):
            val = max(m_*C-1, 0.0)
            for k in range(1, m_):
                l = m_-k; dd = math.sqrt(val/(k*l)); a=(1-k*dd)/m_; a=max(a,0.0); b=a+dd
                if b<=0: continue
                H=-k*b*math.log(b) - (l*a*math.log(a) if a>1e-300 else 0.0)
                if H<best: best=H
        return best
    diffs = []
    for C in Cs:
        d3 = phi_upto(float(C), 3) - phi_scalar(float(C))
        diffs.append(d3)
    diffs = np.array(diffs)
    print("phi m<=3 minus full: min %.3g max %.3g nonzero %d/%d" % (diffs.min(), diffs.max(), np.count_nonzero(np.abs(diffs) > 1e-14), len(diffs)))
    # where is max diff
    i = int(np.argmax(diffs)); print("max diff at C=%.6f diff=%.6g" % (Cs[i], diffs[i]))

    # pair agreement statistics
    t1 = time.time()
    Dg = (D.astype(np.int64) + 1).astype(np.uint8)  # 0,1,2
    # process pairs in blocks
    eq_counts = np.zeros(22, dtype=np.int64)
    uniq_agr = {}
    Agrs = []
    for i in range(m):
        # compare row i with rows j>i
        eq = (Dg[i+1:] == Dg[i][None, :])
        # pack 21 bits
        bits = (eq.astype(np.uint32) << np.arange(n, dtype=np.uint32)[None, :])
        mask = bits.sum(axis=1, dtype=np.uint32)
        Agrs.append(mask)
        u, c = np.unique(mask, return_counts=True)
        for uu, cc in zip(u.tolist(), c.tolist()):
            uniq_agr[uu] = uniq_agr.get(uu, 0) + cc
    Agrs = np.concatenate(Agrs)
    print("pairs", len(Agrs), "distinct agreement masks", len(uniq_agr), "t", time.time()-t1)
    # distribution by popcount
    pc = np.array([bin(k).count("1") for k in uniq_agr])
    cnts = np.array(list(uniq_agr.values()))
    for k in range(n+1):
        sel = pc == k
        if sel.any():
            print("  popcount %2d: distinct %6d pairs %9d" % (k, int(sel.sum()), int(cnts[sel].sum())))
    # closure transform over all 2^21 subsets -> closed sets (used by 03_extra_checks)
    full = (1 << n) - 1
    f = np.full(1 << n, full, dtype=np.uint32)
    u = np.unique(Agrs)
    f[u] = u
    idx = np.arange(1 << n, dtype=np.uint32)
    for b in range(n):
        step = 1 << b
        f[idx[((idx >> b) & 1) == 0]] &= f[idx[((idx >> b) & 1) == 1]]
    closed = (f == idx)
    cs = np.nonzero(closed)[0].astype(np.uint32)
    print("closed sets:", len(cs), "t", time.time()-t0)
    # save D and closed sets for C++/checks (regenerable, no huge intermediates)
    np.save(os.path.join(OUT, "D21.npy"), D)
    np.save(os.path.join(OUT, "closed_sets.npy"), cs)
    with open(os.path.join(OUT, "01_explore.json"), "w") as fh:
        json.dump({"D_shape": list(D.shape), "weight_hist": hist, "Z": Z, "Ea": Ea,
                   "target": target, "R_phi": Rphi, "R2": R2, "RJ": RJ,
                   "nodes_identity": nodes.tolist(),
                   "distinct_agreement_masks": len(uniq_agr),
                   "closed_sets": int(len(cs)),
                   "seconds": time.time()-t0}, fh, indent=1)

if __name__ == "__main__":
    main()
