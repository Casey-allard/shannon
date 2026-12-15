"""INDEPENDENT verifier for Seat-U ceiling certificates (shares no code with u_*.py).

usage: v_ceiling_cert.py cert_prefix
Reads cert_prefix.json / .npz and re-derives everything from explicit words:
  1. enumerates every marked pattern (labels over the light letters, gap letters over the heavy
     letters) of level <= L, expands its class into explicit words, decides self-feasibility
     at zone length m by brute force on explicit words (at length min(m, 2l), padding lemma);
  2. decides adjacency between classes by explicit words at length min(m, l1+l2);
  3. recomputes every class weight as an exact integer sum over explicit words of length m;
  4. checks that the certificate's vertex list = self-feasible classes minus dominated ones, that every
     omitted class is dominated by a listed one (closed nbhd containment + weight), and that merged
     groups are cliques with all-pairs adjacency and max weight;
  5. recomputes UB = lambda_max(C - Y) with a float Cholesky of (t I - M) and a Higham residual
     bound, and the tilted tail bound from the stored base dual;
  6. prints the certified ceiling and compares with the target.
"""
import sys, json, itertools, math
from fractions import Fraction
import numpy as np
import mpmath as mp

mp.mp.dps = 40
GRAPHS = {
    "Pstar": ("BAVHD", {"B": 359, "A": 19, "V": 8, "H": 8, "D": 348},
              ["BA", "AV", "VH", "HD", "DB"], "BD", "AVH"),
    "H6": ("BAVHDN", {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322},
           ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD"),
}


def setup(bn):
    let, wt, ed, heavy, light = GRAPHS[bn]
    idx = {c: i for i, c in enumerate(let)}
    k = len(let)
    T = np.eye(k, dtype=bool)
    for e in ed:
        T[idx[e[0]], idx[e[1]]] = T[idx[e[1]], idx[e[0]]] = True
    return let, wt, T, heavy, light, idx


def class_words(lam, gaps, m):
    """explicit words (strings) of the class at length m"""
    l = len(lam)
    out = []
    for S in itertools.combinations(range(m), l):
        wch = []
        j = 0
        for pos in range(m):
            if j < l and S[j] == pos:
                wch.append(lam[j]); j += 1
            else:
                wch.append(gaps[j])
        out.append("".join(wch))
    return out


def as_arr(words, idx):
    return np.array([[idx[c] for c in w] for w in words], dtype=np.int8).reshape(len(words), -1)


def any_conf(W1, W2, T, exclude_diag=False):
    if len(W1) == 0 or len(W2) == 0:
        return False
    M = np.ones((len(W1), len(W2)), bool)
    for c in range(W1.shape[1]):
        M &= T[W1[:, c][:, None], W2[:, c][None, :]]
    if exclude_diag:
        np.fill_diagonal(M, False)
    return bool(M.any())


def main():
    pre = sys.argv[1]
    with open(pre + ".json") as fh:
        J = json.load(fh)
    Z = np.load(pre + ".npz")
    bn, m, L = J["base"], int(J["m"]), int(J["L"])
    let, wt, T, heavy, light, idx = setup(bn)
    assert [wt[c] for c in let] == J["weights"], "weights mismatch"
    Lm = min(L, m)
    # 1. all patterns, self-feasibility
    pats = []
    for l in range(Lm + 1):
        for lam in itertools.product(light, repeat=l):
            gl = [heavy[0] * (l + 1)] if l == m else ["".join(g) for g in itertools.product(heavy, repeat=l + 1)]
            for g in gl:
                n0 = min(m, 2 * l)
                W = as_arr(class_words(lam, g, n0), idx) if n0 > 0 else np.zeros((1, 0), np.int8)
                if l == 0 or not any_conf(W, W, T, exclude_diag=True):
                    pats.append((l, "".join(lam), g))
    name = {}
    for l, lam, g in pats:
        s = g[0]
        for i in range(l):
            s += "|" + lam[i].lower() + "|" + g[i + 1]
        name[(l, lam, g)] = s
    n = len(pats)
    print(f"[verify {pre}] {bn} m={m} L={L}: {n} self-feasible patterns (levels {Lm})", flush=True)
    # 3. weights from explicit words at length m (exact)
    wts = []
    for l, lam, g in pats:
        tot = 0
        for wd in class_words(lam, g, m):
            p = 1
            for c in wd:
                p *= wt[c]
            tot += p
        wts.append(tot)
    # 2. adjacency
    A = np.zeros((n, n), bool)
    cache = {}
    for a in range(n):
        la = pats[a][0]
        for b in range(a + 1, n):
            lb = pats[b][0]
            n0 = min(m, la + lb)
            ka, kb = (a, n0), (b, n0)
            if ka not in cache:
                cache[ka] = as_arr(class_words(pats[a][1], pats[a][2], n0), idx)
            if kb not in cache:
                cache[kb] = as_arr(class_words(pats[b][1], pats[b][2], n0), idx)
            if n0 == 0:
                A[a, b] = True
            else:
                A[a, b] = any_conf(cache[ka], cache[kb], T)
            A[b, a] = A[a, b]
        if a % 200 == 0:
            print(f"  adjacency row {a}/{n}", flush=True)
    # 4. vertex list of the certificate
    cnames = [str(x) for x in Z["names"]]
    cw = [int(x) for x in Z["wts"]]
    CA = Z["A"]
    pos = {name[p]: i for i, p in enumerate(pats)}
    groups = [[pos[s] for s in cn.split(" ; ")] for cn in cnames]
    N = A | np.eye(n, dtype=bool)
    listed = set(i for G in groups for i in G)
    for gi, G in enumerate(groups):
        lv = {pats[i][0] for i in G}; lams = {pats[i][1] for i in G}
        assert len(lv) == 1 and len(lams) == 1, "group not same level/labels"
        for i in G:
            for j in G:
                assert i == j or A[i, j], "group not a clique"
        assert cw[gi] == max(wts[i] for i in G), f"weight mismatch at {cnames[gi]}"
    for a in range(len(groups)):
        for b in range(a + 1, len(groups)):
            want = bool(A[np.ix_(groups[a], groups[b])].all())
            assert bool(CA[a, b]) == want and bool(CA[b, a]) == want, f"adjacency mismatch {cnames[a]} / {cnames[b]}"
    # every omitted pattern dominated by a LISTED singleton... or by any listed member
    reps = sorted(listed)
    om = [u for u in range(n) if u not in listed]
    for u in om:
        ok = False
        for v in reps:
            if v != u and A[u, v] and wts[v] >= wts[u] and not np.any(N[v] & ~N[u]):
                ok = True; break
        assert ok, f"omitted pattern {name[pats[u]]} not dominated by a listed one"
    print(f"  graph OK: {len(groups)} certificate vertices, {len(om)} omitted (all dominated), "
          f"{sum(len(G) > 1 for G in groups)} merged groups", flush=True)
    # 5. UB from Y
    wmax = max(cw)
    w = np.array([float(Fraction(x, wmax)) for x in cw])
    Y = np.array(Z["Y"], float)
    Y = np.where(CA, (Y + Y.T) / 2, 0.0)
    r = np.sqrt(w)
    M = np.outer(r, r) - Y
    k = len(w)
    lmax = float(np.linalg.eigvalsh(M)[-1])
    u = 2.0 ** -53
    t = lmax + 1e-12 * (1 + abs(lmax))
    S = t * np.eye(k) - M
    Lc = np.linalg.cholesky(S)
    g = (k + 1) * u / (1 - (k + 1) * u)
    marg = g * float(np.sum(Lc * Lc)) * 1.001 + 8 * u * float(w.sum()) + u * float(np.linalg.norm(S)) * 1.001
    ubn = (t + marg) * (1 + 4 * u)
    theta_low = mp.mpf(ubn) * wmax
    # tail
    tail = mp.mpf(0)
    if J.get("tail") is not None:
        s = float(J["tail"]["s"])
        wb = np.array([wt[c] * (s if c in light else 1.0) for c in let])
        Tb = T.copy(); np.fill_diagonal(Tb, False)
        Yb = np.where(Tb, np.array(J["tail_Y"], float), 0.0); Yb = (Yb + Yb.T) / 2
        rb = np.sqrt(wb)
        Mb = np.outer(rb, rb) - Yb
        lb_ = float(np.linalg.eigvalsh(Mb)[-1])
        tb = lb_ * (1 + 1e-12) + 1e-9
        Lb = np.linalg.cholesky(tb * np.eye(len(wb)) - Mb)
        mb = g * float(np.sum(Lb * Lb)) * 1.001 + 8 * u * float(wb.sum()) + u * float(np.linalg.norm(tb * np.eye(len(wb)) - Mb))
        thb = (tb + mb) * (1 + 4 * u)
        tail = mp.mpf(thb) ** m / mp.mpf(s) ** (L + 1)
        print(f"  tail: theta(base, lights*{s:.6g}) <= {thb:.12f}; tail <= {mp.nstr(tail, 8)}")
    UB = theta_low + tail
    rate = UB ** (mp.mpf(1) / m)
    target = mp.mpf("3.2588407547461085") ** 5
    print(f"VERIFIED {bn} m={m} L={L}: theta(G_m) <= {mp.nstr(UB, 18)}  rate <= {mp.nstr(rate, 15)}  "
          f"(cert says {J['rate_ub']})  target {mp.nstr(target, 12)}  {'BELOW' if rate < target else 'ABOVE'}")


if __name__ == "__main__":
    main()
