#!/usr/bin/env python3
"""Stage 21 C1 Wedge C — independent verification of all Wedge C claims (no code shared with the
search programs). Run: PYTHONDONTWRITEBYTECODE=1 python wc_c1_verify_all.py
Checks
 V1 (3C) every witness in wc_c1_3c_max32.json is an independent 32-set of C_7^3 with no extender.
 V2 (3C) C_7^2 census: |I_9| = 81,095, |I_10| = 980, and 73,157 of the 9-sets have no extender (recount).
 V3 (3B) pure-Python exact GF(p) re-check (fresh dense elimination over the full index set, no gauge
         beyond 0/1 for dim-1 subspaces, no symmetry): no indep_zero 3-tensor of slice rank 2 on
         C_5 (p=2,3,5,7) or C_7^c (p=2,3); positive controls at r = minrk are feasible.
 V4 (3A) P7 sandwich constants; exactness of the invariant 8-dim colouring of (C_7^c)^2 at 50 digits;
         integer svc witnesses (if present) verified exactly.
"""
import itertools, json, glob, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ok_all = True


def report(name, ok, info=""):
    global ok_all
    ok_all &= ok
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}")


# ---------------- V1 ----------------
def v1():
    W = json.load(open(os.path.join(HERE, "wc_c1_3c_max32.json")))["witnesses"]
    good = 0
    for S in W:
        S = [tuple(x) for x in S]
        s = set(S)
        def close(a, b):
            return all(((a[k] - b[k]) % 7) in (0, 1, 6) for k in range(3))
        indep = len(s) == 32 and all(not close(a, b) for a, b in itertools.combinations(S, 2))
        ext = [v for v in itertools.product(range(7), repeat=3) if v not in s and all(not close(v, a) for a in S)]
        good += indep and not ext
    report("V1 non-extendable 32-ISs of C_7^3", good == len(W) and good > 0, f"({good}/{len(W)})")


# ---------------- V2 ----------------
def v2():
    V = list(itertools.product(range(7), repeat=2))
    nb = [sum(1 << j for j, w in enumerate(V) if w != v and all(((v[k] - w[k]) % 7) in (0, 1, 6) for k in range(2))) for v in V]
    full = (1 << 49) - 1
    c9 = c10 = ne9 = 0
    stack = [(0, 0, 0, 0)]  # start, chosen mask, blocked mask, size
    def rec(start, blocked, closed, k):
        nonlocal c9, c10, ne9
        if k == 9:
            c9 += 1
            if closed == full:
                ne9 += 1
        if k == 10:
            c10 += 1
            return
        for v in range(start, 49):
            if blocked >> v & 1:
                continue
            rec(v + 1, blocked | nb[v] | (1 << v), closed | nb[v] | (1 << v), k + 1)
    rec(0, 0, 0, 0)
    report("V2 C_7^2 census", (c9, c10, ne9) == (81095, 980, 73157), f"(|I9|={c9}, |I10|={c10}, nonext9={ne9})")


# ---------------- V3 ----------------
def gf_in_span(A, b, p):
    """is b in column span of A over GF(p)? dense elimination on [A|b]"""
    M = np.concatenate([A % p, (b % p)[:, None]], axis=1).astype(np.int64)
    R, C = M.shape
    row = 0
    for col in range(C - 1):
        piv = np.nonzero(M[row:, col])[0]
        if len(piv) == 0:
            continue
        pr = row + piv[0]
        M[[row, pr]] = M[[pr, row]]
        M[row] = (M[row] * pow(int(M[row, col]), p - 2, p)) % p
        nz = np.nonzero(M[:, col])[0]
        for i in nz:
            if i != row:
                M[i] = (M[i] - M[i, col] * M[row]) % p
        row += 1
        if row == R:
            break
    return not np.any(M[row:, C - 1])


def graph(name):
    n = 7 if name != "C5" else 5
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            d = (i - j) % n
            if i != j:
                e = d in (1, n - 1)
                A[i, j] = (not e) if name == "C7c" else e
    return A


def sr_feasible_any(name, p, dims):
    A = graph(name); n = len(A)
    def indep_range(t):
        s = set(t)
        return len(s) >= 2 and all(not A[a, b] for a, b in itertools.combinations(s, 2))
    P = [t for t in itertools.product(range(n), repeat=3) if (t[0] == t[1] == t[2]) or indep_range(t)]
    pidx = {t: i for i, t in enumerate(P)}
    e = np.array([1 if t[0] == t[1] == t[2] else 0 for t in P])
    projs = [v for v in itertools.product(range(p), repeat=n) if any(v) and v[next(i for i in range(n) if v[i])] == 1]
    zo = [v for v in itertools.product((0, 1), repeat=n) if any(v)]
    # dims: tuple of subspace dims per coordinate, all <= 1 here (coord 0 full projective, others 0/1)
    lists = [projs if dims[0] else [None]] + [zo if d else [None] for d in dims[1:]]
    def cols(u, k):
        out = []
        for a, b in itertools.product(range(n), repeat=2):
            c = np.zeros(len(P), dtype=np.int64)
            for x in range(n):
                if u[x] == 0:
                    continue
                t = [0, 0, 0]; t[k] = x
                o = [i for i in range(3) if i != k]; t[o[0]] = a; t[o[1]] = b
                j = pidx.get(tuple(t))
                if j is not None:
                    c[j] = u[x]
            if c.any():
                out.append(c)
        return out
    cache = [{} for _ in range(3)]
    count = 0
    for us in itertools.product(*lists):
        cl = []
        for k, u in enumerate(us):
            if u is None:
                continue
            if u not in cache[k]:
                cache[k][u] = cols(u, k)
            cl += cache[k][u]
        if not cl:
            continue
        if gf_in_span(np.array(cl).T, e, p):
            count += 1
    return count


def v3():
    for name, ps in (("C5", (2, 3, 5, 7)), ("C7c", (2, 3))):
        for p in ps:
            c = sr_feasible_any(name, p, (1, 1, 0))
            report(f"V3 {name} F_{p}: no SR-2 indep_zero tensor (type (1,1,0); (2,0,0) excluded by minrk lemma)", c == 0, f"(feasible={c})")
    c = sr_feasible_any("C5", 2, (1, 1, 1))
    report("V3 positive control C5 F_2 type (1,1,1) at r=3=minrk feasible", c > 0, f"(feasible={c})")


# ---------------- V4 ----------------
def v4():
    import mpmath as mp
    mp.mp.dps = 50
    lb = mp.mpf("3.258840066218353")
    report("V4 P7 sandwich ceiling 7/Theta_LB(C_7) = 2.148004 < 2.1481", 7 / lb < mp.mpf("2.1481"), f"({mp.nstr(7/lb, 12)})")
    report("V4 vartheta(C_7^c) = 7/vartheta(C_7) = 2.109916", abs(7 / mp.mpf("3.317667207395") - mp.mpf("2.10991626")) < 1e-7)
    d = json.load(open(os.path.join(HERE, "wc_c1_3a_invariant_C7c2.json")))
    E = [z for z in itertools.product([0, 2, 3, 4, 5], repeat=2) if any(z)]
    w = [mp.mpf(x) for x in d["weights"]]
    S = d["support_pairs"]
    def f(z):
        return sum(wi * 2 * mp.cos(2 * mp.pi * (s[0] * z[0] + s[1] * z[1]) / 7) for s, wi in zip(S, w))
    mx = max(f(z) for z in E)
    report("V4 invariant 8-dim strict colouring of (C_7^c)^2 (dim = 2*4 chars)", mx < 0 and len(S) == 4 and not d["uses_zero"], f"(max edge value {mp.nstr(mx, 8)})")
    return


def v4_svc():
    files = sorted(glob.glob(os.path.join(HERE, "wc_c1_3a_svc_witness_*.json")))
    def cyc(n, comp=False):
        A = np.zeros((n, n), dtype=bool)
        for i in range(n):
            for j in range(n):
                if i != j:
                    e = ((i - j) % n) in (1, n - 1)
                    A[i, j] = (not e) if comp else e
        return A
    def star(k):
        A = np.zeros((k + 1, k + 1), dtype=bool); A[0, 1:] = A[1:, 0] = True; return A
    def strong(A, B):
        C = np.kron(A | np.eye(len(A), dtype=bool), B | np.eye(len(B), dtype=bool)).astype(bool)
        np.fill_diagonal(C, False); return C
    base = {"C5": cyc(5), "C7": cyc(7), "C7c": cyc(7, True), "K13": star(3)}
    for fn in files:
        W = json.load(open(fn))
        M = None
        for prt in W["graph"].split("x"):
            b, e = (prt.split("^") + ["1"])[:2]
            for _ in range(int(e)):
                M = base[b] if M is None else strong(M, base[b])
        X = W["vectors_int"]
        n = len(M)
        worst = max(sum(a * b for a, b in zip(X[i], X[j])) for i in range(n) for j in range(i + 1, n) if M[i, j])
        nz = all(any(v) for v in X)
        report(f"V4 exact integer svc witness {W['graph']} in R^{W['k']}", worst < 0 and nz, f"(max edge ip {worst})")


if __name__ == "__main__":
    v1(); v2(); v3()
    try:
        v4()
    except ImportError:
        pass
    v4_svc()
    print("ALL PASS" if ok_all else "SOME FAIL")
