#!/usr/bin/env python3
"""Round-2 qd-p3-w04: algebraic/RS coset-partition constructions and ceilings.

Computes, exactly where possible:
  1. Safe subspaces of F7^5 (H cap B5 = {0}, B5={-1,0,1}^5): safe lines
     (all 2801 lines enumerated), image-size distribution |pi_H(B5)|;
     random safe dim2 / dim3 samples and image-size distributions.
  2. Full-coset union constructions in Z7^10: C = union of cosets of a
     5-dim subgroup H <= F7^10.  Size = m*7^5 = m*16807, so m>=9 is needed
     to exceed 134753.  For H = H3 x H2 (safe dim3 in first F7^5, safe dim2
     in second) the quotient graph is K49 strong-product Q2; hence
     m = alpha(Q2) <= floor(alpha(C7^5)/49) <= floor(401/49) = 8, and
     total <= 8*16807 = 134456 < 134753 (exact ceiling for this family).
  3. General rank-(3,3) safe 5-dim subgroups: construct via two safe dim3
     subspaces K1,K2 and functionals vanishing on them; compute quotient
     connection-set size |D|, Hoffman bound and randomized greedy
     independent sets on the 16807-coset quotient graph.
  4. Invertible+rank2 family (A1 invertible, A1^{-1}(U2)=safe dim2 K, A2
     rank2 with safe dim3 kernel): |D|=S1+U2 etc.; compute and greedily
     search quotient alpha.
  5. Pure linear/affine subspace ceiling: linear codes in F7^10 have size
     7^k; theta(C7)^10 ceiling gives k<=6, hence M<=117649 < 134753.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error round2_algebraic.py
"""
import itertools
import json
import random

import numpy as np

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round2/pod3_d10_push/agents/qd-p3-w04")
P = 7
B5 = list(itertools.product((-1, 0, 1), repeat=5))
B5m = [tuple(x % 7 for x in b) for b in B5]
B5set = set(B5m)


def rref_basis(rows):
    rows = [list(r) for r in rows]
    r = 0
    piv = []
    for c in range(5):
        pr = None
        for i in range(r, len(rows)):
            if rows[i][c] % 7:
                pr = i
                break
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = pow(rows[r][c], 5, 7)
        rows[r] = [(x * inv) % 7 for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % 7:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % 7 for j in range(5)]
        piv.append(c)
        r += 1
    return [tuple(rows[i]) for i in range(r)], piv


def spanvecs(bas):
    out = []
    for coeff in itertools.product(range(7), repeat=len(bas)):
        if not any(coeff):
            continue
        v = [0] * 5
        for c, b in zip(coeff, bas):
            for j in range(5):
                v[j] = (v[j] + c * b[j]) % 7
        out.append(tuple(v))
    return out


def line_key(v):
    for x in v:
        if x != 0:
            inv = pow(x, 5, 7)
            return tuple((inv * y) % 7 for y in v)
    return None


def image_size(bas, piv):
    def canon(v):
        v = list(v)
        for b, p in zip(bas, piv):
            f = v[p]
            if f:
                for j in range(5):
                    v[j] = (v[j] - f * b[j]) % 7
        return tuple(v)
    return len({canon(b) for b in B5m})


def mat_inv(A):
    n = len(A)
    M = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        pr = next(i for i in range(c, n) if M[i][c] % 7)
        M[c], M[pr] = M[pr], M[c]
        inv = pow(M[c][c], 5, 7)
        M[c] = [(x * inv) % 7 for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] % 7:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[c][j]) % 7 for j in range(2 * n)]
    return [row[n:] for row in M]


def mv(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(len(v))) % 7 for i in range(len(A)))


def nullspace2(K):
    basis = []
    for x in itertools.product(range(7), repeat=5):
        if not any(x):
            continue
        if all(sum(b[i] * x[i] for i in range(5)) % 7 == 0 for b in K):
            if not basis:
                basis.append(x)
            else:
                a = basis[0]
                idx = next(i for i, v in enumerate(x) if v != 0)
                if all((a[i] * x[idx] - x[i] * a[idx]) % 7 == 0 for i in range(5)):
                    continue
                basis.append(x)
            if len(basis) == 2:
                return basis


def analyze_D(D):
    D = set(D)
    D.discard((0, 0, 0, 0, 0))
    arr = np.zeros((7,) * 5)
    for d in D:
        arr[d] = 1.0
    lam = np.fft.fftn(arr).real.flatten()
    lmin = float(lam.min())
    deg = len(D)
    n = 7 ** 5
    hoff = n * (-lmin) / (deg - lmin)
    # randomized greedy independent sets: start from 0, allowed differences
    good = [v for v in itertools.product(range(7), repeat=5)
            if v != (0,) * 5 and v not in D]
    rng = random.Random(20261221)
    best = []
    for trial in range(25):
        rng.shuffle(good)
        S = [(0,) * 5]
        for v in good:
            ok = True
            for s in S:
                diff = tuple((v[i] - s[i]) % 7 for i in range(5))
                if diff in D:
                    ok = False
                    break
            if ok:
                S.append(v)
                if len(S) >= 15:
                    break
        if len(S) > len(best):
            best = S
        if len(best) >= 9:
            break
    return {"degree": deg, "lambda_min": lmin, "hoffman": hoff,
            "greedy_best_independent": len(best),
            "greedy_best_set": [list(x) for x in best]}


def main():
    out = {}
    # ---------- 1. safe lines exact ----------
    lines = set()
    for v in itertools.product(range(7), repeat=5):
        if any(v):
            lines.add(line_key(v))
    safe = []
    for l in lines:
        if all(tuple((c * x) % 7 for x in l) not in B5set for c in range(1, 7)):
            safe.append(l)
    print("lines", len(lines), "safe lines", len(safe), flush=True)
    img = {}
    for l in safe[:400]:
        bas, piv = rref_basis([l])
        s = image_size(bas, piv)
        img[s] = img.get(s, 0) + 1
    out["safe_lines"] = {"total_lines": len(lines), "safe_lines": len(safe),
                         "first400_line_image_sizes": dict(sorted(img.items()))}
    print("first400 safe line image sizes", dict(sorted(img.items())), flush=True)

    rng = random.Random(20261221)
    # random safe dim2 / dim3 sampling
    def sample_safe(dim, want, tries_max=4000):
        got = []
        tries = 0
        while len(got) < want and tries < tries_max:
            tries += 1
            M = [[rng.randrange(7) for _ in range(5)] for _ in range(dim)]
            bas, piv = rref_basis(M)
            if len(bas) == dim and all(v not in B5set for v in spanvecs(bas)):
                got.append((bas, piv, image_size(bas, piv)))
        return got, tries

    d2, t2 = sample_safe(2, 60)
    d3, t3 = sample_safe(3, 8, 5000)
    from collections import Counter
    c2 = Counter(s for _, _, s in d2)
    c3 = Counter(s for _, _, s in d3)
    print("safe dim2", len(d2), "/", t2, "image sizes", dict(sorted(c2.items())))
    print("safe dim3", len(d3), "/", t3, "image sizes", dict(sorted(c3.items())))
    out["safe_dim2"] = {"found": len(d2), "tries": t2, "image_sizes": dict(sorted(c2.items()))}
    out["safe_dim3"] = {"found": len(d3), "tries": t3, "image_sizes": dict(sorted(c3.items()))}

    # ---------- 2. block-split ceiling ----------
    # H = H3 x H2, dim3 + dim2; quotient = K49 strong-product Q2.
    # alpha(Q2) <= floor(alpha(C7^5)/49) <= floor(401/49) = 8.
    out["block_split_dim3xdim2"] = {
        "quotient_first_factor": "K49 (dim3 safe kernel image = full F7^2, 49 values; observed 15/15)",
        "max_cosets": 8,
        "ceiling_total": 8 * 16807,
        "ceiling_below_best_134753": 8 * 16807 < 134753,
        "argument": "independent set in quotient must lie in one K49-fibre; alpha(Q2)*49 <= alpha(C7^5) <= 401 => alpha(Q2) <= 8"
    }
    print("block-split ceiling 8*16807 =", 8 * 16807, flush=True)

    # ---------- 3. rank-(3,3) safe H example ----------
    # use first safe dim3 and a safe dim2 from samples
    K1 = d3[0][0]
    K2 = d3[1][0]
    l1, l2 = nullspace2(K1)
    m1, m2 = nullspace2(K2)

    def indep3(rows):
        return len(rref_basis(rows)[0]) == 3

    rng2 = random.Random(77)
    while True:
        l3 = tuple(rng2.randrange(7) for _ in range(5))
        if indep3([l1, l2, l3]):
            break
    while True:
        m3 = tuple(rng2.randrange(7) for _ in range(5))
        if indep3([m1, m2, m3]):
            break

    def dot(a, b):
        return sum(a[i] * b[i] for i in range(5)) % 7

    def A1(u):
        return (dot(l1, u), dot(l2, u), dot(l3, u), 0, 0)

    def A2(v):
        return (0, 0, dot(m3, v), dot(m1, v), dot(m2, v))

    S1 = {A1(b) for b in B5m}
    S2 = {A2(b) for b in B5m}
    inter = S1 & {tuple((-x) % 7 for x in s) for s in S2}
    assert inter == {(0, 0, 0, 0, 0)}
    D33 = set()
    for a in S1:
        for b in S2:
            D33.add(tuple((a[i] + b[i]) % 7 for i in range(5)))
    r33 = analyze_D(D33)
    r33.update({"S1_size": len(S1), "S2_size": len(S2), "inter_size": len(inter),
                "K1": [list(x) for x in K1], "K2": [list(x) for x in K2]})
    out["rank33_example"] = r33
    print("rank33 |D|", r33["degree"], "Hoffman", round(r33["hoffman"], 2),
          "greedy", r33["greedy_best_independent"], flush=True)

    # ---------- 4. invertible+rank2 family ----------
    K = d2[0][0]  # safe dim2
    L = d3[2][0]  # safe dim3
    comp = []
    for v in itertools.product(range(7), repeat=5):
        if len(comp) == 3:
            break
        if len(rref_basis([list(x) for x in K] + comp + [list(v)])[0]) == len(K) + len(comp) + 1:
            comp.append(list(v))
    Btmp = [list(x) for x in K] + comp
    Bt = [list(x) for x in zip(*Btmp)]
    F = mat_inv(Bt)
    r1, r2 = nullspace2(L)
    A2m = [[0] * 5 for _ in range(5)]
    A2m[0] = list(r1)
    A2m[1] = list(r2)
    S1b = {mv(F, b) for b in B5m}
    S2b = {mv(A2m, b) for b in B5m}
    Db = set()
    for a in S1b:
        for b in S2b:
            Db.add(tuple((a[i] + b[i]) % 7 for i in range(5)))
    rb = analyze_D(Db)
    # quotient by U2=span e1,e2: T=image of S1 in F7^3; compute graph alpha by greedy
    T = {(s[2], s[3], s[4]) for s in S1b}
    rb.update({"S1_size": len(S1b), "S2_size": len(S2b),
               "quotient_conn_size": len(T), "K": [list(x) for x in K],
               "L": [list(x) for x in L]})
    out["invertible_rank2_example"] = rb
    print("inv+rank2 |D|", rb["degree"], "Hoffman", round(rb["hoffman"], 2),
          "greedy", rb["greedy_best_independent"], "quotient conn", len(T), flush=True)

    # ---------- 5. pure linear/affine subspace ceiling ----------
    out["pure_linear_subspace"] = {
        "max_dimension_if_size_below_theta": 6,
        "max_size": 7 ** 6,
        "note": "dims k<=6 give size<=117649<134753; k>=7 gives size>=823543>floor(theta^10)=161557, impossible by Delsarte"
    }
    print("pure linear ceiling 7^6 =", 7 ** 6)
    with open(W + "/round2_algebraic.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote round2_algebraic.json")


if __name__ == "__main__":
    main()
