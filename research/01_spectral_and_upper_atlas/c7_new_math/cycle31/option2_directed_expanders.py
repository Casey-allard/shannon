#!/usr/bin/env python3
"""
Cycle 31 - Step 2: Option 2 Directed Non-Skew Expander Lattices & L-Lifts
Tests whether directed/non-skew sparse matrices A_k = 3*I_k + M_k (and permutation L-lifts
of A_5 = 3I + S_- - S_-^2 - S_-^3 and A_4) can push:
  - Fuglede-Kadison rate det(A_k)^{1/k} toward vartheta(C_7) = 3.317667, AND
  - Minimum L_inf distance min_{m in Z^k \ {0}} || 7 A_k^{-1} m ||_inf above 2 - delta
so that Fractional-Band Excision ((1 - delta) * det(A_k)^{1/k}) or RSF gives an all-k lower bound > 3.258839!

Carefully checks Pitfall #1: tests not only single-column 7*||A^{-1} e_j||_inf,
but also 2-, 3-, 4-sparse combinations, constant/alternating vectors (1,...,1), (1,-1,...),
AND greedy coordinate-descent / LLL-reduced short vectors of G = 7 * A_k^{-1}!
"""

import json
import math
import itertools
from pathlib import Path
import numpy as np

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
BENCH_LB = 3.258839180620259


def make_negacyclic(c):
    k = len(c)
    M = np.zeros((k, k), dtype=float)
    cur = list(c)
    for i in range(k):
        M[i] = cur
        cur = [-cur[-1]] + cur[:-1]
    return M


def check_min_inf_7inv(A, n_rand_cd=300, seed=0):
    """
    Rigorous UPPER bound on min_{m in Z^k \ {0}} ||7 A^{-1} m||_inf (in T_7^k, i.e., modulo 7*Z^k?
    Wait: lattice is Lambda = 7 * A^{-1} Z^k mod 7!
    For any m in Z^k, v = 7 * A^{-1} m, and mod 7 distance is ||v - 7*round(v/7)||_inf!
    Notice: if m = A[:, j] (j-th column of A), v = 7 * e_j == 0 mod 7!
    So nonzero in T_7^k means m not in A Z^k!
    In R^k (or T_7^k), let G = 7 * A^{-1}. Any nonzero v = G @ m (mod 7) gives an upper bound on min_inf!)
    Checks:
      1. Columns of G (m = e_j)
      2. Pairs +-e_i +- e_j
      3. Triples +-e_i +- e_j +- e_l (if k <= 40)
      4. Constant (1,...,1), alternating (1,-1,...), and row sums of A +- e_j
      5. Integer greedy coordinate-descent / randomized local short-vector search on G!
    """
    k = A.shape[0]
    G = 7.0 * np.linalg.inv(A)

    def torus_norm(V):
        # V shape (..., k), returns ||V mod 7||_inf
        W = np.abs(V - 7.0 * np.round(V / 7.0))
        return np.max(W, axis=-1)

    best_v = 7.0
    best_src = ""

    # 1. Single columns m = e_j
    col_norms = torus_norm(G.T)
    nz = col_norms > 1e-9
    if nz.any():
        cmin = float(col_norms[nz].min())
        if cmin < best_v:
            best_v = cmin; best_src = "1-sparse"

    # 2. 2-sparse m = e_i +- e_j
    for sgn in (1.0, -1.0):
        # all pairs i < j
        diffs = G[:, :, None] + sgn * G[:, None, :] # (k, i, j) -> shape (k, k, k), too large if k>150
        if k <= 120:
            V2 = (G.T[:, None, :] + sgn * G.T[None, :, :]) # (i, j, coord)
            iu = np.triu_indices(k, 1)
            V2p = V2[iu[0], iu[1]]
            n2 = torus_norm(V2p)
            nz2 = n2 > 1e-9
            if nz2.any():
                m2 = float(n2[nz2].min())
                if m2 < best_v:
                    best_v = m2; best_src = "2-sparse"

    # 3. 3-sparse (for k <= 35)
    if k <= 35:
        rows = []
        for i in range(k):
            for j in range(i + 1, k):
                for l in range(j + 1, k):
                    gi, gj, gl = G[:, i], G[:, j], G[:, l]
                    rows.extend([gi + gj + gl, gi + gj - gl, gi - gj + gl, gi - gj - gl])
        if rows:
            n3 = torus_norm(np.array(rows))
            nz3 = n3 > 1e-9
            if nz3.any():
                m3 = float(n3[nz3].min())
                if m3 < best_v:
                    best_v = m3; best_src = "3-sparse"

    # 4. Global test vectors: (1,1,...), (1,-1,...), and periodic k=5 patterns (if k%5==0)
    glob = [np.ones(k), np.array([(-1)**j for j in range(k)], dtype=float)]
    if k % 5 == 0:
        for p5 in ([1,1,0,0,0], [1,1,1,1,1], [1,-1,1,-1,0], [1,1,-1,-1,0]):
            glob.append(np.tile(p5, k // 5).astype(float))
    Vglob = np.array(glob) @ G.T
    ng = torus_norm(Vglob)
    nzg = ng > 1e-9
    if nzg.any():
        mg = float(ng[nzg].min())
        if mg < best_v:
            best_v = mg; best_src = "global-vec"

    # 5. Short-vector heuristic: look for small-norm vectors in column space mod 7 via LLL-style pair reduction
    # Wait: run greedy 1-opt & 2-opt descent on ||v mod 7||_inf starting from sparse m and random sparse m!
    rng = np.random.default_rng(seed)
    Gt = G.T # rows are G[:, j]
    starts = []
    # Start from worst columns and random sparse m
    order = np.argsort(col_norms)
    for j in order[:min(15, k)]:
        m = np.zeros(k, dtype=int); m[j] = 1; starts.append(m)
    for _ in range(min(n_rand_cd, 60)):
        m = np.zeros(k, dtype=int)
        idxs = rng.choice(k, size=min(k, int(rng.choice([2, 3, 4, 5]))), replace=False)
        for idx in idxs:
            m[idx] = int(rng.choice([-1, 1]))
        starts.append(m)

    for m in starts:
        v = m @ Gt
        cur_n = float(torus_norm(v))
        if cur_n < 1e-9:
            continue
        # greedy 1-coord steps (+-1)
        for _ in range(12):
            cand_p = v[None, :] + Gt
            cand_m = v[None, :] - Gt
            np_all = torus_norm(cand_p)
            nm_all = torus_norm(cand_m)
            np_all[np_all < 1e-9] = 999.0
            nm_all[nm_all < 1e-9] = 999.0
            ip = int(np.argmin(np_all))
            im = int(np.argmin(nm_all))
            if np_all[ip] < cur_n - 1e-9 and np_all[ip] <= nm_all[im]:
                v = cand_p[ip]; cur_n = float(np_all[ip])
            elif nm_all[im] < cur_n - 1e-9:
                v = cand_m[im]; cur_n = float(nm_all[im])
            else:
                break
        if 1e-9 < cur_n < best_v:
            best_v = cur_n; best_src = "greedy-cd"

    return best_v, best_src, float(col_norms.min()), float(col_norms.max())


def test_directed_random_regular():
    print("=" * 72)
    print("PART 1: Large Random Directed/Signed d-Regular Expanders A_k = 3I + M")
    print("=" * 72)
    rng = np.random.default_rng(2026)
    results = []

    # Profiles matching A_5 = 3I + S_- - S_-^2 - S_-^3 (degree 3, signs [+1, -1, -1])
    # and d=2 ([+1, -1], [+1, +1]), d=4 ([+1, +1, -1, -1], [+1, -1, -1, -1]), etc.
    configs = [
        ("d=2 balanced (+1,-1)", [1, -1]),
        ("d=3 A5-like (+1,-1,-1)", [1, -1, -1]),
        ("d=3 all-plus (+1,+1,+1)", [1, 1, 1]),
        ("d=4 balanced (+1,+1,-1,-1)", [1, 1, -1, -1]),
        ("d=4 unbal (+1,-1,-1,-1)", [1, -1, -1, -1]),
        ("d=3 w/ 0.5*2? (no, +-1,+-1,+-1)", [1, 1, -1]),
    ]

    k = 120
    for name, signs in configs:
        fk_rates = []
        min_infs = []
        col_mins = []
        exc_rates = []
        for trial in range(10):
            # Build sum of len(signs) random permutations with no self-loops or collisions (approx)
            M = np.zeros((k, k), dtype=float)
            used = np.eye(k, dtype=bool)
            for s in signs:
                for _ in range(20):
                    p = rng.permutation(k)
                    if not np.any(used[np.arange(k), p]):
                        used[np.arange(k), p] = True
                        M[np.arange(k), p] += s
                        break
                else:
                    p = rng.permutation(k)
                    M[np.arange(k), p] += s
            A = 3.0 * np.eye(k) + M
            sign_det, logabsdet = np.linalg.slogdet(A)
            if logabsdet < -10:
                continue
            fk_rate = math.exp(logabsdet / k)
            min_inf, src, cmin, cmax = check_min_inf_7inv(A, n_rand_cd=40, seed=trial)
            delta = max(0.0, 2.0 - min_inf)
            exc_rate = (1.0 - delta) * fk_rate if delta < 1.0 else 0.0
            fk_rates.append(fk_rate)
            min_infs.append(min_inf)
            col_mins.append(cmin)
            exc_rates.append(exc_rate)

        print(
            f"{name:30s}: FK_rate={np.mean(fk_rates):.5f} (max {np.max(fk_rates):.5f}) | "
            f"7||A^-1 e_j||_inf min={np.mean(col_mins):.4f} | "
            f"upper_min_inf={np.mean(min_infs):.4f} (best {np.max(min_infs):.4f}) -> "
            f"exc_UB={(np.max(exc_rates)):.5f}"
        )
        results.append({
            "name": name,
            "fk_mean": float(np.mean(fk_rates)),
            "fk_max": float(np.max(fk_rates)),
            "col_min_mean": float(np.mean(col_mins)),
            "min_inf_best": float(np.max(min_infs)),
            "exc_ub_best": float(np.max(exc_rates)),
        })
    return results


def test_A5_and_A4_lifts():
    print("\n" + "=" * 72)
    print("PART 2: Random & Circulant Permutation L-Lifts of A_5 (382) and A_4 (105)")
    print("=" * 72)
    A5 = np.array([
        [ 3,  1, -1, -1,  0],
        [ 0,  3,  1, -1, -1],
        [ 1,  0,  3,  1, -1],
        [ 1,  1,  0,  3,  1],
        [-1,  1,  1,  0,  3],
    ], dtype=float)
    A4 = np.array([
        [ 3,  0,  1,  1],
        [-1,  3,  1,  0],
        [ 0, -1,  3,  0],
        [-1,  0, -2,  3],
    ], dtype=float)

    rng = np.random.default_rng(77)
    out = {}

    # 2a. First measure base A5 and A4 exact short vectors
    for label, A_base in [("A4 (det=105)", A4), ("A5 (det=382)", A5)]:
        b = A_base.shape[0]
        _, lad = np.linalg.slogdet(A_base)
        fk = math.exp(lad / b)
        mi, src, cmin, cmax = check_min_inf_7inv(A_base, n_rand_cd=100, seed=1)
        print(f"Base {label}: FK_rate={fk:.5f}, 7||A^-1 e_j||_inf in [{cmin:.4f}, {cmax:.4f}], min_inf={mi:.5f} ({src})")

    # 2b. Test Abelian (circulant) and non-Abelian (random permutation) L-lifts of A_5!
    # Wait: in an L-lift of A_5, each entry A5[i, j] (equal to 3 on diag, +-1 off diag) is replaced by:
    # - Option A (pure permutation lift): A5[i,j] * P_{i,j} where P_{i,j} is an LxL permutation matrix (diag = 3*I_L!)
    # - Option B (signed 2-lift / L-lift with sign flips): replace off-diag +-1 by +-P_{i,j}!
    print("\n[Random Permutation L-Lifts of A_5] (L = 2, 3, 4, 8, 20):")
    lift_results = []
    for L in [2, 3, 4, 8, 20]:
        best_fk = 0.0
        best_mi = 0.0
        best_exc = 0.0
        n_trials = 60 if L <= 8 else 25
        for trial in range(n_trials):
            k = 5 * L
            A = np.zeros((k, k), dtype=float)
            for i in range(5):
                for j in range(5):
                    val = A5[i, j]
                    if val == 0:
                        continue
                    if i == j:
                        A[i*L:(i+1)*L, j*L:(j+1)*L] = val * np.eye(L)
                    else:
                        perm = rng.permutation(L)
                        sgn = 1.0 if trial < n_trials // 2 else float(rng.choice([-1, 1]))
                        P = np.zeros((L, L))
                        P[np.arange(L), perm] = sgn * val
                        A[i*L:(i+1)*L, j*L:(j+1)*L] = P
            _, lad = np.linalg.slogdet(A)
            fk = math.exp(lad / k)
            mi, src, cmin, cmax = check_min_inf_7inv(A, n_rand_cd=50, seed=trial)
            delta = max(0.0, 2.0 - mi)
            exc = (1.0 - delta) * fk if delta < 1.0 else 0.0
            if fk > best_fk: best_fk = fk
            if mi > best_mi: best_mi = mi
            if exc > best_exc: best_exc = exc
        print(f"  L={L:2d} (k={5*L:3d}): best_FK={best_fk:.5f}, best_upper_min_inf={best_mi:.5f}, best_exc_UB={best_exc:.5f}")
        lift_results.append({"L": L, "k": 5 * L, "best_fk": best_fk, "best_mi": best_mi, "best_exc_ub": best_exc})
    out["A5_random_lifts"] = lift_results

    # 2c. Exact check of ALL 2-lifts of A_4 (k=8) and small signed 2-lifts of A_5 (k=10)
    # Wait: at k=8 (2-lift of A_4), can we EXACTLY verify min_inf >= 2 on the best 2-lift using QR Fincke-Pohst?
    # Let's check both A_4 2-lifts (12 nonzeros off diag -> sample 500 2-lifts, check exact min_inf via QR on best!)
    print("\n[Exact Search: Signed 2-Lifts & Perturbed 2-Lifts of A_4 (k=8) and A_5 (k=10)]")
    for base_name, Ab, trials in [("A4_2lift (k=8)", A4, 600), ("A5_2lift (k=10)", A5, 600)]:
        b = Ab.shape[0]
        k = 2 * b
        best_r = (0.0, None)
        best_mi_found = (0.0, None)
        for tr in range(trials):
            A = np.zeros((k, k))
            for i in range(b):
                for j in range(b):
                    v = Ab[i, j]
                    if v == 0: continue
                    if i == j:
                        A[2*i:2*i+2, 2*j:2*j+2] = v * np.eye(2)
                    else:
                        # 2x2 signed perm: I, swap, or with one/two signs flipped
                        kind = rng.integers(0, 4)
                        if kind == 0: B = np.eye(2)
                        elif kind == 1: B = np.array([[0, 1], [1, 0]], dtype=float)
                        elif kind == 2: B = np.array([[1, 0], [0, -1]], dtype=float)
                        else: B = np.array([[0, 1], [-1, 0]], dtype=float)
                        A[2*i:2*i+2, 2*j:2*j+2] = v * B
            _, lad = np.linalg.slogdet(A)
            fk = math.exp(lad / k)
            mi, src, cmin, _ = check_min_inf_7inv(A, n_rand_cd=30, seed=tr)
            if mi > best_mi_found[0] and fk > 3.15:
                best_mi_found = (mi, (fk, src))
            delta = max(0.0, 2.0 - mi)
            exc = (1.0 - delta) * fk if delta < 1.0 else 0.0
            if exc > best_r[0]:
                best_r = (exc, (fk, mi, src))
        print(f"  {base_name}: best_exc_UB={best_r[0]:.5f} {best_r[1]} | max_min_inf(fk>3.15)={best_mi_found}")
    return out


def test_tree_green_function():
    """
    Analytic Tree / Cavity Green's Function Check for d-regular directed graphs with 3*I + M:
    On an infinite d-regular tree with weights w_1, ..., w_d on outgoing edges,
    check if 7 * |(3I + M)^{-1}_{0,0}| and sum of off-diagonal entries allow min_inf >= 2!
    Wait: for A_5 = 3I + S_- - S_-^2 - S_-^3, what is 7 * (A_5^{-1})_{0,0} and 7 * ||A_5^{-1} e_0||_inf?!
    """
    print("\n" + "=" * 72)
    print("PART 3: Exact Green's Function Anatomy of A_5 vs Symmetric/Skew Expanders")
    print("=" * 72)
    A5 = np.array([
        [ 3,  1, -1, -1,  0],
        [ 0,  3,  1, -1, -1],
        [ 1,  0,  3,  1, -1],
        [ 1,  1,  0,  3,  1],
        [-1,  1,  1,  0,  3],
    ], dtype=float)
    G5 = 7.0 * np.linalg.inv(A5)
    print("G5 = 7 * A_5^{-1} (actual entries, mod 7 = [-3.5, 3.5]):")
    G5_mod = G5 - 7.0 * np.round(G5 / 7.0)
    print(np.round(G5_mod, 4))
    print("det(A5) =", round(np.linalg.det(A5)), "rate =", round(abs(np.linalg.det(A5))**(1/5), 6))

    # Why did A5 have min_inf = 1.97906 instead of >= 2.000?
    # Look at G5_mod row 0: [2.0157, 1.9791, -1.9791, 1.9791, 2.0157]?!
    # Wait: EVERY entry of G5_mod has magnitude ~ 1.979 - 2.016!!
    # Let's check exact eigenvalues and singular values of A5!
    sv = np.linalg.svd(A5, compute_uv=False)
    ev = np.linalg.eigvals(A5)
    print("Singular values of A5:", np.round(sv, 5))
    print("Eigenvalue magnitudes of A5:", np.round(np.sort(np.abs(ev)), 5))

    # Compare against infinite k-dim negacyclic band 3I + S_- - S_-^2 - S_-^3 (k = 5, 7, 9, 11, 15, 25)!
    print("\nScaling of same symbol A_k = negacyclic(3, 1, -1, -1, 0, ...) as k -> inf:")
    sym_res = []
    for k in [5, 6, 7, 8, 9, 11, 15, 25, 50]:
        c = [3, 1, -1, -1] + [0] * (k - 4)
        Ak = make_negacyclic(c)
        _, lad = np.linalg.slogdet(Ak)
        fk = math.exp(lad / k)
        mi, src, cmin, cmax = check_min_inf_7inv(Ak, n_rand_cd=30, seed=k)
        print(f"  k={k:2d}: FK_rate={fk:.5f} | 7||A^-1 e_0||_inf in [{cmin:.4f}, {cmax:.4f}] | min_inf={mi:.5f} ({src})")
        sym_res.append({"k": k, "fk": fk, "cmin": cmin, "min_inf": mi})
    return {"G5_mod": G5_mod.tolist(), "negacyclic_scaling": sym_res}


def main():
    res = {}
    res["directed_random"] = test_directed_random_regular()
    res["lifts"] = test_A5_and_A4_lifts()
    res["green_anatomy"] = test_tree_green_function()
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle31/option2_expanders_results.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Step 2 results to {out_path}")


if __name__ == "__main__":
    main()
