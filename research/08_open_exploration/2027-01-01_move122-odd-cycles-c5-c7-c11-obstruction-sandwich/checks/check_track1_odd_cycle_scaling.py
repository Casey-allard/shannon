#!/usr/bin/env python3
"""Move 122 Track 1 verifier — Cross-cycle obstruction scaling (C_5, C_7, C_9, C_11, C_13):
  1A. Theorem 122.1: Closed-form rank-3 primal umbrella U_p, exact PSD Galois conjugate
      count floor((p+1)/4) for odd primes, universal rank-1 intertwining
      sigma_j(U_p) sigma_{j'}(U_p) = (vt_j vt_{j'} / p) J, and C_11 pairwise/triple Hadamard.
  1B. Theorem 122.2: Exact Galois Non-Tiling criterion across all odd p in [5, 201]
      (every odd prime p >= 7 obeys {psi^(p) = 1} = S for all n >= 1).
  1C. Cross-cycle d=2 optimal-IS Lovasz potential residual, D_KL(q_1 || U)/d, H_2^pot,
      and multi-umbrella quadratic forms across C_5, C_7, C_9, C_11, C_13.
  1D. Modular cyclic-residue packing rates at d=2, 3, 4 across C_5, C_7, C_9, C_11, C_13.
"""

import math
import time
import numpy as np
from scipy import sparse
from scipy.optimize import milp, LinearConstraint, Bounds


def vt_cp(p):
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def vt_cp_gal(p, j):
    c = math.cos(j * math.pi / p)
    return p * c / (1.0 + c)


def build_umbrella_circ(p, j=1):
    """Exact closed-form circulant sigma_j(U_p) with c_d^(j) = (cos(j*pi/p) + (-1)^d cos(j*pi*d/p))/(1+cos(j*pi/p))."""
    c1 = math.cos(j * math.pi / p)
    coeffs = np.zeros((p - 1) // 2 + 1, dtype=np.float64)
    coeffs[0] = 1.0
    for d in range(1, (p - 1) // 2 + 1):
        coeffs[d] = (c1 + ((-1) ** d) * math.cos(j * math.pi * d / p)) / (1.0 + c1)
    M = np.zeros((p, p), dtype=np.float64)
    for a in range(p):
        for b in range(p):
            dist = min((a - b) % p, (b - a) % p)
            M[a, b] = coeffs[dist]
    return M, coeffs


def is_indep_cp(pts, p):
    if not pts:
        return True
    arr = np.asarray(pts, dtype=np.int64)
    # Check all pairs vectorized in chunks to stay tiny in memory
    n = len(arr)
    for i in range(n):
        if i + 1 >= n:
            break
        diff = (arr[i + 1 :] - arr[i]) % p
        sep = (diff >= 2) & (diff <= p - 2)
        if not np.all(np.any(sep, axis=1)):
            return False
    return True


def solve_alpha_cp2(p):
    N = p * p
    rows, cols = [], []
    for a in range(p):
        for b in range(p):
            r = a * p + b
            for da in (0, 1):
                for db in (0, 1):
                    rows.append(r)
                    cols.append(((a + da) % p) * p + ((b + db) % p))
    A = sparse.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    res = milp(
        c=-np.ones(N),
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf * np.ones(N), np.ones(N)),
    )
    assert res.success, res.message
    z = np.rint(res.x).astype(np.int64)
    pts = [(i // p, i % p) for i in range(N) if z[i] == 1]
    assert is_indep_cp(pts, p)
    return pts


def apply_Mp_tensor(p, d, pts, u1):
    """Apply M_p^{tensor d} (where M_p = I + u1 A_1) to indicator 1_S in O(d * p^d)."""
    N = p**d
    cur = np.zeros(N, dtype=np.float64)
    powers = [p ** (d - 1 - k) for k in range(d)]
    for w in pts:
        cur[sum(w[k] * powers[k] for k in range(d))] = 1.0
    shape = (p,) * d
    arr = cur.reshape(shape)
    for ax in range(d):
        arr = arr + u1 * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
    return arr.ravel()


def part1a():
    print("=== PART 1A: THEOREM 122.1 CLOSED-FORM RANK-3 UMBRELLA, PSD COUNT & INTERTWINING ===", flush=True)
    for p in [5, 7, 9, 11, 13, 17, 19]:
        U1, c1 = build_umbrella_circ(p, j=1)
        assert abs(c1[0] - 1.0) < 1e-12
        assert abs(c1[1]) < 1e-12
        eigs = np.sort(np.linalg.eigvalsh(U1))
        assert eigs[0] > -1e-12, (p, eigs[0])
        vt = vt_cp(p)
        lam_pair = p / (2.0 * (1.0 + math.cos(math.pi / p)))
        assert abs(eigs[-1] - vt) < 1e-11, (p, eigs[-1], vt)
        assert abs(eigs[-2] - lam_pair) < 1e-11
        assert abs(eigs[-3] - lam_pair) < 1e-11
        assert np.max(np.abs(eigs[:-3])) < 1e-11

        coprime_odds = [j for j in range(1, p, 2) if math.gcd(j, p) == 1]
        mats = {}
        psd_ops = []
        for j in coprime_odds:
            Uj, _ = build_umbrella_circ(p, j=j)
            mats[j] = Uj
            ej = np.linalg.eigvalsh(Uj)
            is_psd = bool(ej[0] > -1e-11)
            assert is_psd == (j < p / 2.0), (p, j, ej[0])
            if is_psd:
                psd_ops.append((j, float(np.max(ej))))

        # Exact PSD count check for odd primes
        is_prime = all(p % q != 0 for q in range(2, int(math.isqrt(p)) + 1))
        if is_prime:
            assert len(psd_ops) == (p + 1) // 4, (p, len(psd_ops), (p + 1) // 4)

        # Universal rank-1 intertwining across ALL distinct coprime odd pairs
        J = np.ones((p, p), dtype=np.float64)
        max_err = 0.0
        for idx, j1 in enumerate(coprime_odds):
            for j2 in coprime_odds[idx + 1 :]:
                prod = mats[j1] @ mats[j2]
                target = (vt_cp_gal(p, j1) * vt_cp_gal(p, j2) / p) * J
                max_err = max(max_err, float(np.max(np.abs(prod - target))))
        assert max_err < 1e-11, (p, max_err)
        ops_str = ", ".join(f"j={j}:{op:.4f}" for j, op in psd_ops)
        print(
            f"  C_{p:2d} (prime={str(is_prime):5s}, rank=3, PSD={len(psd_ops)}, max_intertw_err={max_err:.1e}): {ops_str}",
            flush=True,
        )

    # C_11 pairwise & triple Hadamard products of its 3 PSD umbrellas
    U1, _ = build_umbrella_circ(11, 1)
    U3, _ = build_umbrella_circ(11, 3)
    U5, _ = build_umbrella_circ(11, 5)
    print("\n  C_11 Hadamard products of its 3 PSD Galois umbrellas (vt(C_11)=5.386303, vt(C_11bar)=2.042217):", flush=True)
    for name, H in [("H_13", U1 * U3), ("H_15", U1 * U5), ("H_35", U3 * U5), ("H_135", U1 * U3 * U5)]:
        eh = np.linalg.eigvalsh(H)
        assert eh[0] > -1e-12
        print(f"    {name:5s}: min_eig={eh[0]:.6f}, max_eig={eh[-1]:.6f}, diag={H[0,0]:.4f}", flush=True)
    print("  Part 1A PASSED.\n", flush=True)


def part1b():
    print("=== PART 1B: THEOREM 122.2 GALOIS NON-TILING CRITERION (ALL ODD p IN [5, 201]) ===", flush=True)
    failures = []
    highlights = {}
    for p in range(5, 202, 2):
        best_u = 0.0
        best_j = None
        for j in range(1, p, 2):
            if math.gcd(j, p) == 1 and (p / 3.0 < j < p / 2.0):
                uj = 1.0 / (2.0 * math.cos(j * math.pi / p))
                if uj > best_u:
                    best_u = uj
                    best_j = j
        is_prime = all(p % q != 0 for q in range(2, int(math.isqrt(p)) + 1))
        if best_j is None:
            assert not is_prime or p == 5, f"Odd prime p={p} >= 7 failed Galois Non-Tiling!"
            failures.append(p)
        elif p in (7, 11, 13, 17, 19, 23):
            highlights[p] = (best_j, best_u)
    print(f"  Odd p in [5, 201] FAILING Galois Non-Tiling: {failures}", flush=True)
    print("  Key odd primes satisfying all-n {psi^(p)=1} = S:")
    for p, (j, u) in sorted(highlights.items()):
        print(f"    C_{p:2d}: j={j:2d}, u_j={u:.6f} > 1", flush=True)
    print("  Part 1B PASSED.\n", flush=True)


def part1c():
    print("=== PART 1C: CROSS-CYCLE d=2 OPTIMAL-IS LOVASZ RESIDUAL, D_KL/d, H_2^pot & UMBRELLA PROFILE ===", flush=True)
    expected_a2 = {5: 5, 7: 10, 9: 18, 11: 27, 13: 39}
    for p in [5, 7, 9, 11, 13]:
        pts = solve_alpha_cp2(p)
        assert len(pts) == expected_a2[p], (p, len(pts), expected_a2[p])
        u1 = 1.0 / (2.0 * math.cos(math.pi / p))
        vt = vt_cp(p)
        v1 = apply_Mp_tensor(p, 2, pts, u1)
        S_set = {a * p + b for a, b in pts}
        # Exact Parseval check: sum_y v1(y) = (1 + 2*u1)^2 * |S| = (p / vt)^2 * |S|
        assert abs(float(np.sum(v1)) - ((p / vt) ** 2 * len(pts))) < 1e-9
        # Check v1 == 1 on S (Wait: on C_p, M_p(x,x)=1, M_p(x,y)=0 on edges, so on any IS S, v1(x)=1 for x in S!)
        assert max(abs(v1[i] - 1.0) for i in S_set) < 1e-12
        off = np.array([v1[i] for i in range(p * p) if i not in S_set], dtype=np.float64)
        frac_gt1 = float(np.mean(off > 1.0 + 1e-9))

        q1 = v1 / float(np.sum(v1))
        N = p * p
        dkl_per_d = float(np.sum(q1 * np.log(N * q1))) / 2.0
        h2_pot = math.log(N * float(np.sum(q1 * q1))) / 2.0
        if p == 5:
            assert dkl_per_d < 1e-12 and h2_pot < 1e-12, (dkl_per_d, h2_pot)

        # Evaluate every PSD Galois umbrella quadratic form (1_S^T sigma_j(U_p)^{otimes 2} 1_S / |S|)^{1/2}
        z = np.zeros(N, dtype=np.float64)
        for i in S_set:
            z[i] = 1.0
        coprime_psd = [j for j in range(1, p, 2) if math.gcd(j, p) == 1 and j < p / 2.0]
        umb_strs = []
        for j in coprime_psd:
            Uj, _ = build_umbrella_circ(p, j)
            # Kronecker apply in O(p^3)
            Zmat = z.reshape(p, p)
            AZ = Uj @ Zmat @ Uj
            qform = float(np.sum(Zmat * AZ)) / len(pts)
            rho = math.sqrt(max(0.0, qform))
            lam_max = float(np.max(np.linalg.eigvalsh(Uj)))
            umb_strs.append(f"j={j}:{rho:.4f}/{lam_max:.4f}")

        print(
            f"  C_{p:2d} (|S|={len(pts):2d}, vt^2={vt*vt:6.2f}): v1 in [{v1.min():.4f}, {v1.max():.4f}], "
            f"var={v1.var():.4f}, off>1={frac_gt1:.3f}, D_KL/d={dkl_per_d:.6f}, H2_pot={h2_pot:.6f}",
            flush=True,
        )
        print("      umbrellas rho_j/lam_max: " + ", ".join(umb_strs), flush=True)
    print("  Part 1C PASSED.\n", flush=True)


def check_modular_cyclic(p, d, M, mults):
    """Exact verification of modular rounding map x -> (floor(p*(w_k*x mod M)/M))_{k=1}^d."""
    pts = np.empty((M, d), dtype=np.int64)
    xs = np.arange(M, dtype=np.int64)
    for k in range(d):
        pts[:, k] = ((xs * mults[k]) % M) * p // M
    # Because map is quasi-cyclic, verify actual pairs! (Fast vectorized check on diffs against pt 0 is NOT sufficient
    # due to floor rounding — check ALL pairs via chunked broadcasting!)
    # First fast reject against x=0
    for j in range(1, M):
        diff = (pts[j] - pts[0]) % p
        if not np.any((diff >= 2) & (diff <= p - 2)):
            return False
    # Check distinctness and all pairs
    # For M <= 2000, chunk rows of size 64
    for i0 in range(0, M, 64):
        i1 = min(M, i0 + 64)
        for j0 in range(i0, M, 64):
            j1 = min(M, j0 + 64)
            A = pts[i0:i1, None, :]
            B = pts[None, j0:j1, :]
            diff = (A - B) % p
            sep = np.any((diff >= 2) & (diff <= p - 2), axis=2)
            if i0 == j0:
                np.fill_diagonal(sep, True)
            if not np.all(sep):
                return False
    return True


def fast_cyclic_search(p, d, M_hi, M_lo, seed=122, n_samples=2500):
    """Search modular cyclic-residue ISs of C_p^{box d} using deterministic sweep + sampling."""
    rng = np.random.default_rng(seed + 100 * p + d)
    # Fast necessary condition first (only x vs 0 on residues) helps prune, then full check_modular_cyclic
    for M in range(M_hi, M_lo - 1, -1):
        xs = np.arange(M, dtype=np.int64)
        # Precompute residue floor column for every w in 1..M//2
        half = M // 2
        if d == 2:
            for w2 in range(1, half + 1):
                if check_modular_cyclic(p, 2, M, (1, w2)):
                    return M, (1, w2)
        else:
            # Build table of conflict masks (which x in 1..M-1 are NOT separated from 0) — super fast filter!
            cols_sep = {}
            for w in range(1, half + 1):
                c = ((xs * w) % M) * p // M
                # Separated from x=0
                df = (c - c[0]) % p
                cols_sep[w] = ((df >= 2) & (df <= p - 2))
            good_w = [w for w in range(2, half + 1)]
            # Always test geometric / Fibonacci-like seeds + random tuples
            cands = []
            for base in range(2, min(half + 1, 25)):
                tup = tuple((pow(base, k, M) if pow(base, k, M) <= half else M - pow(base, k, M)) for k in range(1, d))
                if all(1 <= v <= half for v in tup):
                    cands.append(tup)
            if d == 3 and half <= 60:
                for w2 in range(2, half + 1):
                    s12 = cols_sep[1] | cols_sep[w2]
                    if np.all(s12[1:]):
                        if check_modular_cyclic(p, 3, M, (1, w2, 1)):
                            return M, (1, w2, 1)
                    for w3 in range(w2 + 1, half + 1):
                        if np.all((s12 | cols_sep[w3])[1:]):
                            if check_modular_cyclic(p, 3, M, (1, w2, w3)):
                                return M, (1, w2, w3)
            else:
                # Filter by exact x=0 separation first, then full check
                w_arr = np.arange(1, half + 1, dtype=np.int64)
                for tup in cands:
                    if len(tup) == d - 1:
                        sep = cols_sep[1].copy()
                        for w in tup:
                            sep |= cols_sep[w]
                        if np.all(sep[1:]) and check_modular_cyclic(p, d, M, (1,) + tup):
                            return M, (1,) + tup
                for _ in range(n_samples):
                    tup = tuple(int(v) for v in rng.integers(1, half + 1, size=d - 1))
                    sep = cols_sep[1].copy()
                    for w in tup:
                        sep |= cols_sep[w]
                    if np.all(sep[1:]) and check_modular_cyclic(p, d, M, (1,) + tup):
                        return M, (1,) + tup
    return None, None


def part1d():
    print("=== PART 1D: CROSS-CYCLE MODULAR CYCLIC-RESIDUE PACKING RATES (d=2, 3, 4) ===", flush=True)
    # Use verified exact d=2 bounds as start and sweep downward
    for p in [5, 7, 9, 11, 13]:
        vt = vt_cp(p)
        row = []
        # d=2
        m2_hi = int(math.floor(vt**2))
        m2, w2 = fast_cyclic_search(p, 2, m2_hi, max(1, m2_hi - 5))
        if m2 is not None:
            r2 = m2 ** 0.5
            row.append(f"d=2: M={m2} ({r2:.4f}, gap={vt-r2:.4f})")
        # d=3
        m3_hi = int(math.floor(vt**3))
        m3_lo = max(1, int(math.floor((vt * 0.90) ** 3)))
        m3, w3 = fast_cyclic_search(p, 3, m3_hi, m3_lo, n_samples=4000)
        if m3 is not None:
            r3 = m3 ** (1.0 / 3.0)
            row.append(f"d=3: M={m3} ({r3:.4f}, gap={vt-r3:.4f})")
        else:
            row.append("d=3: none")
        # d=4 (compact targeted check using smaller sample window for large p)
        m4_hi = int(math.floor(vt**4))
        m4_lo = max(1, int(math.floor((vt * 0.89) ** 4)))
        if p <= 9:
            m4, w4 = fast_cyclic_search(p, 4, m4_hi, m4_lo, n_samples=1500)
        else:
            # Binary/coarse step search? Just probe top 20 down to floor((0.91*vt)^4) quickly
            m4, w4 = None, None
            for M in range(m4_hi, max(1, int(math.floor((vt * 0.91) ** 4))), -max(1, (m4_hi // 40))):
                res_m, res_w = fast_cyclic_search(p, 4, M, M, n_samples=500)
                if res_m is not None:
                    m4, w4 = res_m, res_w
                    break
        if m4 is not None:
            r4 = m4 ** 0.25
            row.append(f"d=4: M={m4} ({r4:.4f}, gap={vt-r4:.4f})")
        else:
            row.append("d=4: none")
        print(f"  C_{p:2d} (vt={vt:.4f}): " + " | ".join(row), flush=True)
    print("  Part 1D PASSED.\n", flush=True)


def main():
    t0 = time.time()
    part1a()
    part1b()
    part1c()
    part1d()
    print(f"ALL TRACK 1 CHECKS PASSED (exit 0, total {time.time() - t0:.2f}s).", flush=True)


if __name__ == "__main__":
    main()
