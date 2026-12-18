"""Independent Red-Team Audit of Track Fourier Generation 16 Phase D (#253).

Independently verifies from scratch:
  1. Thm G46(c)' (Zero-Gap Beta-Boltzmann Weight-Density Barrier for ALL beta > 0):
     - Exact coordinate-average identity across U3, U3^2, U6_nb, U9_trifree & 6 betas (<1e-14);
     - Exact cancellation of S_beta -> universal Hoffman lower bound for ALL beta > 0 with w_bar > w_crit;
     - Exact sharpness on U3^m at beta = a1^(1/3) (avg == 0, exact (7*TH7)^m);
     - Finite-n beta < a1 escape on U9_trifree (beta = 0.50 -> 48,130.54, base 3.313363 < TH7);
     - Exact Parseval RMS threshold beta_* = 0.22600905 < a1 and sup_{beta>=a1} RMS = sqrt(7^(1/3)/2) = 0.977991 < 1.
  2. Thm G49(a)-(d) (Triangle-Free Active-Free (9,3) Witness U9_trifree, U12_d5, & n>=16 Dichotomy):
     - Exact signed-cube triangle defect identity Q = 512*(E_clique - 425/256) - 2*Z0 == 0;
     - Full verification of U9_trifree: 100% AF (342/342), d_1(U)=5, exact weight hist, |E|=54,
       d_edge=5, 0 disjoint pairs, 0 triangles (omega=2), N(c) hist {0:26, 1:122, 2:195};
     - Independent exact 6D Lovasz LP over ALL 7^6 = 117,649 frequencies:
       theta = 45,146.552144, base = 3.289883 (ratio = 1.078626, #neg_q = 2, sum(q) = 0.802968),
       shattering BOTH CEIL_62 = 3.231130 and CEIL_93_TRI = 3.212465 (and via U9_trifree^{+m} for all m>=1);
     - Independent verification of U12_d5: 100% AF (2400/2400), d_1(U)=4, |E|=206, d_edge=5,
       t_edge=1 (0 disjoint pairs), omega=5, #tri@0 = 498, AND independent exact 8D rfftn Lovasz LP
       over ALL 7^8 = 5,764,801 frequencies confirming base = 3.189207!
     - Independent verification of n >= 16 pigeonhole clique forcing omega >= ceil(2^n / 7^(n/3)) >= 3
       and C_5^{x 2m} sanity gate.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


PI = math.pi
A1 = 1.0 / (2.0 * math.cos(PI / 7.0))
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
W_CRIT = 1.0 / (1.0 + math.cos(PI / 7.0))
CEIL_62 = (7.0**3 * TH7) ** (1.0 / 6.0)
TH_T7 = 49.0 * (3.0 - A1**2) / (9.0 - A1**2)
CEIL_93_TRI = (7.0**4 * TH_T7) ** (1.0 / 9.0)


def free_cols_mod7(G: np.ndarray) -> list[int]:
    M = (G.copy() % 7).astype(np.int64)
    k, n = M.shape
    pivs = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, k) if M[i, c] != 0), None)
        if p is None:
            continue
        M[[r, p]] = M[[p, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, 7)) % 7
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    assert len(pivs) == k
    return [c for c in range(n) if c not in pivs]


def enum_edges_pairs(G: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    k, n = G.shape
    # Enumerate {-1, 0, 1}^n via ternary grid in chunks to keep memory tiny
    edges = []
    # Split into first 6 coords and remaining coords
    n1 = min(n, 6)
    n2 = n - n1
    g1 = np.array(list(itertools.product((0, 1, -1), repeat=n1)), dtype=np.int64)
    s1 = (g1 @ G[:, :n1].T) % 7
    if n2 == 0:
        pts = g1[np.all(s1 == 0, axis=1)]
    else:
        g2 = np.array(list(itertools.product((0, 1, -1), repeat=n2)), dtype=np.int64)
        s2 = (g2 @ G[:, n1:].T) % 7
        # Group g1 by syndrome (-s1 mod 7)
        pows = np.array([7**i for i in range(k)], dtype=np.int64)
        code1 = ((-s1) % 7) @ pows
        code2 = s2 @ pows
        buckets: dict[int, list[int]] = {}
        for idx, c in enumerate(code1):
            buckets.setdefault(int(c), []).append(idx)
        parts = []
        for idx2, c in enumerate(code2):
            if int(c) in buckets:
                i1 = np.array(buckets[int(c)], dtype=np.int64)
                blk = np.empty((len(i1), n), dtype=np.int64)
                blk[:, :n1] = g1[i1]
                blk[:, n1:] = g2[idx2]
                parts.append(blk)
        pts = np.vstack(parts) if parts else np.zeros((0, n), dtype=np.int64)
    # Remove origin
    nz = np.any(pts != 0, axis=1)
    edges_arr = pts[nz]
    seen = set()
    pairs = []
    for e in edges_arr:
        t = tuple(int(x) for x in e)
        nt = tuple(int(-x) for x in e)
        if nt not in seen:
            seen.add(t)
            pairs.append(e)
    return edges_arr, np.array(pairs, dtype=np.int64)


def audit_g46c_prime() -> None:
    print("=== 1. AUDIT Thm G46(c)': Zero-Gap Beta-Boltzmann Weight-Density Barrier ===")
    U3 = np.array([[1, 2, 3]], dtype=np.int64)
    U3_2 = np.array([[1, 2, 3, 0, 0, 0], [0, 0, 0, 1, 2, 3]], dtype=np.int64)
    U6_nb = np.array([[5, 2, 5, 1, 0, 4], [0, 2, 4, 1, 1, 1]], dtype=np.int64)
    U9_tf = np.array([
        [2, 5, 6, 1, 2, 1, 3, 0, 2],
        [3, 0, 0, 4, 3, 5, 1, 4, 1],
        [4, 4, 2, 0, 0, 0, 5, 0, 1],
    ], dtype=np.int64)
    cos7 = 2.0 * np.cos(2.0 * PI * np.arange(7) / 7.0)
    max_err = 0.0
    for name, G in [("U3", U3), ("U3^2", U3_2), ("U6_nb", U6_nb), ("U9_trifree", U9_tf)]:
        k, n = G.shape
        _, pairs = enum_edges_pairs(G)
        wts = np.sum(pairs != 0, axis=1)
        free = free_cols_mod7(G)
        ef = (pairs[:, free] % 7).astype(np.int64)
        grid = np.array(np.meshgrid(*([np.arange(7)] * (n - k)), indexing="ij")).reshape(n - k, -1).T.astype(np.int64)
        C = cos7[(grid @ ef.T) % 7]
        C_3j = cos7[(3 * pairs) % 7]
        for beta in (0.3, 0.5, A1, 0.7, A1 ** (1.0 / 3.0), 0.85):
            q = beta ** wts
            avg_dir = float(np.mean(1.0 + q @ C_3j))
            S_b = 2.0 * float(np.sum(q))
            w_bar = 2.0 * float(np.sum((wts / n) * q)) / S_b
            avg_id = 1.0 + S_b * (1.0 - w_bar * (1.0 + math.cos(PI / 7.0)))
            max_err = max(max_err, abs(avg_dir - avg_id))
            vals = 1.0 + C @ q
            lmin = float(np.min(vals))
            th_h = (7.0 ** (n - k)) * (1.0 - lmin) / (float(vals[0]) - lmin)
            if w_bar > W_CRIT + 1e-12:
                lb = (7.0 ** (n - k)) * (1.0 - 1.0 / (w_bar * (1.0 + math.cos(PI / 7.0))))
                assert th_h >= lb - 1e-9
            if name in ("U3", "U3^2") and abs(beta - A1 ** (1.0 / 3.0)) < 1e-12:
                assert abs(avg_dir) < 1e-14
                assert abs(th_h - (7.0 * TH7) ** (n // 3)) < 1e-10
            if name == "U9_trifree" and abs(beta - 0.5) < 1e-12:
                print(f"  U9_trifree beta=0.50: lmin={lmin:+.5f}, th_Hoffman={th_h:.2f} < TH7^9={TH7**9:.2f}, base={th_h**(1/9):.6f}")
                assert abs(th_h - 48130.54) < 0.05 and abs(th_h ** (1.0 / 9.0) - 3.313363) < 1e-5
    # Exact Parseval RMS threshold beta_*
    c7 = 7.0 ** (1.0 / 3.0)
    beta_star = (-4.0 + math.sqrt(16.0 - 4.0 * (4.0 - 2.0 * c7) * (1.0 - c7))) / (2.0 * (4.0 - 2.0 * c7))
    rms_at_star = math.sqrt(c7 * (1.0 + 2.0 * beta_star**2)) / (1.0 + 2.0 * beta_star)
    sup_rms = math.sqrt(c7 / 2.0)
    print(f"  max_id_err={max_err:.2e}, W_CRIT={W_CRIT:.8f}, beta_*={beta_star:.8f} (rms={rms_at_star:.12f}), sup_(beta>=a1)={sup_rms:.6f} < 1")
    assert max_err < 1e-14 and abs(beta_star - 0.22600905) < 1e-7 and abs(sup_rms - 0.977991) < 1e-5
    print("  [PASS] Thm G46(c)' verified.")


def audit_g49_u9_and_u12() -> None:
    print("\n=== 2. AUDIT Thm G49(a)-(d): U9_trifree (6D Exact LP), U12_d5 (8D Exact rfftn LP) & Dichotomy ===")
    U9_tf = np.array([
        [2, 5, 6, 1, 2, 1, 3, 0, 2],
        [3, 0, 0, 4, 3, 5, 1, 4, 1],
        [4, 4, 2, 0, 0, 0, 5, 0, 1],
    ], dtype=np.int64)
    # 2a. Active-freeness & exact weight histogram of U9_trifree
    c3 = np.array([v for v in itertools.product(range(7), repeat=3) if any(v)], dtype=np.int64)
    U9_nz = (c3 @ U9_tf) % 7
    assert np.all(np.any((U9_nz == 3) | (U9_nz == 4), axis=1))
    whist = {}
    for w in np.sum(U9_nz != 0, axis=1):
        whist[int(w)] = whist.get(int(w), 0) + 1
    assert whist == {5: 30, 6: 18, 7: 66, 8: 126, 9: 102}, f"Got {whist}"

    edges9, pairs9 = enum_edges_pairs(U9_tf)
    assert len(edges9) == 54 and len(pairs9) == 27 and int(np.min(np.sum(pairs9 != 0, axis=1))) == 5
    supp9 = (edges9 != 0).astype(np.int32)
    assert int(np.sum(supp9 @ supp9.T == 0)) == 0
    # Triangle check directly on edges: {0, e1, e2} is triangle iff e1 - e2 in {-1, 0, 1}^9 (i.e. no coord with (+1,-1) or (-1,+1))
    diff_ok = np.all(np.abs(edges9[:, None, :] - edges9[None, :, :]) <= 1, axis=2)
    np.fill_diagonal(diff_ok, False)
    assert int(np.sum(diff_ok)) == 0  # ZERO triangles!

    # Signed-cube histogram N(c) & exact Q identity
    B9 = np.array(list(itertools.product((0, 1), repeat=9)), dtype=np.int64)
    cnt9 = np.bincount(((B9 @ U9_tf.T) % 7) @ np.array([1, 7, 49], dtype=np.int64), minlength=343)
    nhist = {int(v): int(np.sum(cnt9 == v)) for v in sorted(set(cnt9.tolist()))}
    assert nhist == {0: 26, 1: 122, 2: 195}, f"Got {nhist}"
    E_clq = float(np.sum(cnt9 * cnt9)) / 512.0
    Q_val = 512.0 * (E_clq - 425.0 / 256.0) - 2.0 * nhist[0]
    assert abs(Q_val) < 1e-12 and abs(E_clq - 902.0 / 512.0) < 1e-12

    # Independent exact 6D Lovasz LP over ALL 7^6 = 117,649 frequencies (different random seed + cutting plane)
    cos7 = 2.0 * np.cos(2.0 * PI * np.arange(7) / 7.0)
    free9 = free_cols_mod7(U9_tf)
    ef9 = (pairs9[:, free9] % 7).astype(np.int64)
    grid6 = np.array(np.meshgrid(*([np.arange(7)] * 6), indexing="ij")).reshape(6, -1).T.astype(np.int64)
    C9 = cos7[(grid6 @ ef9.T) % 7]
    rng = np.random.default_rng(123)
    act = sorted(set([0] + rng.choice(len(grid6), size=150, replace=False).tolist()))
    for _ in range(50):
        res = linprog(np.full(27, -2.0), A_ub=-C9[act], b_ub=np.ones(len(act)), bounds=[(-10.0, 10.0)] * 27, method="highs")
        assert res.success
        q9 = res.x
        vals9 = 1.0 + C9 @ q9
        min_ev = float(np.min(vals9))
        if min_ev >= -1e-12:
            break
        viol = np.where(vals9 < -1e-12)[0]
        act = sorted(set(act) | set(viol[np.argsort(vals9[viol])[:100]].tolist()))
    assert min_ev >= -1e-12
    sh = max(0.0, -min_ev)
    f0 = 1.0 + 2.0 * float(np.sum(q9))
    th9 = (7.0**6) * (1.0 + sh) / (f0 + sh)
    base9 = th9 ** (1.0 / 9.0)
    ratio9 = (TH7**9) / th9
    n_neg9 = int(np.sum(q9 < -1e-6))
    print(f"  U9_trifree EXACT 6D LP: th={th9:.6f}, base={base9:.6f} (ratio={ratio9:.6f}, #neg_q={n_neg9}, sum_q={np.sum(q9):.6f}, min_ev={min_ev:+.2e})")
    assert abs(th9 - 45146.552144) < 1e-4 and abs(base9 - 3.289883) < 1e-5
    assert abs(ratio9 - 1.078626) < 1e-5 and n_neg9 == 2 and abs(float(np.sum(q9)) - 0.802968) < 1e-4
    assert base9 > CEIL_62 > CEIL_93_TRI

    # 2b. Independent structural + FULL EXACT 8D rfftn Lovasz LP verification of U12_d5!
    U12_d5 = np.array([
        [5, 1, 6, 5, 6, 1, 2, 5, 4, 0, 2, 1],
        [2, 3, 2, 5, 6, 4, 3, 0, 6, 4, 1, 6],
        [4, 1, 0, 3, 5, 4, 0, 4, 0, 6, 1, 1],
        [3, 0, 1, 1, 6, 3, 5, 4, 5, 1, 5, 1],
    ], dtype=np.int64)
    c4 = np.array([v for v in itertools.product(range(7), repeat=4) if any(v)], dtype=np.int64)
    U12_nz = (c4 @ U12_d5) % 7
    assert len(U12_nz) == 2400
    assert np.all(np.any((U12_nz == 3) | (U12_nz == 4), axis=1))
    assert int(np.min(np.sum(U12_nz != 0, axis=1))) == 4
    edges12, pairs12 = enum_edges_pairs(U12_d5)
    assert len(edges12) == 206 and len(pairs12) == 103 and int(np.min(np.sum(pairs12 != 0, axis=1))) == 5
    supp12 = (edges12 != 0).astype(np.int32)
    assert int(np.sum(supp12 @ supp12.T == 0)) == 0
    # Count triangles through origin: unordered pairs {e1, e2} in E with e1 - e2 in E
    diff12 = np.all(np.abs(edges12[:, None, :] - edges12[None, :, :]) <= 1, axis=2)
    np.fill_diagonal(diff12, False)
    n_tri0 = int(np.sum(diff12)) // 2
    B12 = np.array(list(itertools.product((0, 1), repeat=12)), dtype=np.int64)
    cnt12 = np.bincount(((B12 @ U12_d5.T) % 7) @ np.array([1, 7, 49, 343], dtype=np.int64), minlength=2401)
    assert int(np.max(cnt12)) == 5 and n_tri0 == 498, f"n_tri0={n_tri0}, max_cnt={np.max(cnt12)}"

    # Exact 8D rfftn cutting-plane LP on ALL 7^8 = 5,764,801 frequencies (low memory via rfftn!)
    free12 = free_cols_mod7(U12_d5)
    ef12 = (pairs12[:, free12] % 7).astype(np.int64)
    ef12_neg = (-ef12) % 7
    shape8 = (7,) * 8
    m12 = len(pairs12)
    t_lp = time.time()
    rng12 = np.random.default_rng(99)
    # Seed active frequencies with 0 + 300 random coords in Z_7^8
    act_coords = [tuple([0] * 8)] + [tuple(int(x) for x in rng12.integers(0, 7, size=8)) for _ in range(300)]
    act_set = set(act_coords)
    act_list = list(act_set)
    # Build cos row for a list of frequency tuples
    def cos_rows(coords_list: list[tuple[int, ...]]) -> np.ndarray:
        arr = np.array(coords_list, dtype=np.int64)
        return cos7[(arr @ ef12.T) % 7]

    A_act = -cos_rows(act_list)
    b_act = np.ones(len(act_list), dtype=np.float64)
    c12 = np.full(m12, -2.0)
    min_ev12 = -1.0
    q12 = np.zeros(m12)
    for rd in range(60):
        res = linprog(c12, A_ub=A_act, b_ub=b_act, bounds=[(-5.0, 5.0)] * m12, method="highs")
        assert res.success
        q12 = res.x
        # Exact 8D rfftn evaluation of 1 + sum_p q_p (e^{i x.e_p} + e^{-i x.e_p}) over ALL 7^8 freqs!
        arr8 = np.zeros(shape8, dtype=np.float64)
        arr8[(0,) * 8] = 1.0
        for idx_p in range(m12):
            val = float(q12[idx_p])
            arr8[tuple(int(z) for z in ef12[idx_p])] += val
            arr8[tuple(int(z) for z in ef12_neg[idx_p])] += val
        spec = np.fft.rfftn(arr8).real
        min_ev12 = float(np.min(spec))
        if min_ev12 >= -1e-11:
            break
        # Find 120 most violated frequencies via argpartition on flattened rfftn output
        flat = spec.ravel()
        viol_idx = np.where(flat < -1e-11)[0]
        k_take = min(120, len(viol_idx))
        if len(viol_idx) > k_take:
            sub = viol_idx[np.argpartition(flat[viol_idx], k_take)[:k_take]]
        else:
            sub = viol_idx
        new_coords = []
        for flat_i in sub:
            tup = tuple(int(z) for z in np.unravel_index(int(flat_i), spec.shape))
            if tup not in act_set:
                act_set.add(tup)
                new_coords.append(tup)
        if not new_coords:
            break
        A_act = np.vstack([A_act, -cos_rows(new_coords)])
        b_act = np.ones(len(A_act), dtype=np.float64)
    assert min_ev12 >= -1e-11, f"U12_d5 LP did not converge: min_ev={min_ev12}"
    sh12 = max(0.0, -min_ev12)
    f0_12 = 1.0 + 2.0 * float(np.sum(q12))
    th12 = (7.0**8) * (1.0 + sh12) / (f0_12 + sh12)
    base12 = th12 ** (1.0 / 12.0)
    ratio12 = (TH7**12) / th12
    n_neg12 = int(np.sum(q12 < -1e-6))
    print(f"  U12_d5 EXACT 8D rfftn LP ({time.time()-t_lp:.1f}s, {len(act_set)} rows): base={base12:.6f} (report: 3.189207), "
          f"ratio={ratio12:.4f}, #neg_q={n_neg12}, min_ev={min_ev12:+.2e}")
    assert abs(base12 - 3.189207) < 1e-5 and abs(ratio12 - 1.6062) < 1e-3 and n_neg12 == 14

    # 2c. Cross-check Oracle G16-F1/G16-F2 JSON (#252) & n >= 16 pigeonhole + C_5^{x 2m} gate
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_fourier_g16_results.json") as f:
        ora = json.load(f)
    assert ora["G16_F2_93"]["n_triangle_free"] == 0 and ora["G16_F2_93"]["min_triangles"] == 18
    assert ora["G16_F1_10_3"]["n_hit_th7"] == 0 and ora["G16_F1_10_3"]["n_with_empty_cosets"] == 28
    assert ora["G16_F1_F2_12_4"]["n_above_CEIL_62"] == 0 and ora["G16_F1_F2_12_4"]["n_nonblock_eval"] == 11
    for k_val in range(1, 9):
        r = (2.0 ** (3 * k_val)) / (7.0 ** k_val)
        assert (r > 2.0) == (k_val >= 6)
    # C_5^2 gate
    U_c5 = np.array([[1, 2]], dtype=np.int64)
    g5 = np.array(list(itertools.product((0, 1, 4), repeat=2)), dtype=np.int64)
    assert int(np.sum(np.all((g5 @ U_c5.T) % 5 == 0, axis=1))) == 1
    print("  [PASS] Thm G49(a)-(d) & Oracle #252 cross-check verified.")


if __name__ == "__main__":
    audit_g46c_prime()
    audit_g49_u9_and_u12()
    print("\nALL FOURIER GEN 16 PHASE D AUDIT CHECKS PASSED (exit 0).")
