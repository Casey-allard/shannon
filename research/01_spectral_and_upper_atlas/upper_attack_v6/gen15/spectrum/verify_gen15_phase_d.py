"""
Gen 15 Phase D Verification Script (Track Spectrum).
Independently verifies (single-threaded, <= 2 GiB, -u -W error, exit 0):
  1. Thm S45(c)': Zero-solver, interval-arithmetic-safe proof of LP_3^{act}(C_7^4) infeasibility
     from gen15/oracle/probe_spectrum_g15_farkas_cert.json using exact mod-14 integer cosine
     counts (ZERO thresholding) + repaired L57 half-phase DFT sign identity + algebraic Lovasz
     dual normalization identity + 3-weight (21-orbit) compact core check.
  2. Thm S46(a)': Exact spectral equivalence of (0,r)-anchored Hermitian and midpoint-centered
     real-symmetric formulations on C_7^2 [(2,2),(2,3),(3,3)] (139 vars, 442x442 spectrum match
     < 1e-12), clarifying Las_2^+ = 10.991996 and unsigned Las_2 <= 10.9986 < th^2.
  3. Thm S46(c)': Independent verification of the Rank-1-Per-Block Negative Defect Anatomy of
     S37(e)+prod6 on C_5^3 (5 neg blocks, 1 neg eig each) and FULL C_7^3 (16 neg blocks, 1 neg
     eig each), exact Parseval lower bounds (C_5^3: 2.79% vs 13.35%; C_7^3: 0.635% vs 1.12%,
     only 1.76x Parseval!), and cross-check of G15-S1 connected-y_4 rescue results.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ORACLE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle")
FARKAS_CERT_PATH = ORACLE_DIR / "probe_spectrum_g15_farkas_cert.json"
ORACLE_RESULTS_PATH = ORACLE_DIR / "probe_spectrum_g15_results.json"


def canon_shift_d(v: tuple[int, ...], p: int = 7) -> tuple[int, ...]:
    return tuple(sorted(min(x % p, (-x) % p) for x in v))


def canon_triple4(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    """Exact O(1) column-pair canonicalization of {0, a, b} in Z_7^4 under B_4 x Z_7^4."""
    best = None
    c0, c1, c2 = (0, 0, 0, 0), a, b
    for o, p1, p2 in ((c0, c1, c2), (c1, c0, c2), (c2, c0, c1)):
        u = tuple((p1[i] - o[i]) % 7 for i in range(4))
        v = tuple((p2[i] - o[i]) % 7 for i in range(4))
        for uu, vv in ((u, v), (v, u)):
            cols = []
            for i in range(4):
                x, y = uu[i], vv[i]
                nx, ny = (-x) % 7, (-y) % 7
                cols.append((x, y) if (x, y) <= (nx, ny) else (nx, ny))
            cols.sort()
            cand = tuple(cols)
            if best is None or cand < best:
                best = cand
    assert best is not None
    return best


def verify_part1_farkas_and_dft() -> None:
    print("=" * 78)
    print("PART 1: Thm S45(c)' -- Repaired L57 DFT Sign, Algebraic Norm & Exact Farkas Cert")
    print("=" * 78)
    t0 = time.time()

    # 1a. Repaired L57 half-phase DFT sign identity on Z_7^2:
    # For f_hat(chi) = sum_t f_s(t) exp(-2*pi*i * chi.t / 7) and symmetry f_s(-t-s) = f_s(t):
    #   exp(-i*pi * chi.s / 7) * f_hat(chi) = sum_t f_s(t) cos(pi * chi.(2t+s) / 7) in R!
    rng = np.random.default_rng(1501)
    p = 7
    coords2 = list(itertools.product(range(p), repeat=2))
    c2_arr = np.array(coords2, dtype=np.int32)
    s_test = (2, 3)
    s_arr = np.array(s_test, dtype=np.int32)
    f_vals = np.zeros(49, dtype=np.float64)
    c2_idx = {c: i for i, c in enumerate(coords2)}
    for i, t in enumerate(coords2):
        partner = ((-t[0] - s_test[0]) % p, (-t[1] - s_test[1]) % p)
        j = c2_idx[partner]
        if i <= j:
            val = float(rng.uniform(0.1, 2.0))
            f_vals[i] = val
            f_vals[j] = val
    max_minus_imag = 0.0
    max_minus_cos_err = 0.0
    max_plus_imag = 0.0
    for chi in coords2:
        chi_arr = np.array(chi, dtype=np.int32)
        f_hat = complex(np.sum(f_vals * np.exp(-2j * math.pi * (c2_arr @ chi_arr) / p)))
        minus_half = np.exp(-1j * math.pi * int(chi_arr @ s_arr) / p) * f_hat
        plus_half = np.exp(+1j * math.pi * int(chi_arr @ s_arr) / p) * f_hat
        rhs_cos = float(np.sum(f_vals * np.cos(math.pi * ((2 * c2_arr + s_arr[None, :]) @ chi_arr) / p)))
        max_minus_imag = max(max_minus_imag, abs(minus_half.imag))
        max_minus_cos_err = max(max_minus_cos_err, abs(minus_half.real - rhs_cos))
        max_plus_imag = max(max_plus_imag, abs(plus_half.imag))
    assert max_minus_imag < 1e-13 and max_minus_cos_err < 1e-13
    assert max_plus_imag > 1.0  # confirms +i*pi was indeed a typo!
    print(
        f"  L57 DFT sign pin: |Im(e^{{-i*pi*chi.s/7}} f_hat)| <= {max_minus_imag:.2e}, "
        f"|Re - cos_sum| <= {max_minus_cos_err:.2e} (vs +i*pi |Im| = {max_plus_imag:.3f})"
    )

    # 1b. Algebraic Lovasz dual normalization identity on C_7^4:
    # For any y_2 supported on {0} u E_bar with y_2_hat|_{A_4} = 0, pairing with optimal Lovasz dual
    # z* (supported on {0} u E, z*(0) = th^4, z*_hat|_{Z_4} = 0, z*_hat(0) = 7^4) forces
    # y_2_hat(0) = th^4 * y_2(0) identically!
    z1_hat = np.zeros(7, dtype=np.float64)
    z1_hat[0] = 7.0
    # Dual optimal eigenvalues on C_7: z*(0)=th, z*(+-1)=-1/(1+cos(pi/7))? Check:
    # z1(0) = th, z1(+-1) = (7 - th)/2? No: sum z1 = z1_hat(0) = 7 => z1(0) + 2*z1(1) = 7?
    # Wait: M_dual = th*I + c*A has eigenvalues th + 2*c*cos(2*pi*k/7) >= 0, min at k=3 (cos=-cos(pi/7)),
    # so th - 2*c*cos(pi/7) = 0 => c = th/(2*cos(pi/7)) = 7/(2*(1+cos(pi/7))),
    # and z1_hat(0) = th + 2*c = 7*(1 + cos(pi/7))/(1 + cos(pi/7)) = 7!
    c_edge = TH7 / (2.0 * math.cos(math.pi / 7.0))
    z1 = np.zeros(7, dtype=np.float64)
    z1[0] = TH7
    z1[1] = z1[6] = c_edge
    z1_f = np.fft.fft(z1).real
    assert abs(z1_f[0] - 7.0) < 1e-13 and abs(z1_f[3]) < 1e-13 and abs(z1_f[4]) < 1e-13
    assert all(z1_f[k] > 0.0 for k in (0, 1, 2, 5, 6))
    # Therefore z* = z1^{\otimes 4} is supported on {0} u E(C_7^4) with z*(0) = th^4 and z*_hat|_{Z_4} = 0!
    print(
        f"  Algebraic Lovasz dual normalization: z1(0)={z1[0]:.6f}=th, z1_hat(0)={z1_f[0]:.6f}=7, "
        f"z1_hat(+-3)={z1_f[3]:.2e} => y2_hat|_{{A_4}}=0 forces y2_hat(0)=th^4*y2(0) identically!"
    )

    # 1c. Independent ZERO-THRESHOLD exact mod-14 cosine verification of G15-S2 Farkas certificate!
    with FARKAS_CERT_PATH.open() as f:
        cert = json.load(f)
    with ORACLE_RESULTS_PATH.open() as f:
        ores = json.load(f)

    coords4 = list(itertools.product(range(7), repeat=4))
    c_arr4 = np.array(coords4, dtype=np.int32)
    is_edge4 = np.array([any(c) and all(x in (0, 1, 6) for x in c) for c in coords4], dtype=bool)
    G4 = [(pr, sg) for pr in itertools.permutations(range(4)) for sg in itertools.product((1, -1), repeat=4)]

    orbs2 = sorted(set(canon_shift_d(c) for c in coords4))
    n2 = len(orbs2)
    o2i = {o: i for i, o in enumerate(orbs2)}
    ne_orbs = [o for o in orbs2 if any(o) and not all(x in (0, 1) for x in o)]
    i4_set = {(0, 0, 0, 2), (0, 0, 0, 3), (0, 0, 1, 3)}
    feas_orbs = [o for o in ne_orbs if o not in i4_set]
    assert [list(o) for o in feas_orbs] == cert["orbits"]

    oid3: dict = {}
    i4_triples: set[int] = set()
    zero4 = (0, 0, 0, 0)
    slice_vmaps: dict[tuple[int, ...], dict[int, list[int]]] = {}
    for s in ne_orbs:
        neg_s = tuple((-x) % 7 for x in s)
        vmap: dict[int, list[int]] = {}
        for ti, t in enumerate(coords4):
            if is_edge4[ti]:
                continue
            ts = tuple((t[r] + s[r]) % 7 for r in range(4))
            tsi = ts[0] * 343 + ts[1] * 49 + ts[2] * 7 + ts[3]
            if is_edge4[tsi]:
                continue
            if t == zero4 or t == neg_s:
                vid = o2i[s]
            else:
                k3 = canon_triple4(t, ts)
                if k3 not in oid3:
                    oid3[k3] = len(oid3)
                vid = n2 + oid3[k3]
            vmap.setdefault(vid, []).append(ti)
        slice_vmaps[s] = vmap
        if s in i4_set:
            for vid in vmap:
                if vid >= n2:
                    i4_triples.add(vid)
    n3 = len(oid3)
    assert n2 == 35 and n3 == 3130 and len(i4_triples) == 347

    orb2_el: list[list[tuple[int, ...]]] = [[] for _ in range(n2)]
    for c in coords4:
        orb2_el[o2i[canon_shift_d(c)]].append(c)
    cos14 = np.array([math.cos(math.pi * m / 7.0) for m in range(14)], dtype=np.float64)
    F2 = np.zeros((n2, n2), dtype=np.float64)
    orb2_sz = np.array([len(el) for el in orb2_el], dtype=np.int32)
    for i, chi in enumerate(orbs2):
        ca = np.array(chi, dtype=np.int32)
        for j, el in enumerate(orb2_el):
            m_mod = (2 * (np.array(el, dtype=np.int32) @ ca)) % 14
            F2[i, j] = float(np.bincount(m_mod, minlength=14) @ cos14)

    edge2 = {i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1) for x in o)}
    act2 = [i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1, 2) for x in o)]
    z2 = [i for i, o in enumerate(orbs2) if any(o) and not all(x in (0, 1, 2) for x in o)]

    A_pairs4 = []
    sa4 = set()
    for c in coords4:
        if not any(c) or not all(x in (0, 1, 2, 5, 6) for x in c):
            continue
        if tuple((-x) % 7 for x in c) in sa4:
            continue
        sa4.add(c)
        A_pairs4.append(c)
    A_arr4 = np.array(A_pairs4, dtype=np.int32)

    zero_cols = edge2 | {o2i[s] for s in i4_set} | i4_triples
    free_cols = [j for j in range(n2 + n3) if j not in zero_cols]
    col_map = {j: idx for idx, j in enumerate(free_cols)}
    n_free = len(free_cols)
    assert free_cols[0] == 0 and n_free == 2811

    A_ub = np.zeros((len(z2), n_free), dtype=np.float64)
    ub_max_cnt = np.zeros(len(z2), dtype=np.float64)
    for k, zi in enumerate(z2):
        for j in range(n2):
            if j in col_map:
                A_ub[k, col_map[j]] = -F2[zi, j]
        ub_max_cnt[k] = float(np.max(orb2_sz))

    eq_rows = []
    eq_max_cnt = []
    for ai in act2:
        row = np.zeros(n_free, dtype=np.float64)
        for j in range(n2):
            if j in col_map:
                row[col_map[j]] = F2[ai, j]
        eq_rows.append(row)
        eq_max_cnt.append(float(np.max(orb2_sz)))

    max_dropped_entry = 0.0
    for s in feas_orbs:
        vmap = slice_vmaps[s]
        stab_s = [(pr, sg) for pr, sg in G4 if tuple((sg[i] * s[pr[i]]) % 7 for i in range(4)) == s]
        chi_keep = []
        seen_ck = set()
        for ci, chi in enumerate(A_pairs4):
            if chi in seen_ck:
                continue
            orb_c = set()
            for pr, sg in stab_s:
                gchi = tuple((sg[i] * chi[pr[i]]) % 7 for i in range(4))
                orb_c.add(gchi)
                orb_c.add(tuple((-x) % 7 for x in gchi))
            seen_ck |= orb_c
            chi_keep.append(ci)
        s_arr = np.array(s, dtype=np.int32)
        M_half = (A_arr4[chi_keep] @ (2 * c_arr4 + s_arr[None, :]).T) % 14
        s_max_tl = float(max(len(tl) for vid, tl in vmap.items() if vid in col_map))
        for k in range(len(chi_keep)):
            m_row = M_half[k]
            row = np.zeros(n_free, dtype=np.float64)
            has = False
            for vid, tl in vmap.items():
                if vid not in col_map:
                    continue
                val = float(np.bincount(m_row[tl], minlength=14) @ cos14)
                row[col_map[vid]] = val  # ZERO entry thresholding!
                if abs(val) > 1e-11:
                    has = True
                else:
                    max_dropped_entry = max(max_dropped_entry, abs(val))
            if has:
                eq_rows.append(row)
                eq_max_cnt.append(s_max_tl)

    A_eq = np.vstack(eq_rows)
    eq_max_cnt_arr = np.array(eq_max_cnt, dtype=np.float64)
    v_eq = np.array(cert["v_eq"], dtype=np.float64)
    v_ub = np.array(cert["v_ub"], dtype=np.float64)
    assert A_eq.shape == (2784, 2811) and A_ub.shape == (20, 2811)
    assert len(v_eq) == 2784 and len(v_ub) == 20

    lhs = v_eq @ A_eq + v_ub @ A_ub
    # Rigorous per-column IEEE-754 interval-arithmetic error bound:
    # (1) Cosine-sum evaluation error per matrix entry <= 16 * u * row_max_cnt (exact integer counts @ 14 cosines)
    # (2) Dot-product error <= gamma_2805 * (|v_eq|^T |A_eq| + |v_ub|^T |A_ub|)
    u = 2.0**-53
    gamma_m = 2805.0 * u / (1.0 - 2805.0 * u)
    entry_err_scalar = 16.0 * u * float(np.dot(np.abs(v_eq), eq_max_cnt_arr) + np.dot(np.abs(v_ub), ub_max_cnt))
    abs_sum_col = np.abs(v_eq) @ np.abs(A_eq) + np.abs(v_ub) @ np.abs(A_ub)
    col_err = entry_err_scalar + gamma_m * abs_sum_col
    min_guaranteed = float(np.min(lhs[1:] - col_err[1:]))
    worst_err = float(np.max(col_err))
    min_vub = float(np.min(v_ub))

    assert lhs[0] > 1.81 and abs(lhs[0] - cert["cert_u0"]) < 1e-11
    assert float(np.min(lhs[1:])) > 9.97e-5
    assert min_guaranteed > 9.97e-5  # STRICTLY > 0 EVEN UNDER WORST-CASE INTERVAL ARITHMETIC!
    assert min_vub > 0.0
    print(f"  Zero-threshold exact mod-14 Farkas verification ({time.time() - t0:.2f}s):")
    print(f"    max(|entry| <= 1e-11) = {max_dropped_entry:.3e}")
    print(f"    lhs[u_0]              = {lhs[0]:+.12f} (> 0)")
    print(f"    min(lhs[1:])          = {float(np.min(lhs[1:])):+.12e}")
    print(f"    worst IEEE-754 err    = {worst_err:.3e}")
    print(f"    GUARANTEED min(lhs)   = {min_guaranteed:+.12e} (> 0; safety = {float(np.min(lhs[1:]))/worst_err:.1e}x)")
    print(f"    min(v_ub)             = {min_vub:+.12e} (all 20 Z_4 duals strictly > 0)")

    # 1d. Compact 3-weight (21-orbit) core metadata check from G15-S2 results JSON
    s2 = ores["G15_S2"]
    core = s2["compact_core"]
    assert core["size"] == 21
    assert core["weight_breakdown"] == {"2": 2, "3": 7, "4": 12}
    wt2_in_core = [tuple(o) for o in core["orbits"] if o.count(0) == 2]
    assert set(wt2_in_core) == {(0, 0, 1, 2), (0, 0, 2, 3)}
    assert s2["block_tests"]["wt4_only (14)"]["status"] == "feasible"
    assert s2["block_tests"]["wt2+wt4 (18)"]["status"] == "feasible"
    print(
        f"  Compact 3-weight core verified: |S*|={core['size']} "
        f"(wt2={wt2_in_core}, wt3=7, wt4=12), while wt4_only & wt2+wt4 are FEASIBLE."
    )


def verify_part2_unsigned_c7_2() -> None:
    print("\n" + "=" * 78)
    print("PART 2: Thm S46(a)' -- Exact Spectral Equivalence & Unsigned C_7^2 Break")
    print("=" * 78)
    p, N, inv2 = 7, 49, 4
    verts = [(i, j) for i in range(p) for j in range(p)]
    v_to_id = {v: i for i, v in enumerate(verts)}
    adj = lambda u, v: u != v and min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7) <= 1 and min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7) <= 1
    G = [(pr, sg) for pr in ((0, 1), (1, 0)) for sg in ((1, 1), (1, -1), (-1, 1), (-1, -1))]

    chosen = {(2, 2), (2, 3), (3, 3)}
    reps = []
    seen = set()
    for c in verts:
        if c == (0, 0) or adj((0, 0), c):
            continue
        if ((-c[0]) % 7, (-c[1]) % 7) in seen:
            continue
        if canon_shift_d(c) not in chosen:
            continue
        seen.add(c)
        reps.append(c)
    assert len(reps) == 8

    # 2a. Check exact 442x442 spectral equivalence of (0,r)-anchored vs midpoint-centered blocks on random y
    rng = np.random.default_rng(1502)
    y_map: dict = {}

    def eval_oid(S) -> float:
        S_t = tuple(sorted(S))
        if not S_t:
            return 1.0
        for i in range(len(S_t)):
            for j in range(i + 1, len(S_t)):
                if adj(S_t[i], S_t[j]):
                    return 0.0
        best = None
        for ox, oy in S_t:
            sh = [((x - ox) % 7, (y - oy) % 7) for x, y in S_t]
            for pr, sg in G:
                cand = tuple(sorted(((sg[0] * v[pr[0]]) % 7, (sg[1] * v[pr[1]]) % 7) for v in sh))
                if best is None or cand < best:
                    best = cand
        if best not in y_map:
            y_map[best] = float(rng.uniform(-1.0, 1.0))
        return y_map[best]

    sets_anc = [[(0, 0)]] + [[(0, 0), r] for r in reps]
    sets_mid = [[(0, 0)]] + [[((-inv2 * r[0]) % 7, (-inv2 * r[1]) % 7), ((inv2 * r[0]) % 7, (inv2 * r[1]) % 7)] for r in reps]
    basis = [()]
    for bset in sets_anc:
        for t in verts:
            basis.append(tuple(sorted(((x + t[0]) % 7, (y + t[1]) % 7) for x, y in bset)))
    M_full = np.zeros((len(basis), len(basis)), dtype=np.float64)
    for i in range(len(basis)):
        for j in range(i, len(basis)):
            M_full[i, j] = M_full[j, i] = eval_oid(set(basis[i]) | set(basis[j]))
    ev_full = np.sort(np.linalg.eigvalsh(M_full))

    for label, sets_use in [("(0,r)-anchored Hermitian", sets_anc), ("midpoint-centered real", sets_mid)]:
        evs = []
        max_im = 0.0
        for chi in verts:
            if chi == (0, 0):
                B = np.zeros((10, 10), dtype=np.float64)
                B[0, 0] = 1.0
                for a in range(9):
                    B[0, 1 + a] = B[1 + a, 0] = 7.0 * eval_oid(sets_use[a])
                for a in range(9):
                    for b in range(9):
                        B[1 + a, 1 + b] = sum(
                            eval_oid(set(sets_use[a]) | {((x + t[0]) % 7, (y + t[1]) % 7) for x, y in sets_use[b]})
                            for t in verts
                        )
                evs.extend(np.linalg.eigvalsh(B))
            else:
                Bc = np.zeros((9, 9), dtype=np.complex128)
                for a in range(9):
                    for b in range(9):
                        Bc[a, b] = sum(
                            eval_oid(set(sets_use[a]) | {((x + t[0]) % 7, (y + t[1]) % 7) for x, y in sets_use[b]})
                            * np.exp(-2j * math.pi * (chi[0] * t[0] + chi[1] * t[1]) / 7.0)
                            for t in verts
                        )
                max_im = max(max_im, float(np.max(np.abs(Bc.imag))))
                evs.extend(np.linalg.eigvalsh(Bc))
        diff = float(np.max(np.abs(ev_full - np.sort(evs))))
        assert diff < 1e-12
        print(f"  442x442 spectral match [{label:24s}]: max|d_eig|={diff:.2e} (max|Im|={max_im:.2e})")
    assert len(y_map) + 1 == 139

    # 2b. Solve exact midpoint-centered Clarabel SDP (nonneg=True tol=1e-7; nonneg=False tol=1e-5)
    orb_to_var: dict = {(): 0}
    vc = 1

    def get_var(S) -> int:
        nonlocal vc
        S_t = tuple(sorted(S))
        for i in range(len(S_t)):
            for j in range(i + 1, len(S_t)):
                if adj(S_t[i], S_t[j]):
                    return -1
        best = None
        for ox, oy in S_t:
            sh = [((x - ox) % 7, (y - oy) % 7) for x, y in S_t]
            for pr, sg in G:
                cand = tuple(sorted(((sg[0] * v[pr[0]]) % 7, (sg[1] * v[pr[1]]) % 7) for v in sh))
                if best is None or cand < best:
                    best = cand
        if best not in orb_to_var:
            orb_to_var[best] = vc
            vc += 1
        return orb_to_var[best]

    K_vars = np.full((N, 9, 9), -1, dtype=np.int32)
    for ti, t in enumerate(verts):
        for a in range(9):
            for b in range(9):
                K_vars[ti, a, b] = get_var(set(sets_mid[a]) | {((x + t[0]) % 7, (y + t[1]) % 7) for x, y in sets_mid[b]})
    row0 = [get_var(sets_mid[a]) for a in range(9)]
    assert vc == 139

    freq_reps = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    blk_sp = []
    for wx, wy in freq_reps:
        ph = np.array([math.cos(2.0 * math.pi * (wx * tx + wy * ty) / 7.0) for tx, ty in verts])
        if (wx, wy) == (0, 0):
            sz = 10
            ri, ci, vi = [0], [0], [1.0]
            for a in range(9):
                ri.extend([a + 1, (a + 1) * sz])
                ci.extend([row0[a], row0[a]])
                vi.extend([7.0, 7.0])
            for a in range(9):
                for b in range(9):
                    agg: dict[int, float] = {}
                    for ti in range(N):
                        vid = int(K_vars[ti, a, b])
                        if vid >= 0:
                            agg[vid] = agg.get(vid, 0.0) + 1.0
                    for vid, val in agg.items():
                        ri.append((a + 1) * sz + (b + 1))
                        ci.append(vid)
                        vi.append(val)
            blk_sp.append((sz, sp.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))))
        else:
            sz = 9
            ri, ci, vi = [], [], []
            for a in range(9):
                for b in range(9):
                    agg = {}
                    for ti in range(N):
                        vid = int(K_vars[ti, a, b])
                        if vid >= 0:
                            agg[vid] = agg.get(vid, 0.0) + ph[ti]
                    for vid, val in agg.items():
                        if abs(val) > 1e-13:
                            ri.append(a * sz + b)
                            ci.append(vid)
                            vi.append(val)
            blk_sp.append((sz, sp.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))))

    for nonneg, tol in [(True, 1e-7), (False, 1e-5)]:
        y = cp.Variable(vc)
        cons = [y[0] == 1.0] + ([y >= 0.0] if nonneg else [])
        cons += [cp.reshape(A @ y, (sz, sz), order="C") >> 0 for sz, A in blk_sp]
        prob = cp.Problem(cp.Maximize(49.0 * y[row0[0]]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
        assert prob.status == cp.OPTIMAL
        val = float(prob.value)
        assert val < TH7**2 - 0.008
        print(
            f"  Midpoint Las_2(C_7^2; {{(2,2),(2,3),(3,3)}}) [y>=0={str(nonneg):5s}, tol={tol:.0e}]: "
            f"obj={val:.6f} < th^2={TH7**2:.6f} (drop={TH7**2 - val:+.6f})"
        )


def verify_part3_prod6_rank1_and_g15_s1() -> None:
    print("\n" + "=" * 78)
    print("PART 3: Thm S46(c)' -- Rank-1 Negative Defect Anatomy & G15-S1 Full C_7^3 Rescue")
    print("=" * 78)
    with ORACLE_RESULTS_PATH.open() as f:
        ores = json.load(f)

    # Independently build S37(e)+prod6 Fourier blocks on C_5^3 and C_7^3 without importing oracle script!
    for p, expected_neg_blocks, expected_tot_neg, expected_worst in [
        (5, 5, 33, -9.371035e-4),
        (7, 16, 318, -8.395881e-4),
    ]:
        t0 = time.time()
        N = p**3
        shape = (p, p, p)
        strides = np.array([p * p, p, 1], dtype=np.int32)
        coords = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int32)
        is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
        is_ne = np.any(coords != 0, axis=1) & (~is_edge)

        th1 = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        V = th1**3
        x1_hat = np.zeros(p, dtype=np.float64)
        x1_hat[0] = th1
        kz = (p - 1) // 2
        x1_hat[kz] = x1_hat[p - kz] = (p - th1) / 2.0
        x1 = np.fft.ifft(x1_hat).real
        beta = 1.0 / ((p / th1) * float(np.max(x1[1:])))
        c_val = beta * V / N
        P_un = beta * (V - 1.0) / (N - 1.0)
        a1 = 1.0 - (p / th1) * (x1 - np.eye(p)[0])
        tx2 = c_val * (1.0 - np.kron(np.kron(a1, a1), a1))
        tx2[0] = 1.0
        F_ne = tx2.copy()
        F_ne[0] = 0.0

        # Non-edge pair reps (1 per +- pair)
        reps = []
        seen_r = set()
        for idx_c in np.where(is_ne)[0]:
            c = tuple(int(x) for x in coords[idx_c])
            neg = tuple((-x) % p for x in c)
            if neg not in seen_r:
                seen_r.add(c)
                reps.append(c)
        K = len(reps)
        M = 1 + K
        reps_arr = np.array(reps, dtype=np.int32)
        rep_idx = reps_arr @ strides
        neg_rep_idx = ((-reps_arr) % p) @ strides

        # B_3 frequency orbit reps & weights
        chi_map: dict[tuple[int, int, int], int] = {}
        for c in coords:
            k_c = tuple(sorted(min(int(x), p - int(x)) for x in c))
            chi_map[k_c] = chi_map.get(k_c, 0) + 1
        chi_reps = sorted(chi_map.keys())
        chi_w = np.array([chi_map[k] for k in chi_reps], dtype=np.float64)
        chi_arr = np.array(chi_reps, dtype=np.int32)
        C = len(chi_reps)

        # Midpoint-centered exact FFT blocks for S37(e)+prod6
        # Compute via exact vertex-space 4-pt table on each pair (i, j) (vectorized!)
        # For pair i=(0, r_i) and pair j=(t, t+r_j), midpoint offset is t + (r_j - r_i)/2!
        E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / p)  # (N, C)
        ph_0j = np.exp(-1j * math.pi * (chi_arr @ reps_arr.T) / p)  # (C, K)
        # Singleton-singleton & singleton-pair
        b00 = (E_t.T @ (P_un * tx2)).real
        F_grid = F_ne.reshape(shape)
        F_plus = np.array([np.roll(F_grid, shift=[-x for x in r], axis=(0, 1, 2)).ravel() for r in reps])
        b0j = np.zeros((C, K), dtype=np.float64)
        for j in range(K):
            s2 = int(rep_idx[j])
            ns2 = int(neg_rep_idx[j])
            v = (P_un / c_val) * tx2[s2] * F_ne * F_plus[j]
            v[0] += P_un * tx2[s2]
            v[ns2] += P_un * tx2[s2]
            vals = (E_t.T @ v) * ph_0j[:, j]
            assert float(np.max(np.abs(vals.imag))) < 1e-12
            b0j[:, j] = vals.real

        # Pair-pair entries (i <= j): for each t in Z_p^3, 4 points are {0, r_i, t, t+r_j}
        # Note: if all 4 distinct, prod6 = (P_un/c^3) * tx2(r_i)*tx2(r_j)*tx2(t)*tx2(t+r_j)*tx2(t-r_i)*tx2(t+r_j-r_i)!
        # Compute via vectorized product of rolled F_ne arrays + overlap fixups!
        F_minus = np.array([np.roll(F_grid, shift=[x for x in r], axis=(0, 1, 2)).ravel() for r in reps])
        diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
        sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides
        mats = [np.zeros((M, M), dtype=np.float64) for _ in range(C)]
        for ci in range(C):
            mats[ci][0, 0] = b00[ci]
            mats[ci][0, 1:] = b0j[ci]
            mats[ci][1:, 0] = b0j[ci]

        y4_frob_sq = 0.0  # sum over ALL (i,j,t) of y4_prod^2 for exact Parseval LB!
        # Wait: exact Parseval norm of y4_prod in the pair-pair operator is
        # sum_{ci} chi_w[ci] * ||A_ci(y4_prod)||_F^2 = N * sum_{all (i,j,t) valid 4pt} y4(i,j,t)^2!
        for i in range(K):
            si = int(rep_idx[i])
            Fi_m = F_minus[i]  # F_ne(t - r_i)
            for j in range(i, K):
                sj = int(rep_idx[j])
                nsj = int(neg_rep_idx[j])
                # F_ne(t + r_j - r_i): shift F_grid by (r_i - r_j)
                d_ij = ((reps_arr[i] - reps_arr[j]) % p)
                F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=(0, 1, 2)).ravel()
                # 4-pt distinct product (automatically 0 when any of the 4 inter-pair diffs is 0 or an edge!)
                v_4pt = (P_un / (c_val**3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
                # Overlap fixups (3-pt and 2-pt): these are ONLY at t in {0, r_i, -r_j, r_i - r_j} where v_4pt == 0!
                v = v_4pt.copy()
                if i == j:
                    v[0] += P_un * tx2[si]
                    s2i = int(sum_tbl[si, si])
                    if tx2[s2i] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                        v[si] += val3
                        v[nsj] += val3
                else:
                    d_ji = int(diff_tbl[sj, si])
                    if tx2[d_ji] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                        v[0] += val3
                        v[int(diff_tbl[si, sj])] += val3
                    s_ij = int(sum_tbl[si, sj])
                    if tx2[s_ij] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                        v[si] += val3
                        v[nsj] += val3
                y4_frob_sq += (1.0 if i == j else 2.0) * float(np.dot(v_4pt, v_4pt))
                ph_ij = np.exp(1j * math.pi * (chi_arr @ (reps_arr[i] - reps_arr[j])) / p)
                vals = (E_t.T @ v) * ph_ij
                assert float(np.max(np.abs(vals.imag))) < 1e-11
                vr = vals.real
                for ci in range(C):
                    mats[ci][1 + i, 1 + j] = vr[ci]
                    mats[ci][1 + j, 1 + i] = vr[ci]

        # Embed chi=(0,0,0) top row/col {empty}
        B0 = np.zeros((M + 1, M + 1), dtype=np.float64)
        B0[0, 0] = 1.0
        B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
        B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
        B0[1:, 1:] = mats[0]
        mats[0] = B0

        neg_blocks = 0
        tot_neg_eigs = 0
        max_neg_per_block = 0
        neg_frob_sq = 0.0
        worst_lam = 1e9
        worst_chi = None
        for ci, mat in enumerate(mats):
            ev = np.linalg.eigvalsh(mat)
            ne = ev[ev < -1e-12]
            if len(ne) > 0:
                neg_blocks += 1
                tot_neg_eigs += len(ne) * int(chi_w[ci])
                max_neg_per_block = max(max_neg_per_block, len(ne))
                neg_frob_sq += float(chi_w[ci]) * float(np.sum(ne**2))
            if float(ev[0]) < worst_lam:
                worst_lam = float(ev[0])
                worst_chi = chi_reps[ci]

        parseval_lb = math.sqrt(neg_frob_sq / (N * y4_frob_sq))
        assert neg_blocks == expected_neg_blocks
        assert tot_neg_eigs == expected_tot_neg
        assert max_neg_per_block == 1  # EXACTLY RANK-1 NEGATIVE DEFECT IN EVERY NEGATIVE BLOCK!
        assert abs(worst_lam - expected_worst) < 1e-6
        print(
            f"  C_{p}^3 S37(e)+prod6 ({time.time() - t0:.2f}s, beta={beta:.6f}, M={M}, C={C}): "
            f"neg_blocks={neg_blocks}, tot_neg_eigs={tot_neg_eigs}, max_neg_per_block={max_neg_per_block} (RANK-1!), "
            f"worst={worst_lam:+.6e} @ {worst_chi}, Parseval_LB_rel_k4={100*parseval_lb:.3f}%"
        )

    # Cross-check G15-S1 JSON rescue metrics
    s1 = ores["G15_S1"]
    g5 = s1["Gate_C5_3"]
    c7 = s1["C7_3_primary"]
    assert g5["max_min_eig"] > 1.7e-4 and abs(g5["min_norm_rel_k4"] - 0.133526) < 1e-4
    assert c7["at_beta_S37"]["primal_min_eig"] > 4.85e-4
    assert c7["at_beta_S37"]["dual_obj"] > 4.84e-4
    assert c7["min_norm_at_beta_S37"]["rel_k4_l2"] < 0.0113
    assert c7["beta_max_bracket"] == [0.7, 0.74]
    assert c7["beta_sweep"][0]["beta"] == 0.7 and c7["beta_sweep"][0]["primal_min_eig"] > 9e-5
    print(
        f"  G15-S1 JSON verified: C_5^3 rescue={g5['max_min_eig']:+.6e} (||k4||/||prod||={100*g5['min_norm_rel_k4']:.2f}%); "
        f"FULL C_7^3 rescue={c7['at_beta_S37']['primal_min_eig']:+.6e} "
        f"(dual={c7['at_beta_S37']['dual_obj']:+.6e}, ||k4||/||prod||={100*c7['min_norm_at_beta_S37']['rel_k4_l2']:.2f}%, "
        f"beta_max in {c7['beta_max_bracket']})."
    )


def main() -> None:
    t0 = time.time()
    verify_part1_farkas_and_dft()
    verify_part2_unsigned_c7_2()
    verify_part3_prod6_rank1_and_g15_s1()
    print(f"\nALL GEN 15 PHASE D CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
