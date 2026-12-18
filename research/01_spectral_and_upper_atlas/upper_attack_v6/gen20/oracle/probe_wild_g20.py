#!/usr/bin/env python3
r"""
Generation 20 Oracle Verification & Frontier Probe — Track Wild (`@oracle-coder`)

Independently executes and extends both targets from `gen20/wild/gen20_wild_report.md` §4 (`#323`):
  - W20-P1(a): High-length cyclotomic Galois-orbit integer sum census Sigma(L) = B_n(w)+B_n(2w)+B_n(3w)
    (pos/neg/zero line counts, min/max lines, exact 3^n + 2*sum(Sigma) == 7^r check!) and exact
    dominant shells at ALL THREE C_7 cyclotomic roots beta in {1, alpha_2, alpha_3} across
    EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nblk, EF(12,5)_nblk, plus active-free AF12_nt392 & AF12_minEc!
  - W20-P1(b): Exact weight-stratified primal Krawtchouk resonance (`Thm W28.1(c)`) on EF(7,3)
    (|U|=2,401) and EF(8,4) (|U|=2,401), testing whether Delta_conc > 0 forces resonance onto
    low-weight codewords d(U_n) or bulk primal Hamming weights!
  - W20-P2: Exact n-D FFT spectral-measure mu_I(w) & tri-root audit on optimal nonlinear independent
    sets S_2(10) in C_7^2, S_3(33) in C_7^3, S_4(108) in C_7^4, S_5(367) in C_7^5 (plus linear
    S_5_lin(343) calibration!): verifies exact nonlinear PSCP (<1e-12), exact tri-root polynomial
    identities beta in {1, alpha_2, alpha_3} (<1e-12), Galois asymmetry max|mu(w)-mu(2w)|/mu(0)
    & L1 asymmetry, dominant shells for beta in {1, alpha_2, alpha_3}, and exact p_0=0 spectral mass!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_wild_g20.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Any, Dict, List, Tuple

import numpy as np

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_wild_g20_results.json"
WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

L7 = math.log(7.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R_W7 = 1.0 - math.log(TH7, 7.0)
SEC7 = 1.0 / math.cos(math.pi / 7.0)
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
B_LUT = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
ALPHA1 = 1.0 / (-2.0 * float(COS7[3]))
ALPHA2 = 1.0 / (-2.0 * float(COS7[2]))
ALPHA3 = 1.0 / (-2.0 * float(COS7[1]))


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    m, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if M[i, c] != 0:
                piv = i; break
        if piv == -1: continue
        if piv != r: M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c); r += 1
        if r == m: break
    return M, pivs


def count_edges_rref(H: np.ndarray) -> int:
    r, n = H.shape
    M, pivs = rref_mod7(H)
    if len(pivs) < r: return 10 ** 9
    free = [c for c in range(n) if c not in pivs]
    B = M[:r, free]
    grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
    xp = (-(grid @ B.T)) % 7
    valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
    valid[0] = False
    return int(np.sum(valid))


def is_matroid_connected(G: np.ndarray) -> bool:
    k, n = G.shape
    M, pivs = rref_mod7(G)
    if len(pivs) < k: return False
    free = [c for c in range(n) if c not in pivs]
    B = M[:k, free]
    if np.any(np.all(B == 0, axis=0)) or np.any(np.all(B == 0, axis=1)): return False
    vis_r, vis_c = [False] * k, [False] * len(free)
    q_r = [0]; vis_r[0] = True
    while q_r:
        r = q_r.pop()
        for ci in range(len(free)):
            if B[r, ci] != 0 and not vis_c[ci]:
                vis_c[ci] = True
                for r2 in range(k):
                    if B[r2, ci] != 0 and not vis_r[r2]:
                        vis_r[r2] = True; q_r.append(r2)
    return all(vis_r) and all(vis_c)


def find_ef_code(n: int, r: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    for _ in range(30):
        H = np.zeros((r, n), dtype=np.int64)
        H[:, :r] = np.eye(r, dtype=np.int64)
        H[:, r:] = rng.integers(0, 7, size=(r, n - r))
        cur_e = count_edges_rref(H)
        if cur_e == 0 and is_matroid_connected(H): return H
        for _ in range(250):
            ri = int(rng.integers(0, r)); ci = int(rng.integers(r, n))
            ov = int(H[ri, ci]); H[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
            ne = count_edges_rref(H)
            if ne <= cur_e or (ne - cur_e <= 6 and rng.random() < 0.08):
                cur_e = ne
                if cur_e == 0 and is_matroid_connected(H): return H
            else:
                H[ri, ci] = ov
    if n == 10 and r == 4:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H = np.zeros((4, 10), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H52
        H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    if n == 12 and r == 5:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H73 = find_ef_code(7, 3, seed=18073)
        H = np.zeros((5, 12), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H73
        H[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    raise RuntimeError(f"Could not find EF({n},{r})")


def nullspace_gen(H: np.ndarray) -> np.ndarray:
    """Return (n-r, n) generator matrix G_U for U = ker(H) mod 7."""
    r, n = H.shape
    M, pivs = rref_mod7(H)
    assert len(pivs) == r
    free = [c for c in range(n) if c not in pivs]
    k = n - r
    G = np.zeros((k, n), dtype=np.int64)
    for row_i, fc in enumerate(free):
        G[row_i, fc] = 1
        for pi_idx, pc in enumerate(pivs):
            G[row_i, pc] = (-M[pi_idx, fc]) % 7
    assert np.all((G @ H.T) % 7 == 0)
    return G


# ==============================================================================
# PART 1: W20-P1 — Cyclotomic Galois-Orbit Census & Primal Krawtchouk Resonance
# ==============================================================================

def run_w20_p1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W20-P1(a)] High-Length Cyclotomic Galois-Orbit Census & Tri-Root Shells ===")
    H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H73 = find_ef_code(7, 3, seed=18073)
    H84 = find_ef_code(8, 4, seed=18084)
    H104 = find_ef_code(10, 4, seed=18104)
    H125 = find_ef_code(12, 5, seed=18125)
    AF12_nt392 = np.array([
        [4, 2, 2, 4, 5, 6, 5, 1, 5, 1, 0, 5],
        [4, 3, 5, 3, 6, 6, 5, 1, 0, 5, 4, 3],
        [5, 1, 2, 1, 1, 0, 3, 3, 6, 6, 2, 0],
        [2, 3, 5, 5, 1, 2, 2, 4, 6, 1, 2, 5],
    ], dtype=np.int64)
    AF12_minEc = np.array([
        [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
        [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
        [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
        [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
    ], dtype=np.int64)

    codes = [
        ("EF(5,2)", H52, True),
        ("EF(7,3)", H73, True),
        ("EF(8,4)", H84, True),
        ("EF(10,4)_nblk", H104, True),
        ("EF(12,5)_nblk", H125, True),
        ("AF12_nt392", AF12_nt392, False),
        ("AF12_minEc", AF12_minEc, False),
    ]

    luts_beta = {
        "b=1": B_LUT,
        "b=a2": np.array([0.0 if x in (2, 5) else 1.0 + 2.0 * ALPHA2 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)]),
        "b=a3": np.array([0.0 if x in (1, 6) else 1.0 + 2.0 * ALPHA3 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)]),
    }

    census = []
    for name, H, is_ef in codes:
        r, n = H.shape
        n_edges = count_edges_rref(H)
        if is_ef:
            assert n_edges == 0
        coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        W = (coeffs @ H) % 7
        W_nz = W[1:]  # exclude 0!

        # Fast vectorized projective line representatives: pick nonzero w whose first nonzero coeff == 1!
        # Wait: even cleaner: first nonzero coeff in {1} selects EXACTLY 1 representative per F_7^x-line!
        first_nz_idx = np.argmax(W_nz != 0, axis=1)
        first_nz_val = W_nz[np.arange(len(W_nz)), first_nz_idx]
        L_reps = W_nz[first_nz_val == 1]
        n_lines = len(L_reps)
        assert n_lines == (7 ** r - 1) // 6

        b1 = np.prod(B_LUT[L_reps], axis=1)
        b2 = np.prod(B_LUT[(2 * L_reps) % 7], axis=1)
        b3 = np.prod(B_LUT[(3 * L_reps) % 7], axis=1)
        sig_f = b1 + b2 + b3
        sig_i = np.rint(sig_f).astype(np.int64)
        max_int_err = float(np.max(np.abs(sig_f - sig_i)))
        assert max_int_err < 1e-6 * max(1.0, float(np.max(np.abs(sig_f)))), f"Sigma(L) not integer on {name}: {max_int_err}"

        n_neg = int(np.sum(sig_i < 0))
        n_pos = int(np.sum(sig_i > 0))
        n_zero = int(np.sum(sig_i == 0))
        sum_sig = int(np.sum(sig_i))
        lhs_tot = (3 ** n) + 2 * sum_sig
        if is_ef:
            assert lhs_tot == 7 ** r, f"EF sum mismatch on {name}: {lhs_tot} != {7**r}"

        # Dominant negative/canceling shells at ALL THREE roots beta in {1, alpha_2, alpha_3}!
        n0_a = np.sum(W_nz == 0, axis=1)
        n1_a = np.sum((W_nz == 1) | (W_nz == 6), axis=1)
        n2_a = np.sum((W_nz == 2) | (W_nz == 5), axis=1)
        n3_a = np.sum((W_nz == 3) | (W_nz == 4), axis=1)
        dom_shells = {}
        for btag, blut in luts_beta.items():
            vals = np.prod(blut[W_nz], axis=1)
            tot_val = float(blut[0] ** n + np.sum(vals))
            if is_ef:
                assert abs(tot_val - (7 ** r)) < 1e-5 * max(1.0, abs(blut[0] ** n))
            # Dominant negative shell by total |val| for b=1,a2; for b=a3 (b_0 = 1+2*a3 = -0.6039 < 0!),
            # check dominant cancelling sign opposite to b_0^n (or simply largest total |val| shell on the projected face!)
            nz_m = np.abs(vals) > 1e-12
            if btag in ("b=1", "b=a2"):
                canc_m = vals < -1e-12
            else:
                # For b=a3: b_0 = 1 + 2*a3 = -0.6039; b_0^n is tiny, while p1=0 face has b_2=+2.00, b_3=+2.445 > 0, b_0=-0.6039 < 0!
                # Dominant positive vs negative mass on p1=0 face!
                canc_m = nz_m
            idxs = np.where(canc_m)[0]
            by_t: Dict[Tuple[int, int, int, int], float] = {}
            by_cnt: Dict[Tuple[int, int, int, int], int] = {}
            for ix in idxs:
                key = (int(n0_a[ix]), int(n1_a[ix]), int(n2_a[ix]), int(n3_a[ix]))
                by_t[key] = by_t.get(key, 0.0) + abs(float(vals[ix]))
                by_cnt[key] = by_cnt.get(key, 0) + 1
            if not by_t:
                dom_shells[btag] = {"dom_qc": None, "count": 0, "share": 0.0, "sum_abs_dom": 0.0}
            else:
                dom_k = max(by_t, key=by_t.get)
                dom_share = by_t[dom_k] / max(1e-30, sum(by_t.values()))
                dom_shells[btag] = {
                    "dom_qc": list(dom_k), "count": by_cnt[dom_k],
                    "share": round(dom_share, 4), "sum_abs_dom": round(by_t[dom_k], 2),
                }

        rec = {
            "name": name, "n": n, "r": r, "is_ef": is_ef, "n_edges": n_edges,
            "n_lines": n_lines, "neg_lines": n_neg, "pos_lines": n_pos, "zero_lines": n_zero,
            "neg_pct": round(100.0 * n_neg / n_lines, 2),
            "min_Sigma": int(np.min(sig_i)), "max_Sigma": int(np.max(sig_i)),
            "sum_Sigma": sum_sig, "lhs_3n_plus_2sum": lhs_tot, "target_7r": int(7 ** r),
            "dom_shells": dom_shells,
        }
        census.append(rec)
        print(f"  [{name:13s} ({n:2d},{r}) |E|={n_edges:3d}] lines={n_lines:4d} (neg={n_neg:4d} [{rec['neg_pct']:5.1f}%], pos={n_pos:4d}, 0={n_zero:2d}) "
              f"Sig in [{rec['min_Sigma']},{rec['max_Sigma']}] | "
              f"dom(1)={dom_shells['b=1']['dom_qc']}, dom(a2)={dom_shells['b=a2']['dom_qc']}, dom(a3)={dom_shells['b=a3']['dom_qc']}")

    # (b) Exact Weight-Stratified Primal Krawtchouk Resonance on EF(7,3) & EF(8,4) (|U| = 2,401 each!)
    print("\n=== [W20-P1(b)] Weight-Stratified Primal Krawtchouk Resonance (Thm W28.1(c)) on EF(7,3) & EF(8,4) ===")
    kraw_rows = []
    for name, H in [("EF(7,3)", H73), ("EF(8,4)", H84)]:
        r, n = H.shape
        k_u = n - r
        assert k_u == 4  # |U| = 7^4 = 2,401!
        G_U = nullspace_gen(H)
        c_u = np.array(list(itertools.product(range(7), repeat=k_u)), dtype=np.int64)
        U = (c_u @ G_U) % 7
        U_nz = U[1:]  # 2,400 nonzero primal codewords
        # Verify min distinct nonzero magnitudes >= 2 across ALL 2,400 nonzero codewords of U!
        m1 = np.any((U_nz == 1) | (U_nz == 6), axis=1).astype(int)
        m2 = np.any((U_nz == 2) | (U_nz == 5), axis=1).astype(int)
        m3 = np.any((U_nz == 3) | (U_nz == 4), axis=1).astype(int)
        min_mags = int(np.min(m1 + m2 + m3))
        assert min_mags >= 2

        # Dominant odd-n3 box type q* of W_r
        c_w = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        W = (c_w @ H) % 7
        Bn = np.prod(B_LUT[W], axis=1)
        odd_i = np.where(Bn < -1e-12)[0]
        by_t_c: Dict[Tuple[int, int, int, int], List[int]] = {}
        for ix in odd_i:
            w = W[ix]
            key = (int(np.sum(w == 0)), int(np.sum((w == 1) | (w == 6))),
                   int(np.sum((w == 2) | (w == 5))), int(np.sum((w == 3) | (w == 4))))
            by_t_c.setdefault(key, []).append(int(ix))
        dom_qc, dom_idxs = max(by_t_c.items(), key=lambda kv: float(np.sum(np.abs(Bn[kv[1]]))))
        n0, n1, n2, n3 = dom_qc
        # Enumerate exact type class T_n(q*)!
        # Generate all positions of 0, +-1, +-2, +-3 + signs!
        Tq_list = []
        idx_all = list(range(n))
        for pos0 in itertools.combinations(idx_all, n0):
            rem1 = [x for x in idx_all if x not in pos0]
            for pos1 in itertools.combinations(rem1, n1):
                rem2 = [x for x in rem1 if x not in pos1]
                for pos2 in itertools.combinations(rem2, n2):
                    pos3 = [x for x in rem2 if x not in pos2]
                    # Fill signs for pos1 (1,6), pos2 (2,5), pos3 (3,4)
                    for s1 in itertools.product((1, 6), repeat=n1):
                        for s2 in itertools.product((2, 5), repeat=n2):
                            for s3 in itertools.product((3, 4), repeat=n3):
                                v = [0] * n
                                for p_i, val in zip(pos1, s1): v[p_i] = val
                                for p_i, val in zip(pos2, s2): v[p_i] = val
                                for p_i, val in zip(pos3, s3): v[p_i] = val
                                Tq_list.append(v)
        Tq = np.array(Tq_list, dtype=np.int8)
        sz_Tq = len(Tq)
        # Exact Krawtchouk value K(x) = (1/|Tq|) sum_{w in Tq} cos(2pi x.w / 7) for every x in U_nz!
        # Compute in chunks to keep RAM tiny
        kraw_x = np.empty(len(U_nz), dtype=np.float64)
        U8 = U_nz.astype(np.int8)
        for s0 in range(0, len(U8), 200):
            s1 = min(len(U8), s0 + 200)
            dots = (U8[s0:s1].astype(np.int16) @ Tq.T.astype(np.int16)) % 7
            kraw_x[s0:s1] = np.mean(np.cos(2.0 * math.pi * dots / 7.0), axis=1)

        tot_kraw = float(np.sum(kraw_x))
        rhs_exact = (float(7 ** n) / float(7 ** r)) * (float(len(dom_idxs)) / float(sz_Tq)) - 1.0
        err_kraw = abs(tot_kraw - rhs_exact)
        assert err_kraw < 1e-10, f"Krawtchouk mismatch on {name}: {err_kraw}"

        # Stratify by primal Hamming weight w = wt_H(x)!
        wts_u = np.sum(U_nz != 0, axis=1)
        d_min_U = int(np.min(wts_u))
        strat = {}
        for wt in range(d_min_U, n + 1):
            m_w = wts_u == wt
            cnt_w = int(np.sum(m_w))
            if cnt_w == 0: continue
            s_w = float(np.sum(kraw_x[m_w]))
            strat[str(wt)] = {
                "count_U": cnt_w,
                "sum_kraw": round(s_w, 5),
                "share_of_total": round(s_w / tot_kraw, 4) if abs(tot_kraw) > 1e-12 else 0.0,
                "mean_per_cw": round(s_w / cnt_w, 6),
                "max_abs_cw": round(float(np.max(np.abs(kraw_x[m_w]))), 5),
            }
        rec_k = {
            "name": name, "n": n, "r": r, "U_size": int(7 ** k_u),
            "d_min_U": d_min_U, "min_distinct_mags_U": min_mags,
            "dom_qc": list(dom_qc), "Wq_size": len(dom_idxs), "Tq_size": sz_Tq,
            "total_kraw_resonance": round(tot_kraw, 6), "identity_err": err_kraw,
            "by_primal_weight": strat,
        }
        kraw_rows.append(rec_k)
        s_str = " | ".join(f"w={wt}({v['count_U']}): {v['sum_kraw']:+.3f} ({100*v['share_of_total']:+.1f}%)" for wt, v in strat.items())
        print(f"  [{name} qc={list(dom_qc)} |Tq|={sz_Tq:,} d_U={d_min_U} tot={tot_kraw:+.4f} err={err_kraw:.1e}]: {s_str}")

    return {"galois_orbit_census": census, "primal_krawtchouk_resonance": kraw_rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


# ==============================================================================
# PART 2: W20-P2 — Exact Nonlinear S_10, S_33, S_108, S_367 FFT Spectral-Measure Audit
# ==============================================================================

def run_w20_p2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W20-P2] Exact Nonlinear S_10, S_33, S_108, S_367 (+ Linear S_5_lin) FFT Spectral-Measure & Tri-Root Audit ===")
    z = np.load(WITNESS_NPZ)
    witnesses = [
        ("S2_10 (n=2, NL)", z["S2"].astype(np.int64), False),
        ("S3_33 (n=3, NL)", z["S3"].astype(np.int64), False),
        ("S4_108 (n=4, NL)", z["S4"].astype(np.int64), False),
        ("S5_367 (n=5, NL)", z["S5"].astype(np.int64), False),
        ("S5_343 (n=5, LIN)", z["S5_lin"].astype(np.int64), True),
    ]

    luts_beta = {
        "b=1": B_LUT,
        "b=a2": np.array([0.0 if x in (2, 5) else 1.0 + 2.0 * ALPHA2 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)]),
        "b=a3": np.array([0.0 if x in (1, 6) else 1.0 + 2.0 * ALPHA3 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)]),
    }

    rows = []
    for name, S, is_lin in witnesses:
        M, n = S.shape
        # Verify exact independence in C_7^n!
        diffs = (S[:, None, :] - S[None, :, :]) % 7
        is_adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        np.fill_diagonal(is_adj, False)
        assert not np.any(is_adj), f"{name} is NOT an independent set!"

        # Build indicator tensor on (7,)*n and compute exact spectral probability measure mu_I(w) = |hat 1_I(w)|^2 / (7^n * |I|)!
        ind = np.zeros((7,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        mu = (np.abs(F) ** 2) / (float(7 ** n) * float(M))
        mu_flat = mu.ravel()
        assert abs(float(np.sum(mu_flat)) - 1.0) < 1e-12
        mu0 = float(mu_flat[0])
        assert abs(mu0 - float(M) / float(7 ** n)) < 1e-14
        assert float(np.max(mu_flat)) <= mu0 + 1e-14

        # Coordinate array on F_7^n
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        strides = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)

        # 1. Verify exact nonlinear PSCP identity sum_w mu(w) g_{F, x0, s}(w) == 1 across random (F, x0, s)!
        rng = np.random.default_rng(2000 + n)
        max_pscp_err = 0.0
        for s_val in (-1.0, -0.4, 0.5, SEC7):
            x0 = rng.integers(0, 7, size=n)
            F_mask = rng.random(n) < 0.4
            g_tot = np.ones(len(coords), dtype=np.float64)
            for j in range(n):
                if F_mask[j]:
                    g_tot *= np.maximum(0.0, 1.0 + SEC7 * np.cos(2.0 * math.pi * ((coords[:, j] - x0[j]) % 7) / 7.0))
                else:
                    g_tot *= np.maximum(0.0, 1.0 + s_val * np.cos(2.0 * math.pi * coords[:, j] / 7.0))
            err_p = abs(float(np.dot(mu_flat, g_tot)) - 1.0)
            max_pscp_err = max(max_pscp_err, err_p)
        assert max_pscp_err < 1e-11, f"PSCP failed on {name}: {max_pscp_err}"

        # 2. Galois asymmetry: compare mu(w) vs mu(2w)
        idx_2w = ((2 * coords) % 7) @ strides
        diff_g = np.abs(mu_flat - mu_flat[idx_2w])
        gal_max_over_mu0 = float(np.max(diff_g)) / mu0
        gal_l1 = float(np.sum(diff_g))

        # 3. Exact tri-root identities & dominant spectral shells for beta in {1, alpha_2, alpha_3} + p_0=0 mass!
        n0_a = np.sum(coords == 0, axis=1)
        n1_a = np.sum((coords == 1) | (coords == 6), axis=1)
        n2_a = np.sum((coords == 2) | (coords == 5), axis=1)
        n3_a = np.sum((coords == 3) | (coords == 4), axis=1)
        p0_zero_mask = n0_a == 0
        p0_zero_mu_mass = float(np.sum(mu_flat[p0_zero_mask]))

        tri_info = {}
        max_tri_err = 0.0
        for btag, blut in luts_beta.items():
            bvals = np.prod(blut[coords], axis=1)
            poly_sum = float(np.dot(mu_flat, bvals))
            err_b = abs(poly_sum - 1.0)
            max_tri_err = max(max_tri_err, err_b)
            assert err_b < 1e-10, f"Tri-root {btag} failed on {name}: {err_b}"

            # Weighted spectral contributions w_i = mu_I(w) * B_n^{(beta)}(w) on nonzero w!
            contrib = mu_flat[1:] * bvals[1:]
            if btag in ("b=1", "b=a2"):
                mask_s = contrib < -1e-14
            else:
                mask_s = np.abs(contrib) > 1e-14
            idxs = np.where(mask_s)[0] + 1
            by_t: Dict[Tuple[int, int, int, int], float] = {}
            for ix in idxs:
                key = (int(n0_a[ix]), int(n1_a[ix]), int(n2_a[ix]), int(n3_a[ix]))
                by_t[key] = by_t.get(key, 0.0) + abs(float(mu_flat[ix] * bvals[ix]))
            dom_k = max(by_t, key=by_t.get)
            tot_m = sum(by_t.values())
            p0z_share = sum(v for k_t, v in by_t.items() if k_t[0] == 0) / max(1e-30, tot_m)
            tri_info[btag] = {
                "dom_qc": list(dom_k),
                "dom_share": round(by_t[dom_k] / max(1e-30, tot_m), 4),
                "p0_zero_mass_share": round(p0z_share, 4),
            }

        # Effective support count (1 / sum mu^2) and count of modes > 0.01 * mu0
        n_active_modes = int(np.sum(mu_flat > 1e-3 * mu0))
        rec = {
            "name": name, "n": n, "size_I": M, "root": round(M ** (1.0 / n), 6),
            "is_lin": is_lin, "mu0": round(mu0, 6),
            "pscp_max_err": max_pscp_err, "tri_root_max_err": max_tri_err,
            "galois_max_diff_over_mu0": round(gal_max_over_mu0, 5),
            "galois_L1_diff": round(gal_l1, 5),
            "p0_zero_mu_mass": round(p0_zero_mu_mass, 5),
            "n_modes_gt_1e3_mu0": n_active_modes,
            "tri_root_shells": tri_info,
        }
        rows.append(rec)
        print(f"  [{name:17s} root={rec['root']:.5f}] PSCP={max_pscp_err:.1e} Tri={max_tri_err:.1e} | "
              f"Gal max/mu0={gal_max_over_mu0:.4f} L1={gal_l1:.4f} | p0=0 mu={p0_zero_mu_mass:.4f} | "
              f"b=1:{tri_info['b=1']['dom_qc']}({100*tri_info['b=1']['p0_zero_mass_share']:.1f}% p0=0) "
              f"a2:{tri_info['b=a2']['dom_qc']} a3:{tri_info['b=a3']['dom_qc']}")

    return {"witnesses": rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


def main() -> None:
    t0 = time.perf_counter()
    results = {
        "W20_P1": run_w20_p1(),
        "W20_P2": run_w20_p2(),
        "total_elapsed_s": 0.0,
    }
    results["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL W20-P1 & W20-P2 PROBES PASSED in {results['total_elapsed_s']:.2f}s -> {RESULTS_PATH}")


if __name__ == "__main__":
    main()
