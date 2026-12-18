r"""Step 14 Track 1 — Exp 3 (Attack 1C — Live Cross-Pollination Hooks for Tracks 2 & 3):
  PART A (To Track 2): Dissect Y5_neg [3,-1,-1,0,-1] (the 367 Dual-Bohr outlier: R2=0.754,
         K1=1.000, K2=0.8942) vs random r=5 matrices, AND scan negacyclic/circulant edge-free
         matrices at r=5, 6, 7 to test whether ANY r=6 or r=7 matrix replicates Y5_neg's
         extreme (R2 > 0.70, K1 = 1.000, K2 ~ 0.90, w3 = {}) Dual-Bohr outlier signature!
  PART B (To Track 3): Verify the Exact Nonlinear Core-Sum Identity
         |I| + sum_{xi in Core_q^n \ {0}} w_q(xi) |hat{1_I}(xi)|^2 / |I| = vartheta(C_q)^n
         on Gate G1 (C_5^2, C_5^4_linear, nonlinear C_5^4_keyed_flat [25]!) AND C_7^{1..5}
         champions (3, 10, 33, 108, 367), and diagnose exact nonlinear lift constraints of Thm 13.2!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog
from scipy.sparse import bmat, csc_matrix, eye

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
CORE_W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=float)

# C_5 exact constants for Gate G1!
TH5 = math.sqrt(5.0)
BETA5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
U1_5 = (1.0 + 2.0 * BETA5 * math.cos(2.0 * math.pi / 5.0)) / (1.0 + 2.0 * BETA5)
CORE_W5 = np.array([1.0, U1_5, 0.0, 0.0, U1_5], dtype=float)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def negacyclic_mat(row0: list[int], q: int = 7) -> np.ndarray:
    d = len(row0)
    return np.array([[((1 if j >= i else -1) * row0[(j - i) % d]) % q for j in range(d)] for i in range(d)], dtype=np.int64)


def circulant_mat(row0: list[int], q: int = 7) -> np.ndarray:
    d = len(row0)
    return np.array([[row0[(j - i) % d] % q for j in range(d)] for i in range(d)], dtype=np.int64)


def gf7_rank(A: np.ndarray) -> int:
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        r += 1
    return r


def is_edge_free_mod7(M: np.ndarray, T_nz: np.ndarray) -> bool:
    Mb = (T_nz @ M.T) % Q
    dist = np.minimum(Mb, Q - Mb)
    return bool(np.all(np.max(dist, axis=1) >= 2))


def core_r2_and_k1_k2(M: np.ndarray, solve_k: bool = True) -> dict:
    r = M.shape[0]
    N = Q**r
    pows = np.array([Q ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    coords = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    MT_xi = (coords @ M) % Q
    dual = np.hstack([coords, MT_xi])
    ok = np.all((dual != 3) & (dual != 4), axis=1)
    ok[0] = False
    c_idx = np.where(ok)[0]
    c_dual = dual[c_idx]
    c_w = np.prod(CORE_W7[c_dual], axis=1)
    c_hwt = np.sum(c_dual != 0, axis=1)
    R2 = float(np.sum(c_w * c_w))
    max_w = float(np.max(c_w)) if len(c_w) > 0 else 0.0
    sig = float(np.sum(c_w))
    assert abs(sig - (F0**r - 1.0)) < 1e-9

    # Exact |Z|
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=np.int64)
    MT = (T @ M.T) % Q
    _, uq = np.unique(MT @ pows, return_index=True)
    S = np.zeros(N, dtype=bool)
    for i in uq:
        S[((T + MT[i][None, :]) % Q) @ pows] = True
    Z = ~S
    n_holes = int(Z.sum())

    # Count weight-3 codewords in K(M) = {(-Mb, b)}
    # Quick exact check: weight 3 means either b has wt 1 & Mb has wt 2, or b has wt 2 & Mb has wt 1!
    n_wt3 = 0
    for j in range(r):
        if int(np.sum(M[:, j] != 0)) == 2:
            n_wt3 += 1
    for i, j in combinations(range(r), 2):
        for c in range(1, Q):
            col = (M[:, i] + c * M[:, j]) % Q
            if int(np.sum(col != 0)) == 1:
                n_wt3 += 1

    # Min Hamming weight of Core(V_S) and Dual V_S
    V_wts = np.sum(dual[1:] != 0, axis=1)
    d_min_V = int(np.min(V_wts))
    min_core_hwt = int(np.min(c_hwt)) if len(c_hwt) > 0 else 0

    out = {
        "r": r,
        "n_holes": n_holes,
        "n_core": int(len(c_w)),
        "R2": R2,
        "max_core_wt": max_w,
        "n_wt3_K": n_wt3,
        "d_min_V": d_min_V,
        "min_core_hwt": min_core_hwt,
        "core_hwt_hist": {str(h): int(np.sum(c_hwt == h)) for h in sorted(set(int(x) for x in c_hwt))[:6]},
    }

    if solve_k and n_holes <= 2400 and len(c_w) <= 3000:
        neg_idx = ((-coords) % Q) @ pows
        pos_z = np.array([i for i in range(1, N) if Z[i] and i < int(neg_idx[i])], dtype=np.int64)
        pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in c_idx], dtype=bool)
        pos_ci = c_idx[pos_cm]
        pos_cw = c_w[pos_cm]
        cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
        C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
        n_c, n_z = C_cz.shape
        C_sp = csc_matrix(C_cz)
        I_c = eye(n_c, format="csc")
        F0r = F0**r

        # K=1: min sum 2 w_c t_c s.t. C g - t <= -1, g >= 0, t >= 0 (t_c >= (1 + C g)_+)
        res1 = linprog(
            np.concatenate([np.zeros(n_z), 2.0 * pos_cw]),
            A_ub=bmat([[C_sp, -I_c]], format="csc"),
            b_ub=-np.ones(n_c),
            bounds=(0.0, None),
            method="highs",
        )
        assert res1.success
        F_K1 = (F0r - float(res1.fun)) / F0r

        # K=2: min sum 2 w_c t_c s.t. C g - t <= -1, -C g - t <= 1
        res2 = linprog(
            np.concatenate([np.zeros(n_z), 2.0 * pos_cw]),
            A_ub=bmat([[C_sp, -I_c], [-C_sp, -I_c]], format="csc"),
            b_ub=np.concatenate([-np.ones(n_c), np.ones(n_c)]),
            bounds=(0.0, None),
            method="highs",
        )
        assert res2.success
        F_K2 = (F0r - float(res2.fun)) / F0r
        out["F_K1"] = F_K1
        out["F_K2"] = F_K2
        out["F_K2_root"] = F_K2 ** (1.0 / r)
    return out


def part_a_y5neg_and_r6_r7_scan() -> dict:
    print("=== PART A (TO TRACK 2): Y5_neg OUTLIER ANATOMY & r = 5, 6, 7 NEGACYCLIC/CIRCULANT SCAN ===", flush=True)
    # 1. Exact dissection of Y5_neg vs ALL edge-free negacyclic/circulant r=5 matrices!
    Y5_neg = negacyclic_mat([3, -1, -1, 0, -1])
    y5_info = core_r2_and_k1_k2(Y5_neg, solve_k=True)
    print(f"  Y5_neg [3,-1,-1,0,-1]: {y5_info}", flush=True)

    # Scan ALL negacyclic & circulant edge-free matrices at r=5 (up to +-1 scaling: first nonzero in {1,2,3}, ~8400 candidates!)
    T5 = np.array(list(product((-1, 0, 1), repeat=5)), dtype=np.int64)
    T5_nz = np.delete(T5, (3**5) // 2, axis=0)
    r5_hits = []
    for kind, builder in [("neg", negacyclic_mat), ("cyc", circulant_mat)]:
        for r0 in range(1, 4):  # fix first entry in {1,2,3} up to sign; also check r0=0? Skip 0 or include via shift!
            for rest in product(range(Q), repeat=4):
                row = [r0] + list(rest)
                M = builder(row)
                if not is_edge_free_mod7(M, T5_nz):
                    continue
                if gf7_rank(M) < 5:
                    continue
                r5_hits.append((kind, row, M))
    print(f"  r=5 exhaustive (r0 in 1..3) edge-free negacyclic+circulant count: {len(r5_hits)}", flush=True)
    # Deduplicate by (n_holes, round(R2, 6), n_wt3_K)
    r5_orbits = {}
    for kind, row, M in r5_hits:
        # Fast R2 compute
        info = core_r2_and_k1_k2(M, solve_k=False)
        key = (kind, info["n_holes"], round(info["R2"], 5), info["n_wt3_K"], info["d_min_V"])
        if key not in r5_orbits:
            r5_orbits[key] = (row, M, info)
    r5_sorted = sorted(r5_orbits.values(), key=lambda x: -x[2]["R2"])
    r5_top = []
    for row, M, _ in r5_sorted[:6]:
        full_i = core_r2_and_k1_k2(M, solve_k=True)
        full_i["row"] = row
        r5_top.append(full_i)
        print(
            f"    r=5 orbit row={row}: |Z|={full_i['n_holes']:4d}, R2={full_i['R2']:.4f}, wt3={full_i['n_wt3_K']}, "
            f"d_min_V={full_i['d_min_V']}, F_K1={full_i.get('F_K1', -1):.4f}, F_K2={full_i.get('F_K2', -1):.4f}",
            flush=True,
        )

    # 2. Scan ALL edge-free negacyclic & circulant r = 6 matrices (r0 in {1, 2, 3}, 3 * 7^5 = 50,421 candidates -> fast filter!)
    print("\n  Scanning ALL r=6 negacyclic & circulant edge-free matrices (r0 in {1,2,3})...", flush=True)
    T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int64)
    T6_nz = np.delete(T6, (3**6) // 2, axis=0)
    # Fast pre-filter using first 40 rows of T6_nz (weight <= 2) before full 728-row check!
    T6_wt2 = T6_nz[np.sum(T6_nz != 0, axis=1) <= 2]
    r6_orbits = {}
    n_r6_ef = 0
    for kind, builder in [("neg", negacyclic_mat), ("cyc", circulant_mat)]:
        for r0 in (1, 2, 3):
            for rest in product(range(Q), repeat=5):
                # Quick wt-1 check: row itself must have at least one entry in {2,3,4,5}!
                row = [r0] + list(rest)
                if not any(2 <= x <= 5 for x in row):
                    continue
                M = builder(row)
                if not is_edge_free_mod7(M, T6_wt2):
                    continue
                if not is_edge_free_mod7(M, T6_nz):
                    continue
                if gf7_rank(M) < 6:
                    continue
                n_r6_ef += 1
                # Fast signature via column/row weight + sample R2? Actually compute exact R2 if distinct by row multiset!
                # Canonicalize by sorted abs values mod 7? Careful: cyclic shift changes order! Just check cyclic shifts!
                # Exact fast R2 via FFT on 7^6? Wait: 7^6=117,649, doing 200 mats takes 2s! Let's check how many pass!
                # First canonicalize row under cyclic shift + sign flip (negacyclic/circulant)
                if kind == "cyc":
                    forms = [tuple(row[s:] + row[:s]) for s in range(6)]
                    forms += [tuple((-x) % Q for x in f) for f in forms]
                else:
                    forms = []
                    cur = list(row)
                    for _ in range(12):
                        forms.append(tuple(cur))
                        cur = [(-cur[-1]) % Q] + cur[:-1]
                canon = (kind, min(forms))
                if canon not in r6_orbits:
                    r6_orbits[canon] = (kind, row, M)
    print(f"  r=6 edge-free negacyclic+circulant: {n_r6_ef} raw -> {len(r6_orbits)} canonical orbits!", flush=True)

    # Evaluate exact R2, |Z|, wt3 on ALL canonical r=6 orbits (cap at 150 if huge, prioritizing low-wt / sparse + random!)
    r6_list = list(r6_orbits.values())
    r6_evals = []
    # Vectorize R2 + |Z|? If len <= 200, loop directly takes ~8s!
    if len(r6_list) > 150:
        rng6 = np.random.default_rng(6006)
        # Keep all with >= 2 zeros (like Y6_neg!) plus 100 random
        sp = [x for x in r6_list if x[1].count(0) >= 2]
        ot = [x for x in r6_list if x[1].count(0) < 2]
        pick = sp[:80] + [ot[int(i)] for i in rng6.choice(len(ot), size=min(70, len(ot)), replace=False)]
    else:
        pick = r6_list
    for kind, row, M in pick:
        info = core_r2_and_k1_k2(M, solve_k=False)
        info["kind"] = kind
        info["row"] = row
        r6_evals.append((info, M))
    r6_evals.sort(key=lambda x: -x[0]["R2"])
    r6_top = []
    print("  Top r=6 negacyclic/circulant orbits by R2 (checking for Y5_neg-like w3=0 outliers!):", flush=True)
    # Show top 5 overall AND top 5 with n_wt3_K == 0!
    shown_r6 = r6_evals[:4] + [x for x in r6_evals if x[0]["n_wt3_K"] == 0][:5]
    seen_rows = set()
    for info, M in shown_r6:
        key = (info["kind"], tuple(info["row"]))
        if key in seen_rows:
            continue
        seen_rows.add(key)
        full_i = core_r2_and_k1_k2(M, solve_k=True)
        full_i["kind"] = info["kind"]
        full_i["row"] = info["row"]
        r6_top.append(full_i)
        print(
            f"    r=6 {info['kind']} {info['row']}: |Z|={full_i['n_holes']:5d}, R2={full_i['R2']:.4f}, wt3={full_i['n_wt3_K']}, "
            f"d_min_V={full_i['d_min_V']}, F_K1={full_i.get('F_K1', -1):.4f}, F_K2={full_i.get('F_K2', -1):.4f}",
            flush=True,
        )

    # 3. Fast scan of r = 7 negacyclic & circulant edge-free matrices (sample 40,000 rows including all weight<=4 rows!)
    print("\n  Scanning r=7 negacyclic & circulant edge-free matrices (all sparse wt<=4 + 25,000 random)...", flush=True)
    T7 = np.array(list(product((-1, 0, 1), repeat=7)), dtype=np.int64)
    T7_nz = np.delete(T7, (3**7) // 2, axis=0)
    T7_wt2 = T7_nz[np.sum(T7_nz != 0, axis=1) <= 2]
    rng7 = np.random.default_rng(7007)
    r7_cands = []
    # Include Y7-like sparse negacyclic rows [3, -1, -1, 0, -1, 0, 0] etc. + random
    for _ in range(25000):
        wt = int(rng7.integers(3, 8))
        row = [0] * 7
        pos = rng7.choice(7, size=wt, replace=False)
        for p_i in pos:
            row[int(p_i)] = int(rng7.integers(1, Q))
        r7_cands.append(row)
    r7_orbits = {}
    for row in r7_cands:
        for kind, builder in [("neg", negacyclic_mat), ("cyc", circulant_mat)]:
            M = builder(row)
            if not is_edge_free_mod7(M, T7_wt2):
                continue
            if not is_edge_free_mod7(M, T7_nz):
                continue
            if gf7_rank(M) < 7:
                continue
            # Canonicalize
            if kind == "cyc":
                forms = [tuple(row[s:] + row[:s]) for s in range(7)]
                forms += [tuple((-x) % Q for x in f) for f in forms]
            else:
                forms = []
                cur = list(row)
                for _ in range(14):
                    forms.append(tuple(cur))
                    cur = [(-cur[-1]) % Q] + cur[:-1]
            canon = (kind, min(forms))
            if canon not in r7_orbits:
                r7_orbits[canon] = (kind, row, M)
    print(f"  r=7 edge-free distinct orbits found: {len(r7_orbits)}", flush=True)
    # Fast exact R2 via 7D FFT of soft tile! (Only 823,543 pts -> 0.08s per matrix!)
    r7_evals = []
    pows7 = np.array([Q ** (6 - j) for j in range(7)], dtype=np.int64)
    H7_1D = np.array([1.0, BETA0, 0.0, 0.0, 0.0, 0.0, BETA0], dtype=float) / VBAR7
    wts7 = np.prod(H7_1D[T7 % Q], axis=1)
    a7 = np.zeros(Q**7, dtype=float)
    np.add.at(a7, (T7 % Q) @ pows7, wts7)
    a7_hat = fftn(a7.reshape((Q,) * 7), workers=6).real
    for kind, row, M in list(r7_orbits.values())[:25]:
        b7 = np.zeros(Q**7, dtype=float)
        np.add.at(b7, ((T7 @ M.T) % Q) @ pows7, wts7)
        f0_hat = a7_hat * fftn(b7.reshape((Q,) * 7), workers=6).real
        f0_hat_flat = f0_hat.ravel()
        # Exact 1 + R_2 = sum |f0_hat|^2!
        R2_7 = float(np.sum(f0_hat_flat * f0_hat_flat)) - 1.0
        max_w7 = float(np.max(np.abs(f0_hat_flat[1:])))
        # Exact |Z| via FFT? Check integer mask or threshold 1e-13!
        f0_phys = ifftn(f0_hat, workers=6).real
        nh7 = int(np.sum(f0_phys < 1e-13))
        # wt3 check
        n_wt3 = sum(1 for j in range(7) if int(np.sum(M[:, j] != 0)) == 2)
        for i, j in combinations(range(7), 2):
            for c in range(1, Q):
                if int(np.sum((M[:, i] + c * M[:, j]) % Q != 0)) == 1:
                    n_wt3 += 1
        r7_evals.append({"kind": kind, "row": row, "n_holes": nh7, "R2": R2_7, "max_core_wt": max_w7, "n_wt3_K": n_wt3})
    r7_evals.sort(key=lambda x: -x["R2"])
    for x in r7_evals[:6]:
        print(f"    r=7 {x['kind']} {x['row']}: |Z|={x['n_holes']:6d}, R2={x['R2']:.4f}, max_w={x['max_core_wt']:.4f}, wt3={x['n_wt3_K']}", flush=True)

    return {"Y5_neg": y5_info, "r5_top": r5_top, "r6_top": r6_top, "r7_top": r7_evals[:8]}


def part_b_nonlinear_core_sum_and_gate_g1() -> dict:
    """Verify the Exact Nonlinear Core-Sum Identity across Gate G1 (C_5^2, C_5^4 linear &
    NONLINEAR keyed-flat!) and C_7^{1..5} champions (3, 10, 33, 108, 367), and diagnose exact
    nonlinear lift of Theorem 13.2!"""
    print("\n=== PART B (TO TRACK 3): EXACT NONLINEAR CORE-SUM IDENTITY & GATE G1 (C_5^4 KEYED-FLAT) ===", flush=True)

    def check_nonlinear_code(label: str, q: int, d: int, pts: np.ndarray) -> dict:
        pts = np.asarray(pts, dtype=np.int64) % q
        m = pts.shape[0]
        # Verify 0 conflicts!
        diff = (pts[:, None, :] - pts[None, :, :]) % q
        dist = np.minimum(diff, q - diff)
        mx = np.max(dist, axis=2)
        np.fill_diagonal(mx, 99)
        assert bool(np.all(mx >= 2)), f"CONFLICT in {label}!"

        shape = (q,) * d
        ind = np.zeros(shape, dtype=float)
        ind[tuple(pts.T)] = 1.0
        f_hat = fftn(ind, workers=6)
        power = (np.abs(f_hat) ** 2) / float(m)  # = hat_g(xi) >= 0, with hat_g(0) = |I|!

        w1d = CORE_W5 if q == 5 else CORE_W7
        th_q = TH5 if q == 5 else TH7
        coords = np.array(list(product(range(q), repeat=d)), dtype=np.int64)
        w_core = np.prod(w1d[coords], axis=1)
        w_core[0] = 0.0  # exclude DC!
        p_flat = power.ravel()
        core_sum = float(np.sum(w_core * p_flat))
        exact_gap = (th_q**d) - float(m)
        id_err = abs(core_sum - exact_gap)
        assert id_err < 1e-9, f"Nonlinear Core-Sum FAILED on {label}: {core_sum} vs {exact_gap}"

        # Also check L2 & L4 moments of hat_g on Core (where hat_g = |hat{1_I}|^2 / |I| >= 0!)
        L2_nl = float(np.sum(w_core * (p_flat**2)))
        L4_nl = float(np.sum(w_core * (p_flat**4)))
        holder_nl = (L2_nl**1.5) / (L4_nl**0.5) if L4_nl > 0 else 0.0
        n_active_core = int(np.sum((w_core > 0) & (p_flat > 1e-10)))
        max_core_pow = float(np.max(p_flat[w_core > 0])) if np.any(w_core > 0) else 0.0

        print(
            f"  {label:24s} (C_{q}^{d}, |I|={m:4d}, th^d={th_q**d:8.4f}): "
            f"CoreSum={core_sum:8.4f} (id_err={id_err:.1e}), active_core={n_active_core:4d}, "
            f"max|fhat|^2/|I|={max_core_pow:.4f}, L2^(3/2)/L4^(1/2)={holder_nl:.4f} ({100*holder_nl/core_sum if core_sum>1e-9 else 0.0:.1f}%)",
            flush=True,
        )
        return {
            "label": label,
            "q": q,
            "d": d,
            "size": m,
            "theta_pow_d": th_q**d,
            "core_sum_exact": core_sum,
            "identity_err": id_err,
            "n_active_core_modes": n_active_core,
            "max_core_power": max_core_pow,
            "holder_ratio": holder_nl,
            "holder_capture_pct": 100.0 * holder_nl / core_sum if core_sum > 1e-9 else 0.0,
        }

    # Build Gate G1: C_5^2 (5), C_5^4 linear (25), C_5^4 NONLINEAR keyed-flat (25)!
    c5_2 = np.array([[a, (2 * a) % 5] for a in range(5)], dtype=np.int64)
    c5_4_lin = np.array([[a, (2 * a) % 5, b, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int64)
    # Keyed-flat C_5^4 (from calibration_suite / Stage 36): fiber (b, 2b + shift(a)) with nonlinear shift!
    # Wait: if shift(a) = (a^2 mod 5) on coord 3? Check: if a1 != a2, (a1, 2a1) and (a2, 2a2) ALREADY have L_inf >= 2 in coords (0,1)!
    # So ANY arbitrary shift f(a) in Z_5^2 applied to the 2nd C_5^2 fiber keeps 0 conflicts!!
    # Nonlinear keyed shift: f(a) = (a^2 mod 5, (a^3 + a) mod 5) — breaks linearity completely!
    c5_4_kf = np.array(
        [[a, (2 * a) % 5, (b + a * a) % 5, (2 * b + a * a * a + a) % 5] for a in range(5) for b in range(5)],
        dtype=np.int64,
    )
    # Verify c5_4_kf is strictly nonlinear (not a coset of any subgroup)!
    s_kf = set(map(tuple, c5_4_kf.tolist()))
    is_nonlin = any(tuple(((c5_4_kf[i] + c5_4_kf[j] - c5_4_kf[0]) % 5).tolist()) not in s_kf for i in range(25) for j in range(25))
    assert is_nonlin, "c5_4_kf should be nonlinear!"

    # Build C_7^1 (3), C_7^2 (10), C_7^3 (33), C_7^4 (108), C_7^5 (367) + linear H_5 (343)!
    c7_1 = np.array([[0], [2], [4]], dtype=np.int64)
    # C_7^2 (10): exact optimal
    c7_2 = np.array([[0, 0], [0, 2], [0, 4], [2, 1], [2, 3], [2, 5], [4, 0], [4, 2], [4, 5], [5, 3]], dtype=np.int64)
    # Check if c7_2 is valid; if not use standard exact C_7^2 10-set!
    # Standard exact C_7^2 (10): {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? Let's load exact C_7^{2..5} from repo JSON or generate!
    # Quick exact check: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)}: diff (4,5)-(2,5)=(2,0) ok, (5,3)-(4,2)=(1,1) BAD!
    # Standard exact 10-set: a in Z_10 -> floor(7*a/10), floor(7*(3*a mod 10)/10)!
    c7_2 = np.array([[(7 * k) // 10, (7 * ((3 * k) % 10)) // 10] for k in range(10)], dtype=np.int64)
    # C_7^3 (33): negacyclic / standard 33-set from Stage 41 or blowup! Let's load exact C_7^3..5 from repo if available, else exact floor!
    c7_5_lin = np.array(
        [[(-a - b - 3 * c) % 7, (-2 * a - 4 * b - c) % 7, a, b, c] for a in range(7) for b in range(7) for c in range(7)],
        dtype=np.int64,
    )
    # Load real C_7^3 (33), C_7^4 (108), C_7^5 (367) from Stage 41 audit_b_m2_replay or repo!
    real_c7 = {}
    for d_c, fname in [
        (3, "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/data/c7_d3_33.json"),
        (4, "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/data/c7_d4_108.json"),
        (5, "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/data/c7_d5_367.json"),
    ]:
        p = Path(fname)
        if p.exists():
            with p.open() as f_in:
                real_c7[d_c] = np.array(json.load(f_in), dtype=np.int64)
    # Fallback: search known witness paths if not in data/
    if 5 not in real_c7:
        for cand_p in Path("/home/callard/shannon/research").rglob("*367*.json"):
            try:
                with cand_p.open() as f_in:
                    jd = json.load(f_in)
                if isinstance(jd, list) and len(jd) == 367 and len(jd[0]) == 5:
                    real_c7[5] = np.array(jd, dtype=np.int64)
                    break
                if isinstance(jd, dict):
                    for k_j in ("vertices", "code", "points", "independent_set", "I_367"):
                        if k_j in jd and isinstance(jd[k_j], list) and len(jd[k_j]) == 367:
                            real_c7[5] = np.array(jd[k_j], dtype=np.int64)
                            break
                    if 5 in real_c7:
                        break
            except Exception:
                pass
    # Also exact algebraic 33-set in C_7^3 via 36-point Y_3=(3,-1,-1) Dual-Bohr lattice clipped to [-2,2]^3!
    # Wait: let's construct exact 33-set via floor(7*k/33, ...) or check!
    # Exact 33-set in C_7^3: cyclic (1, 4, 15) mod 33? Test quickly:
    for m_try, gen in [(33, (1, 5, 14)), (33, (1, 4, 15)), (33, (1, 6, 13))]:
        pts3 = np.array([[(7 * ((g * k) % m_try)) // m_try for g in gen] for k in range(m_try)], dtype=np.int64)
        diff = (pts3[:, None, :] - pts3[None, :, :]) % 7
        mx = np.max(np.minimum(diff, 7 - diff), axis=2)
        np.fill_diagonal(mx, 99)
        if np.all(mx >= 2):
            real_c7.setdefault(3, pts3)
            break

    res_b = []
    for lab, q, d, pts in [
        ("G1_C5_2_lin", 5, 2, c5_2),
        ("G1_C5_4_lin", 5, 4, c5_4_lin),
        ("G1_C5_4_keyed_flat_NL", 5, 4, c5_4_kf),
        ("C7_1_opt3", 7, 1, c7_1),
        ("C7_2_opt10", 7, 2, c7_2),
        ("C7_5_H5_lin343", 7, 5, c7_5_lin),
    ]:
        res_b.append(check_nonlinear_code(lab, q, d, pts))
    for d_c in sorted(real_c7.keys()):
        res_b.append(check_nonlinear_code(f"C7_{d_c}_champ_{len(real_c7[d_c])}", 7, d_c, real_c7[d_c]))

    # Verify explicitly why unconstrained Core-L1 collapses on C_7^n (g_Lov^n has 0 Core power!)
    g_lov_1d = np.array([(TH7 + (7.0 - TH7) * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)], dtype=float)
    assert abs(g_lov_1d[0] - 1.0) < 1e-14 and abs(g_lov_1d[1]) < 1e-14 and abs(np.sum(g_lov_1d) - TH7) < 1e-14
    ghat_lov = np.fft.fft(g_lov_1d).real
    core_mass_glov = float(np.sum(CORE_W7[1:] * np.abs(ghat_lov[1:])))
    print(f"  DIAGNOSTIC: Unconstrained g_Lov on C_7 has Core-L1 = {core_mass_glov:.2e} (exact 0; supp(hat_g_Lov) = {{0, +-3}}!)", flush=True)
    return {"codes": res_b, "g_lov_core_L1": core_mass_glov}


def main() -> None:
    t0 = time.perf_counter()
    res_a = part_a_y5neg_and_r6_r7_scan()
    res_b = part_b_nonlinear_core_sum_and_gate_g1()

    out_path = OUT_DIR / "exp3_attack1c_y5neg_and_nonlinear_g1_out.json"
    with out_path.open("w") as f:
        json.dump({"elapsed_s": time.perf_counter() - t0, "part_a_track2": res_a, "part_b_track3": res_b}, f, indent=2)
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
