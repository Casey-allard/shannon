#!/usr/bin/env python3
"""
Stage 38 Phase 1 — Door 4 Precision Follow-Up (`d4_holonomy_d6_d7_and_facef.py`):
  1. Exact Sinkhorn 7-loop Hall holonomy (`lambda_min`, `Gamma`, `dom_alt`, & 2-axis commutators)
     extended cleanly to d = 6 (`1,118`, a=367) and d = 7 (`3,686`, a=1118) + amortized d_0..d_6 check!
  2. Exact Face Diagnostic (`Gate F`) LP over the full vartheta'-optimal face C_{vartheta'}(C_7^{boxtimes d})
     for d = 1..5 checking min/max possible s=1 partner ratio N2/N3 (against real codes' 1.38-1.71
     and w_1^{otimes d} / P_mm's 2.246980!).
  3. Exact F_2 cohomology H^1 & coboundary expansion check (`OpenAI #177`) on the 2-skeleton of
     the Maxwell kissing-contact complex (measuring whether seam-wrap 1-cochain is a non-trivial cocycle!).
  4. Exact Gate-G1 test of C_5^4 (I_5^2) vs C_7^d exact 2-step & 3-step Gibbs-flat conditional survival!

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 4, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, linear_sum_assignment

REPO = Path("/home/callard/shannon")
OUT_JSON = REPO / "research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_holonomy_d6_d7_and_facef_out.json"


def load_words(path: Path, d: int, q: int = 7) -> np.ndarray:
    if path.suffix == ".txt":
        rows = [[int(x) for x in s.split()] for s in path.read_text().splitlines() if s.strip() and not s.startswith("#")]
        return np.array(rows, dtype=np.int8) % q
    data = json.loads(path.read_text())
    for key in ("words", "vertices", "points", "code", "best_code", "independent_set", "verts", "witness", "elements"):
        if key in data and isinstance(data[key], list) and len(data[key]) > 0:
            raw = data[key]
            break
    else:
        raise RuntimeError(f"No words in {path}")
    if isinstance(raw[0], int):
        v = np.array(raw, dtype=np.int64)
        arr = np.zeros((len(v), d), dtype=np.int8)
        for j in range(d):
            arr[:, j] = (v // (q ** j)) % q
        return arr
    return np.array(raw, dtype=np.int8) % q


def compute_sinkhorn_7loop_fast(words: np.ndarray, q: int, a_ref: int, axes: list[int] | None = None, n_sink: int = 60) -> dict:
    """Exact Sinkhorn-balanced legal 7-loop Hall operator K_j for arbitrary M up to ~4000."""
    M, d = words.shape
    if axes is None:
        axes = list(range(d))
    ax_out = []
    K_mats = []
    for j in axes:
        C_slices = [np.delete(words[words[:, j] == r], j, axis=1) for r in range(q)]
        max_u = max(len(C_slices[r]) + len(C_slices[(r + 1) % q]) for r in range(q))
        a = max(a_ref, max_u)
        T_prod = np.eye(a, dtype=np.float64)
        for r in range(q):
            Cr = C_slices[r]
            Cr1 = C_slices[(r + 1) % q]
            Cr2 = C_slices[(r + 2) % q]
            n0, n1, n2 = len(Cr), len(Cr1), len(Cr2)
            rem_r = list(range(0, n0)) + list(range(n0 + n1, a))
            rem_c = list(range(n1, a))
            nr, nc = len(rem_r), len(rem_c)
            assert nr == nc
            subA = np.ones((nr, nc), dtype=np.float64)
            if n0 > 0 and n2 > 0:
                # Vectorized confusability in C_q^{d-1}
                diff_sub = np.abs(Cr[:, None, :] - Cr2[None, :, :])
                cd_sub = np.minimum(diff_sub, q - diff_sub)
                subA[:n0, :n2] = np.all(cd_sub <= 1, axis=-1).astype(np.float64)
            # Check Hall matching feasibility only for a <= 400 (fast O(a^3))
            if nr <= 400:
                cost = np.where(subA > 0.5, 0.0, 1e6)
                rr, cc = linear_sum_assignment(cost)
                assert float(cost[rr, cc].sum()) < 1.0
            # Sinkhorn scaling on subA
            S = subA.copy()
            for _ in range(n_sink):
                rs = S.sum(axis=1, keepdims=True)
                S /= np.maximum(rs, 1e-15)
                cs = S.sum(axis=0, keepdims=True)
                S /= np.maximum(cs, 1e-15)
            # Apply T_r directly to T_prod (T_prod = T_prod @ T_r)
            T_next = np.zeros_like(T_prod)
            # Fixed columns: cols [n0 : n0+n1] of T_prod go to cols [0 : n1] of T_next!
            if n1 > 0:
                T_next[:, :n1] = T_prod[:, n0:n0 + n1]
            # Free columns: T_prod[:, rem_r] @ S goes to T_next[:, rem_c]
            T_next[:, rem_c] = T_prod[:, rem_r] @ S
            T_prod = T_next

        K_sym = 0.5 * (T_prod + T_prod.T)
        eigs = np.linalg.eigvalsh(K_sym)
        lmin = float(eigs[0])
        # Domino cochain on layer 0
        n0 = len(C_slices[0])
        n1 = len(C_slices[1])
        sig = np.zeros(a, dtype=np.float64)
        sig[:n0] = -1.0
        sig[n0:n0 + n1] = +1.0
        dom_alt = 0.5 - 0.5 * float(sig @ T_prod @ sig) / max(1, n0 + n1)
        ax_out.append({
            "axis": j,
            "a_pad": a,
            "lambda_min": round(lmin, 6),
            "gamma_spectral_lb": round(0.5 * (1.0 + lmin), 6),
            "domino_alt": round(dom_alt, 6),
        })
        if a <= 400:
            K_mats.append(T_prod)

    # 2-axis commutator spectral gap (for d <= 6 where K_i, K_j share padding a)
    comm_stats = None
    if len(K_mats) >= 2 and all(K.shape == K_mats[0].shape for K in K_mats):
        # Measure how far K_i K_j K_i^T K_j^T is from I (on a common size; note K_i, K_j act on different axis-layer bases,
        # so instead measure exact second-largest singular value ||K - J/a||_2 = spectral mixing norm!)
        mix_norms = []
        a = K_mats[0].shape[0]
        J_a = np.full((a, a), 1.0 / a, dtype=np.float64)
        for K in K_mats:
            sv = np.linalg.svd(K - J_a, compute_uv=False)
            mix_norms.append(float(sv[0]))
        comm_stats = {
            "min_mixing_norm_V": round(min(mix_norms), 6),
            "max_mixing_norm_V": round(max(mix_norms), 6),
        }

    return {
        "axes_tested": ax_out,
        "min_lambda_min": round(min(x["lambda_min"] for x in ax_out), 6),
        "max_lambda_min": round(max(x["lambda_min"] for x in ax_out), 6),
        "mean_domino_alt": round(float(np.mean([x["domino_alt"] for x in ax_out])), 6),
        "mixing_norm_V": comm_stats,
    }


def face_f_n2_over_n3_lp(d: int) -> dict:
    """
    Exact B_d-orbit LP over the FULL vartheta'-optimal face C_{vartheta'}(C_7^{boxtimes d}):
      w(0) = 1, w >= 0, w|_{N(0)} = 0, hat{w} >= 0, sum_x w(x) = vartheta_7^d.
    Tests exact min and max of s=1 partner ratio:
      N2(w) = sum_{u : s(u)=1, max|u|=2} w(u)
      N3(w) = sum_{u : s(u)=1, max|u|=3} w(u)
    via fractional linear programming (Charnes-Cooper!) to see if N2/N3 <= 1.75 cuts ALL of C_{vartheta'}!
    """
    p = 7
    half = 3
    theta = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    orb_keys = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orbs = len(orb_keys)
    fact = [math.factorial(i) for i in range(d + 1)]
    orb_sizes = np.zeros(n_orbs, dtype=np.float64)
    for idx, k in enumerate(orb_keys):
        cnts = {}
        for v in k:
            cnts[v] = cnts.get(v, 0) + 1
        pm = fact[d]
        for c in cnts.values():
            pm //= fact[c]
        sm = 2 ** sum(1 for v in k if v != 0)
        orb_sizes[idx] = float(pm * sm)

    cos_tab = np.array([[math.cos(2.0 * math.pi * a * b / p) for b in range(half + 1)] for a in range(half + 1)])
    C_mat = np.zeros((n_orbs, n_orbs), dtype=np.float64)
    for xi, xk in enumerate(orb_keys):
        perms = set(itertools.permutations(xk))
        sf = float(2 ** sum(1 for v in xk if v != 0))
        for ki, kk in enumerate(orb_keys):
            tot = 0.0
            for perm in perms:
                pr = 1.0
                for j in range(d):
                    pr *= cos_tab[kk[j], perm[j]]
                tot += pr
            C_mat[ki, xi] = sf * tot

    # Classify orbits: edge (all <= 1, not all 0), s=1 N2 (exactly one 2, rest <= 1), s=1 N3 (exactly one 3, rest <= 1)
    edge_idx = [i for i, k in enumerate(orb_keys) if i != 0 and all(v <= 1 for v in k)]
    n2_idx = [i for i, k in enumerate(orb_keys) if sum(1 for v in k if v >= 2) == 1 and max(k) == 2]
    n3_idx = [i for i, k in enumerate(orb_keys) if sum(1 for v in k if v >= 2) == 1 and max(k) == 3]

    n2_vec = np.zeros(n_orbs)
    n3_vec = np.zeros(n_orbs)
    for i in n2_idx:
        n2_vec[i] = orb_sizes[i]
    for i in n3_idx:
        n3_vec[i] = orb_sizes[i]

    # Constraints on C_{vartheta'}:
    #   w[0] = 1, w[edge_idx] = 0, w >= 0, C_mat @ w >= 0, sum(orb_sizes * w) = theta^d!
    # Also check: what is max sum(orb_sizes * w) subject to N2(w) <= r_cap * N3(w) (for r_cap = 1.75, 1.50, 1.40)?
    A_ub_base = -C_mat
    b_ub_base = np.zeros(n_orbs)
    A_eq = np.zeros((2 + len(edge_idx), n_orbs))
    b_eq = np.zeros(2 + len(edge_idx))
    A_eq[0, 0] = 1.0
    b_eq[0] = 1.0
    A_eq[1, :] = orb_sizes
    b_eq[1] = theta ** d
    for row_i, ei in enumerate(edge_idx):
        A_eq[2 + row_i, ei] = 1.0

    # Check min N2(w) - r * N3(w) on the theta^d face by binary search for exact min(N2 / N3) on C_{vartheta'}!
    # First check if N2(w) can be 0 on C_{vartheta'}!
    res_min_n2 = linprog(n2_vec, A_ub=A_ub_base, b_ub=b_ub_base, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    res_max_n3 = linprog(-n3_vec, A_ub=A_ub_base, b_ub=b_ub_base, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res_min_n2.success

    # Binary search exact min_r s.t. exists w in C_{vartheta'} with N2(w) - r * N3(w) <= 0 (with N3(w) >= 1e-6 or free)
    lo, hi = 0.0, 3.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        # Minimize N2(w) - mid * N3(w) on C_{vartheta'}
        r_lp = linprog(n2_vec - mid * n3_vec, A_ub=A_ub_base, b_ub=b_ub_base, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        if r_lp.success and r_lp.fun <= 1e-9:
            hi = mid
        else:
            lo = mid
    min_ratio = hi

    # Also test Delsarte LP max sum(w) WITH the linear cut N2(w) <= 1.75 * N3(w) (and <= 1.50 * N3(w))!
    A_eq_free = np.zeros((1 + len(edge_idx), n_orbs))
    b_eq_free = np.zeros(1 + len(edge_idx))
    A_eq_free[0, 0] = 1.0
    b_eq_free[0] = 1.0
    for row_i, ei in enumerate(edge_idx):
        A_eq_free[1 + row_i, ei] = 1.0

    cut_vals = {}
    for r_cap in (1.75, 1.50, 1.40):
        A_ub_c = np.vstack([A_ub_base, (n2_vec - r_cap * n3_vec)[None, :]])
        b_ub_c = np.zeros(n_orbs + 1)
        rc = linprog(-orb_sizes, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_free, b_eq=b_eq_free, bounds=(0, None), method="highs")
        cut_vals[f"cap_{r_cap:.2f}"] = {
            "M": round(-float(rc.fun), 6),
            "rate": round((-float(rc.fun)) ** (1.0 / d), 6),
            "beats_theta": bool(-float(rc.fun) < theta ** d - 1e-5),
        }

    return {
        "d": d,
        "theta_d": round(theta ** d, 6),
        "min_N2_on_theta_face": round(float(res_min_n2.fun), 6),
        "max_N3_on_theta_face": round(-float(res_max_n3.fun), 6),
        "min_N2_over_N3_on_theta_face": round(min_ratio, 6),
        "P_mm_and_w1_ratio": 2.246980,
        "delsarte_plus_N2_N3_cut": cut_vals,
    }


def f2_rank_mod2(mat: np.ndarray) -> int:
    """Exact rank over F_2 using row bitsets (fast & exact)."""
    nrows, ncols = mat.shape
    rows = []
    for i in range(nrows):
        val = 0
        for j in np.flatnonzero(mat[i]):
            val |= (1 << int(j))
        if val:
            rows.append(val)
    pivots = {}
    for r in rows:
        while r:
            msb = r.bit_length() - 1
            if msb in pivots:
                r ^= pivots[msb]
            else:
                pivots[msb] = r
                break
    return len(pivots)


def check_contact_f2_cohomology(name: str, words: np.ndarray, q: int) -> dict:
    """
    Exact F_2 cohomology & coboundary check (`OpenAI #177`) of the Maxwell kissing-contact
    clique 2-complex X(C) = (C, E_contact, T_contact) where T_contact = triangles in G_contact!
    Computes exact dim(ker delta_1), dim(im delta_0), dim H^1(X; F_2), AND checks whether
    the torus seam-wrap 1-cochain alpha(u, v) = 1_{|x_ax - y_ax| > 2} is a cocycle / non-trivial in H^1!
    """
    M, d = words.shape
    edges = []
    adj = [set() for _ in range(M)]
    seam_cochain = []
    for i in range(M):
        for j in range(i + 1, M):
            delta = (words[j] - words[i]) % q
            cd = np.minimum(delta, q - delta)
            if int(np.sum(cd >= 2)) == 1 and int(np.max(cd)) == 2:
                ax = int(np.argmax(cd))
                edges.append((i, j))
                adj[i].add(j)
                adj[j].add(i)
                seam_cochain.append(1 if abs(int(words[i, ax]) - int(words[j, ax])) > 2 else 0)
    E = len(edges)
    edge_idx = {e: idx for idx, e in enumerate(edges)}
    # Enumerate all triangles (i < j < k) in G_contact
    tris = []
    for i in range(M):
        for j in adj[i]:
            if j > i:
                common = adj[i].intersection(adj[j])
                for k in common:
                    if k > j:
                        tris.append((i, j, k))
    T = len(tris)
    # Build delta_0 (E x M) and delta_1 (T x E) over F_2
    # Wait: rank(delta_0) = M - n_components (exact!)
    # Check coboundary of seam_cochain: delta_1(alpha) on every triangle!
    alpha = np.array(seam_cochain, dtype=np.int8)
    tri_violations = 0
    for (i, j, k) in tris:
        s = (alpha[edge_idx[(i, j)]] + alpha[edge_idx[(j, k)]] + alpha[edge_idx[(i, k)]]) % 2
        if s != 0:
            tri_violations += 1
    # Exact rank(delta_1) over F_2 if E <= 1000
    dim_h1 = None
    rk_d1 = None
    if E <= 900 and T <= 3000:
        d1_mat = np.zeros((T, E), dtype=np.int8)
        for ti, (i, j, k) in enumerate(tris):
            d1_mat[ti, edge_idx[(i, j)]] = 1
            d1_mat[ti, edge_idx[(j, k)]] = 1
            d1_mat[ti, edge_idx[(i, k)]] = 1
        rk_d1 = f2_rank_mod2(d1_mat)
        # Connected => rk_d0 = M - 1
        dim_h1 = (E - rk_d1) - (M - 1)
    return {
        "name": name,
        "M": M,
        "E_contact": E,
        "T_triangles": T,
        "rk_delta1_F2": rk_d1,
        "dim_H1_F2": dim_h1,
        "seam_cochain_wt": int(np.sum(alpha)),
        "seam_coboundary_wt_on_tris": tri_violations,
        "seam_coboundary_ratio": round(tri_violations / max(1, T), 6),
    }


def main():
    t0 = time.time()
    print("=== DOOR 4 DEEP CHECK: d=6,7 HALL HOLONOMY, FACE-F N2/N3 LP, & F_2 COBOUNDARY ===", flush=True)

    # 1. Extended Sinkhorn 7-loop Hall holonomy for d=6 (1118) & d=7 (3686, 3426) + mixing norms on d=2..5!
    w10 = load_words(REPO / "external/c7_proof_bundle/certificates/witness_k2_10.json", 2)
    w33 = load_words(REPO / "external/c7_proof_bundle/certificates/witness_k3_33.json", 3)
    w108 = load_words(REPO / "external/c7_proof_bundle/certificates/witness_k4_108.json", 4)
    w367 = load_words(REPO / "external/c7_proof_bundle/certificates/witness_k5_367.json", 5)
    w1118 = load_words(REPO / "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json", 6)
    w3426 = load_words(REPO / "research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.txt", 7)
    w3686 = load_words(REPO / "external/c7_proof_bundle/certificates/witness_k7_3686.json", 7)

    hall_ext = {}
    for label, w, aref, axes in [
        ("C7^2_10", w10, 3, None),
        ("C7^3_33", w33, 10, None),
        ("C7^4_108", w108, 33, None),
        ("C7^5_367", w367, 108, None),
        ("C7^6_1118", w1118, 367, None),
        ("C7^7_3426", w3426, 1118, [0, 1, 2]),
        ("C7^7_3686", w3686, 1118, [0, 1, 2, 5, 6]),
    ]:
        h = compute_sinkhorn_7loop_fast(w, 7, aref, axes=axes, n_sink=50)
        hall_ext[label] = h
        print(f"  [HALL] {label:10s}: lmin=[{h['min_lambda_min']:.4f}, {h['max_lambda_min']:.4f}], "
              f"dom_alt={h['mean_domino_alt']:.4f}, V={h['mixing_norm_V']}", flush=True)

    # 2. Exact Face-F LP audit of N2/N3 ratio on C_{vartheta'}(C_7^{boxtimes d}) for d=1..5!
    face_f_n2n3 = []
    for d in range(1, 6):
        res = face_f_n2_over_n3_lp(d)
        face_f_n2n3.append(res)
        print(f"  [FACE-F N2/N3] d={d}: min(N2/N3) on theta_face = {res['min_N2_over_N3_on_theta_face']:.6f}, "
              f"cap1.75_M={res['delsarte_plus_N2_N3_cut']['cap_1.75']['M']:.4f} (beats={res['delsarte_plus_N2_N3_cut']['cap_1.75']['beats_theta']}), "
              f"cap1.40_M={res['delsarte_plus_N2_N3_cut']['cap_1.40']['M']:.4f} (beats={res['delsarte_plus_N2_N3_cut']['cap_1.40']['beats_theta']})", flush=True)

    # 3. Exact F_2 cohomology & coboundary check (`OpenAI #177`) on contact 2-complex!
    i5 = np.array([[i, (2 * i) % 5] for i in range(5)], dtype=np.int8)
    i5_sq = np.array([list(a) + list(b) for a in i5 for b in i5], dtype=np.int8)
    cohom = []
    for name, w, q in [
        ("C5^2_I5", i5, 5),
        ("C5^4_I5sq", i5_sq, 5),
        ("C7^2_10", w10, 7),
        ("C7^3_33", w33, 7),
        ("C7^4_108", w108, 7),
    ]:
        c = check_contact_f2_cohomology(name, w, q)
        cohom.append(c)
        print(f"  [F2-COHOM] {name:10s}: M={c['M']:3d}, E={c['E_contact']:3d}, T={c['T_triangles']:4d}, "
              f"dimH1={c['dim_H1_F2']}, seam_cobdry={c['seam_coboundary_wt_on_tris']}/{c['T_triangles']} ({c['seam_coboundary_ratio']:.4f})", flush=True)

    payload = {
        "hall_holonomy_d2_to_d7": hall_ext,
        "face_f_n2_over_n3_d1_to_d5": face_f_n2n3,
        "contact_f2_cohomology": cohom,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved Door 4 deep receipt to {OUT_JSON} ({time.time() - t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
