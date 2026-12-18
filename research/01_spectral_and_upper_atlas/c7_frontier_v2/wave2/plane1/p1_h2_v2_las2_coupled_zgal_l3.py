#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Wave 2 Phase B (`P1-H2.v2`):
Las_2^+-Coupled Z_Gal Binary-Idempotence & Cubic L^3 Cuts Past the 0.5*(TH7^k - |I|) Floor:
1. Direct ingestion of Plane 2's Phase A handoff (`/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseA_dual_decomp.json`):
   - Aligns Plane 1's exact B_3 x S_3 16-orbit y_2 & 406-orbit y_3 cubic L^3 templates
     (I_ZZZ, I_ZZA_unweighted, B3_ZZA_beta0, B3_ZZA_beta1) against Plane 2's exact Las_2^+(C_7^3)
     dual templates (wt<=1 z_b0_by_u_orbit for [0,0,1]/[0,0,2]/[0,0,3], slacks_2pt, top15_3pt_dual_slacks)
     and optimal Las_2^+(C_7^3) primal y_2* (selective axis-crush).
   - Evaluates n_2-compensated active spectral energy E_A^(beta=1)(y_2*) directly on Plane 2's
     Las_2^+(C_7^3) primal vs the exact 2-pt Schrijver floor 0.5*(TH7^3 - y_1*) and I3_33!
2. Exact SDP Floor-Breaking Ladder (Las_1 Schrijver vs 3-pt PSD vs Full Las_2^+):
   - C_7^2 (exact full Las_2^+, 237 B_2-orbits, Clarabel, eigenvalues independently verified)
     + mandatory Gate G1 check on C_5^2 (exact 0.000000 at y_1=5.0!).
   - C_7^3 (exact B_3-irrep-reduced 3-pt PSD, 16 y_2 + 406 y_3 orbits, 10 real orthogonal B_3 blocks,
     Peter-Weyl verified to < 1e-14, Clarabel + independent eigenvalue check)
     + mandatory Gate G1 check on C_5^3 vs even C_5^{4,6} (flagging C_5^3's finite-odd-k gap per #18!).
   - Measures exact breaking of the 0.5*(TH7^k - s) floor for E_A^(beta=1)(y_2), 1 - I_ZZZ(y_3), and B3_ZZA^(beta=1)(y_3).
3. Plane 2 z_b0-Coupled Cubic L^3 Functional (Phi_{z_b0} weighted by g_Z * (K_{z_b0} * f) * f_A):
   - Strictly non-2-pt (evading W28.3 unweighted sum collapse per #18), strictly gated across ALL 15 witnesses:
     exact G1 == 0 on all 5 C_5^{2,4,6} (lin/nonlin), C7^4_shift(105), I2..I7, and Rule #1 I_2^{box k}
     (explicitly contrasting D3_cub_L1 growth vs B3_ZZA_beta1 decay per Referee #21 Note 3).
4. Strict W30.1 / MS-W1-3..5 Compliance: finite-k 3-pt PSD / Las_2^+ drops are analyzed strictly as
   non-1-pt floor-breaking & asymptotic-Las_2 diagnostics, NEVER claimed as G3-sound bounds on Theta(C_7).

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_h2_v2_las2_coupled_zgal_l3.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import cvxpy as cp
import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1")
P2_HANDOFF_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseA_dual_decomp.json")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0
GAMMA1_7 = float(TILDE_G7[1])
GAMMA2_7 = float(TILDE_G7[2])

TH5 = math.sqrt(5.0)
C0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
Z1_5 = 1.0 + 2.0 * C0_5
COS5 = np.cos(2.0 * math.pi * np.arange(5) / 5.0)
TILDE_G5 = np.array([1.0 + 2.0 * C0_5 * COS5[k] for k in range(5)], dtype=np.float64) / Z1_5
TILDE_G5[2] = 0.0
TILDE_G5[3] = 0.0


def process_mem_mib() -> tuple[float, float]:
    hwm_kib = 0.0
    peak_kib = 0.0
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm_kib = float(line.split()[1])
            elif line.startswith("VmPeak:"):
                peak_kib = float(line.split()[1])
    return hwm_kib / 1024.0, peak_kib / 1024.0


def verify_indep_cycle_power(pts: np.ndarray, m: int) -> None:
    arr = np.asarray(pts, dtype=np.int64) % m
    n_v = len(arr)
    assert len({tuple(r.tolist()) for r in arr}) == n_v
    if n_v <= 1500:
        d = np.abs(arr[:, None, :] - arr[None, :, :])
        d = np.minimum(d, m - d)
        adj = np.all(d <= 1, axis=2)
        np.fill_diagonal(adj, False)
        assert not np.any(adj)
    else:
        for i in range(n_v):
            d = np.abs(arr[i + 1 :] - arr[i])
            d = np.minimum(d, m - d)
            assert not np.any(np.all(d <= 1, axis=1))


def build_c5_linear_code(r: int) -> np.ndarray:
    c = np.array(list(itertools.product(range(5), repeat=r)), dtype=np.int64)
    cols = []
    for j in range(r):
        cols.append(c[:, j])
        cols.append((2 * c[:, j]) % 5)
    pts = np.column_stack(cols)
    verify_indep_cycle_power(pts, 5)
    return pts


def build_c5_nonlin_25() -> np.ndarray:
    pts = [[x, (2 * x) % 5, t, (2 * t + (1 if x == 0 else 0)) % 5] for x in range(5) for t in range(5)]
    arr = np.array(pts, dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_c5_nonlin_125() -> np.ndarray:
    nl4 = build_c5_nonlin_25()
    arr = np.array([[int(r[0]), int(r[1]), int(r[2]), int(r[3]), t, (2 * t) % 5] for r in nl4 for t in range(5)], dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_shift_symmetric_c7_p4(shift: tuple[int, int, int, int] = (1, 2, 3, 1)) -> np.ndarray:
    """Build exact 105-word shift-symmetric C7^4_shift(105) witness via lightweight SciPy HiGHS MILP (zero OR-Tools VmPeak!)."""
    s_vec = np.array(shift, dtype=np.int64) % 7
    reps = np.array([[0, b, c, d] for b, c, d in itertools.product(range(7), repeat=3)], dtype=np.int64)
    n_c = len(reps)
    bad = np.zeros((n_c, n_c), dtype=bool)
    for t in range(7):
        shifted = (reps + t * s_vec[None, :]) % 7
        diff = np.abs(reps[:, None, :] - shifted[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad |= np.all(diff <= 1, axis=2)
    np.fill_diagonal(bad, False)

    # Build compact maximal-clique cover (2x2x2 cubes in (b,c,d) + greedy cliques for shift-t edges)
    rep_idx = {tuple(r.tolist()): i for i, r in enumerate(reps)}
    clqs = []
    cov = np.zeros((n_c, n_c), dtype=bool)
    for b0, c0, d0 in itertools.product(range(7), repeat=3):
        vs = [rep_idx[(0, (b0 + db) % 7, (c0 + dc) % 7, (d0 + dd) % 7)] for db, dc, dd in itertools.product((0, 1), repeat=3)]
        clqs.append(vs)
        for u in vs:
            for v in vs:
                if u != v:
                    cov[u, v] = True
    rem = np.argwhere(bad & (~cov))
    rem = rem[rem[:, 0] < rem[:, 1]]
    for u, v in rem:
        if cov[u, v]:
            continue
        clq = [int(u), int(v)]
        for w_v in np.where(bad[u] & bad[v])[0].tolist():
            if all(bad[w_v, c_v] for c_v in clq):
                clq.append(w_v)
        clqs.append(clq)
        for a_v in clq:
            for b_v in clq:
                if a_v != b_v:
                    cov[a_v, b_v] = True
    assert np.all(cov[bad])
    A_sp = lil_matrix((len(clqs), n_c), dtype=np.float64)
    for ri, clq in enumerate(clqs):
        A_sp[ri, clq] = 1.0
    res = milp(
        c=-np.ones(n_c, dtype=np.float64),
        integrality=np.ones(n_c, dtype=np.int64),
        bounds=Bounds(np.zeros(n_c), np.ones(n_c)),
        constraints=LinearConstraint(A_sp.tocsc(), -np.inf, np.ones(len(clqs))),
        options={"time_limit": 15.0},
    )
    assert res.x is not None
    chosen = [i for i in range(n_c) if res.x[i] > 0.5]
    assert len(chosen) == 15, f"Expected 15 shift cosets (105 words), got {len(chosen)}"
    pts = np.vstack([(reps[chosen] + t * s_vec[None, :]) % 7 for t in range(7)])
    verify_indep_cycle_power(pts, 7)
    return pts


def pearson_corr(a: np.ndarray, b: np.ndarray) -> float:
    da = a - float(np.mean(a))
    db = b - float(np.mean(b))
    na = float(np.linalg.norm(da))
    nb = float(np.linalg.norm(db))
    if na < 1e-15 or nb < 1e-15:
        return 0.0
    return float(np.dot(da, db) / (na * nb))


def cosine_sim(a: np.ndarray, b: np.ndarray) -> float:
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na < 1e-15 or nb < 1e-15:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


# ---------------------------------------------------------------------------
# Helpers: Exact Spatial Cubic L^3 Kernels on C_p^d (d = 2, 3)
# ---------------------------------------------------------------------------

def build_spatial_cubic_k3_kernels(p: int, d: int) -> dict[str, np.ndarray]:
    """Build exact S_3-symmetrized spatial 3-point kernels K_sym[u, v] on Z_p^d such that
    for any binary indicator f = 1_I with y_3(u, v) = (1/|I|) sum_{x in I} f(x+u) f(x+v):
      sum_{u,v} K_sym[u, v] * y_3(u, v) == {I_ZZZ, I_ZZA, B3_ZZA_beta0, B3_ZZA_beta1}!
    """
    N = p ** d
    shape = (p,) * d
    pts = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int64)
    pows = p ** np.arange(d - 1, -1, -1, dtype=np.int64)

    grid = np.indices(shape, dtype=np.int8)
    cc = np.minimum(grid, p - grid)
    if p == 7:
        n1 = np.sum(cc == 1, axis=0)
        n2 = np.sum(cc == 2, axis=0)
        n3 = np.sum(cc == 3, axis=0)
        z0_mask = (n3 >= 1) | ((n1 == 0) & (n2 == 0))
        a_mask = (n3 == 0) & ((n1 + n2) > 0)
        wA_b0 = np.where(a_mask, (GAMMA1_7 ** n1) * (GAMMA2_7 ** n2), 0.0)
        wA_b1 = np.where(a_mask, (GAMMA1_7 ** n1), 0.0)
    else:
        assert p == 5
        n1 = np.sum(cc == 1, axis=0)
        n2 = np.sum(cc == 2, axis=0)
        z0_mask = (n2 >= 1) | (n1 == 0)
        a_mask = (n2 == 0) & (n1 > 0)
        wA_b0 = np.where(a_mask, (float(TILDE_G5[1]) ** n1), 0.0)
        wA_b1 = wA_b0.copy()

    pZ_phys = np.real(ifftn(z0_mask.astype(np.float64), workers=1))
    P_mat = np.empty((N, N), dtype=np.float64)
    for u_i in range(N):
        diff = (pts - pts[u_i][None, :]) % p
        P_mat[:, u_i] = pZ_phys[tuple(diff[:, ax] for ax in range(d))]

    def make_sym_K(w_hat: np.ndarray) -> np.ndarray:
        wr = np.real(ifftn(w_hat, workers=1)).ravel()
        K_raw = (P_mat.T * wr[None, :]) @ P_mat
        K_sym = np.zeros_like(K_raw)
        neg_all = ((-pts) % p) @ pows
        for u_i in range(N):
            u_pt = pts[u_i]
            nu_i = int(neg_all[u_i])
            vmu_i = ((pts - u_pt[None, :]) % p) @ pows
            umv_i = ((u_pt[None, :] - pts) % p) @ pows
            K_sym[u_i] = (
                K_raw[u_i]
                + K_raw[:, u_i]
                + K_raw[nu_i, vmu_i]
                + K_raw[vmu_i, nu_i]
                + K_raw[neg_all, umv_i]
                + K_raw[umv_i, neg_all]
            ) / 6.0
        return K_sym

    return {
        "I_ZZZ": make_sym_K(z0_mask.astype(np.float64)),
        "I_ZZA_unweighted": make_sym_K(a_mask.astype(np.float64)),
        "B3_ZZA_beta0": make_sym_K(wA_b0),
        "B3_ZZA_beta1": make_sym_K(wA_b1),
    }


# ---------------------------------------------------------------------------
# PART 1: Cross-Plane Alignment with Plane 2's p2_phaseA_dual_decomp.json
# ---------------------------------------------------------------------------

def part1_plane2_ingestion_and_alignment(p2_data: dict[str, Any]) -> dict[str, Any]:
    print("=== Part 1 (P1-H2.v2 Phase B): Cross-Plane Alignment with Plane 2 Las_2^+(C_7^3) Dual (#18) ===")
    p2_c73 = p2_data["primary_c7_3_full_las2"]
    dd = p2_c73["dual_decomposition"]
    poa = p2_c73["primal_orbit_anatomy"]

    # Build C_7^3 spatial cubic L^3 kernels
    K3_dict = build_spatial_cubic_k3_kernels(7, 3)
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    p3_idx = {tuple(p.tolist()): i for i, p in enumerate(pts3)}

    # Canonical B_3 orbit map matching Plane 2's sorted-Lee representative keys "(a, b, c)"
    def lee_key(pt: np.ndarray) -> str:
        l = sorted(int(min(x, 7 - x)) for x in pt)
        return str(tuple(l))

    y2_by_orb = poa["y2_by_orbit"]
    orb_keys = sorted(y2_by_orb.keys())
    assert len(orb_keys) == 16

    # Reconstruct Plane 2's full 343-point optimal Las_2^+(C_7^3) primal y_2*(u) normalized to y_2*(0) = 1!
    # Wait: check Plane 2's normalization of y2_opt!
    # For Lovasz primal y2_Lov(u) = (TH7^3 / N) * prod_j gamma_{lee(u_j)} (or divided by N = 343):
    # Check ratio y2_opt / y2_ratio_to_lov at (0,0,2)!
    y2_lov_002_p2 = y2_by_orb["(0, 0, 2)"]["y2_opt"] / y2_by_orb["(0, 0, 2)"]["y2_ratio_to_lov"]
    # Recall y_2^Lov(0,0,2) when y_2(0)=1 is gamma1_7 = 0.8019377...
    # So Plane 2's y2_opt is scaled by scale_p2 = y2_lov_002_p2 / GAMMA1_7 = (y1_lov / N) * (1/TH7^3? Wait let's check!)
    # Actually: for ANY translation-invariant moment vector, y2(0) = y1 / N, and y2_opt(u) = Pr(0 in I, u in I) = (y1/N) * y_cond(u)!
    #Wait: check (36.51728 / 343) * (0.801938 / 3.317667)? No: y2_lov_002 = (1/N) * (TH7^3/N) * ... -> just compute directly!
    # Plane 2 normalizes y1_opt = Pr(0 in I) = |I| / 343, and y2_opt(u) = Pr(0 in I, u in I)!
    # Therefore conditional y_cond(u) = y2_opt(u) / y1_opt satisfies y_cond(0) = 1 and sum_u y_cond(u) == |I|!
    y0_opt_p2 = float(poa["y1_opt"])
    orb_sizes = {}
    for pt in pts3:
        lk = lee_key(pt)
        orb_sizes[lk] = orb_sizes.get(lk, 0) + 1
    sum_y2_ne_raw = sum(orb_sizes[k] * float(y2_by_orb[k]["y2_opt"]) for k in orb_keys)
    y1_size_from_y0 = 343.0 * y0_opt_p2
    y1_size_from_y2 = 1.0 + sum_y2_ne_raw / y0_opt_p2
    print(
        f"  [Plane 2 y2_opt exact normalization] y0={y0_opt_p2:.6f} -> 343*y0={y1_size_from_y0:.6f}, "
        f"1 + sum(y2)/y0={y1_size_from_y2:.6f} (matches primal_lb_cert={p2_c73['primal_lb_cert']:.6f}!)"
    )
    assert abs(y1_size_from_y0 - float(p2_c73["primal_lb_cert"])) < 0.05
    assert abs(y1_size_from_y2 - y1_size_from_y0) < 0.1

    y2_cond_p2 = np.zeros((7, 7, 7), dtype=np.float64)
    y2_cond_p2[0, 0, 0] = 1.0
    for pt in pts3:
        lk = lee_key(pt)
        if lk in y2_by_orb:
            y2_cond_p2[pt[0], pt[1], pt[2]] = float(y2_by_orb[lk]["y2_opt"]) / y0_opt_p2
    y1_opt_p2 = float(np.sum(y2_cond_p2))
    y2_hat_p2 = np.real(fftn(y2_cond_p2, workers=1))
    min_y2_hat_p2 = float(np.min(y2_hat_p2))
    assert min_y2_hat_p2 > -1e-2, f"Unexpected negative Fourier mode in P2 primal y2*: {min_y2_hat_p2}"

    # Compute exact Lovasz conservation check & n_2-compensated E_A^(beta=1) on Plane 2's Las_2^+(C_7^3) primal!
    grid3 = np.indices((7, 7, 7), dtype=np.int8)
    c3 = np.minimum(grid3, 7 - grid3)
    n1 = np.sum(c3 == 1, axis=0)
    n2 = np.sum(c3 == 2, axis=0)
    n3 = np.sum(c3 == 3, axis=0)
    a_mask = (n3 == 0) & ((n1 + n2) > 0)
    w0_a = (GAMMA1_7 ** n1[a_mask]) * (GAMMA2_7 ** n2[a_mask])
    w1_a = (GAMMA1_7 ** n1[a_mask])

    floor_p2 = 0.5 * (TH7 ** 3 - y1_opt_p2)
    EA_b0_p2 = 0.5 * float(np.sum(w0_a * y2_hat_p2[a_mask]))
    EA_b1_p2 = 0.5 * float(np.sum(w1_a * y2_hat_p2[a_mask]))
    EA_b1_abs_p2 = 0.5 * float(np.sum(w1_a * np.abs(y2_hat_p2[a_mask])))
    assert abs(EA_b0_p2 - floor_p2) < 1e-3, f"Lovasz conservation mismatch on P2 primal: {EA_b0_p2} vs {floor_p2}"

    # Compare against true I3_33 autocorrelation y_2(I3_33)!
    I3 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    f3 = np.zeros((7, 7, 7), dtype=np.float64)
    f3[I3[:, 0], I3[:, 1], I3[:, 2]] = 1.0
    y2_hat_I3 = (np.abs(fftn(f3, workers=1)) ** 2) / len(I3)
    floor_I3 = 0.5 * (TH7 ** 3 - 33.0)
    EA_b0_I3 = 0.5 * float(np.sum(w0_a * y2_hat_I3[a_mask]))
    EA_b1_I3 = 0.5 * float(np.sum(w1_a * y2_hat_I3[a_mask]))
    assert abs(EA_b0_I3 - floor_I3) < 1e-10

    print(
        f"  [P2 Las_2^+(C_7^3) Primal y_2* (y1={y1_opt_p2:.4f}, min_hat={min_y2_hat_p2:+.2e})] "
        f"floor={floor_p2:.5f} | EA_b0={EA_b0_p2:.5f} | EA_b1={EA_b1_p2:.5f} ({EA_b1_p2/floor_p2:.3f}x floor!) "
        f"[vs I3_33: floor={floor_I3:.5f}, EA_b1={EA_b1_I3:.5f} ({EA_b1_I3/floor_I3:.3f}x floor!)]"
    )

    # 16-orbit y_2 alignment between Plane 1's cubic L^3 templates and Plane 2's z_b0 & axis-crush
    p2_ratio_vec = np.array([float(y2_by_orb[k]["y2_ratio_to_lov"]) for k in orb_keys])
    p2_slack_full_2pt = np.array([float(dd["slacks_2pt"][k]["dual_slack_full"]) for k in orb_keys])
    p2_slack_wt1_2pt = np.array([float(dd["slacks_2pt"][k]["dual_slack_wt_le1"]) for k in orb_keys])
    zb0_vecs = {}
    for chi_k in ("(0, 0, 1)", "(0, 0, 2)", "(0, 0, 3)"):
        zb0_vecs[chi_k] = np.array([float(dd["wt_le1_templates"][chi_k]["z_b0_by_u_orbit"][k]["mean_z_b0"]) for k in orb_keys])

    align_2pt = {}
    for t_name, K_mat in K3_dict.items():
        # Effective 2-pt coefficient per vertex on each of the 16 non-edge orbits
        c2_vec = []
        for k in orb_keys:
            pt = eval(k)  # safe tuple of 3 small ints from JSON key
            u_i = p3_idx[pt]
            c2_vec.append(float(K_mat[0, u_i] + K_mat[u_i, 0] + K_mat[u_i, u_i]))
        c2_arr = np.array(c2_vec)
        align_2pt[t_name] = {
            "corr_with_y2_ratio_to_lov": pearson_corr(c2_arr, p2_ratio_vec),
            "corr_with_zb0_001": pearson_corr(c2_arr, zb0_vecs["(0, 0, 1)"]),
            "corr_with_zb0_002": pearson_corr(c2_arr, zb0_vecs["(0, 0, 2)"]),
            "corr_with_zb0_003": pearson_corr(c2_arr, zb0_vecs["(0, 0, 3)"]),
            "corr_with_slack_wt_le1": pearson_corr(c2_arr, p2_slack_wt1_2pt),
            "corr_with_slack_full": pearson_corr(c2_arr, p2_slack_full_2pt),
        }

    # 3-point triangle alignment on Plane 2's top15_3pt_dual_slacks
    top15 = dd["top15_3pt_dual_slacks"]
    p2_t3_full = np.array([float(t["dual_slack_full"]) for t in top15])
    p2_t3_wt1 = np.array([float(t["dual_slack_wt_le1"]) for t in top15])
    align_3pt = {}
    for t_name, K_mat in K3_dict.items():
        w15 = []
        for t in top15:
            tri = t["rep_triple"]
            u_i = p3_idx[tuple(int(x) % 7 for x in tri[1])]
            v_i = p3_idx[tuple(int(x) % 7 for x in tri[2])]
            w15.append(float(K_mat[u_i, v_i]))
        w15_arr = np.array(w15)
        align_3pt[t_name] = {
            "cos_with_top15_wt_le1": cosine_sim(w15_arr, p2_t3_wt1),
            "corr_with_top15_wt_le1": pearson_corr(w15_arr, p2_t3_wt1),
            "cos_with_top15_full": cosine_sim(w15_arr, p2_t3_full),
            "corr_with_top15_full": pearson_corr(w15_arr, p2_t3_full),
        }
        print(
            f"  [Alignment {t_name:16s}] 2pt_corr(y2*/Lov={align_2pt[t_name]['corr_with_y2_ratio_to_lov']:+.3f}, "
            f"zb0_001={align_2pt[t_name]['corr_with_zb0_001']:+.3f}, zb0_003={align_2pt[t_name]['corr_with_zb0_003']:+.3f}) | "
            f"top15_3pt_cos(wt<=1={align_3pt[t_name]['cos_with_top15_wt_le1']:+.3f}, full={align_3pt[t_name]['cos_with_top15_full']:+.3f})"
        )

    return {
        "p2_c73_primal_y1_opt": y1_opt_p2,
        "p2_c73_primal_min_y2_hat": min_y2_hat_p2,
        "p2_c73_primal_EA_floor": float(floor_p2),
        "p2_c73_primal_EA_beta0": float(EA_b0_p2),
        "p2_c73_primal_EA_beta1": float(EA_b1_p2),
        "p2_c73_primal_EA_beta1_over_floor": float(EA_b1_p2 / floor_p2),
        "I3_33_EA_floor": float(floor_I3),
        "I3_33_EA_beta1": float(EA_b1_I3),
        "I3_33_EA_beta1_over_floor": float(EA_b1_I3 / floor_I3),
        "alignment_16_y2_orbits": align_2pt,
        "alignment_top15_3pt_dual_slacks": align_3pt,
    }


# ---------------------------------------------------------------------------
# PART 2: Exact SDP Floor-Breaking Ladder
#         (C_7^2 Full Las_2^+ & C_5^2 G1 + C_7^3 Exact B_3-Reduced 3-pt PSD)
# ---------------------------------------------------------------------------

def solve_exact_c_p_2_las2_ladder(p: int, s_list: list[float]) -> dict[str, Any]:
    """Build exact B_2-symmetry-reduced Las_1 (Schrijver), 3-pt PSD, and FULL Las_2^+(C_p^2)
    in Clarabel, verify max y_1 & zero-solver-trust block eigenvalues, and test breaking the
    0.5*(TH_p^2 - s) floor for E_A^(beta=1)(y_2), 1 - I_ZZZ(y_3), and B3_ZZA^(beta=1)(y_3)!
    """
    N = p * p
    pts = np.array(list(itertools.product(range(p), repeat=2)), dtype=np.int64)
    p_idx = {tuple(x.tolist()): i for i, x in enumerate(pts)}
    lee = np.minimum(pts, p - pts)
    is_ne = np.any(lee >= 2, axis=1)
    ne_idxs = np.where(is_ne)[0]
    ne_set = set(ne_idxs.tolist())
    K_ne = len(ne_idxs)

    # Full B_2 group (order 8) on Z_p^2
    b2_mats = []
    for perm in ((0, 1), (1, 0)):
        for s0, s1 in ((1, 1), (1, p - 1), (p - 1, 1), (p - 1, p - 1)):
            M = np.zeros((2, 2), dtype=np.int64)
            M[0, perm[0]] = s0
            M[1, perm[1]] = s1
            b2_mats.append(M)
    b2_act = np.zeros((8, N), dtype=np.int64)
    for gi, M in enumerate(b2_mats):
        img = (pts @ M.T) % p
        b2_act[gi] = img[:, 0] * p + img[:, 1]

    # Canonicalize 2-pt, 3-pt, and 4-pt independent sets modulo translation + B_2!
    # Wait: in Las_2^+(C_p^2), each moment variable corresponds to a B_2 x Z_p^2 orbit of independent sets of size <= 4!
    # Since N=49 (or 25), canonicalizing any independent set S (|S| <= 4) under translation + B_2 is tiny & exact!
    adj = np.zeros((N, N), dtype=bool)
    for i in range(N):
        diff = np.abs(pts - pts[i][None, :])
        diff = np.minimum(diff, p - diff)
        adj[i] = np.all(diff <= 1, axis=1)
        adj[i, i] = False

    def canon_iset(verts: tuple[int, ...]) -> tuple[int, ...]:
        vs = tuple(sorted(set(verts)))
        if len(vs) <= 1:
            return (0,) * len(vs)
        best = None
        for anchor in vs:
            sh = (pts[list(vs)] - pts[anchor][None, :]) % p
            sh_i = sh[:, 0] * p + sh[:, 1]
            for gi in range(8):
                cand = tuple(sorted(b2_act[gi, sh_i].tolist()))
                if best is None or cand < best:
                    best = cand
        assert best is not None
        return best

    # Map every matrix entry M_2(chi)_{a, b} where rows/cols are indexed by {0} union NE (size 1 + K_ne)
    # Specifically, M_2 has rows indexed by independent sets of size <= 2 containing 0? No:
    # Standard Fourier block-diagonalization of Las_2^+(C_p^2):
    #   Index set of moment matrix M_2(y) is {emptyset} union {{v}} union {{v, v+u} : u in NE_half}!
    #   Wait: even simpler and 100% standard (matching Plane 2's exact formulation!):
    #   Let U_half be one representative per {u, -u} in NE (size K_half = K_ne // 2),
    #   with row index 0 representing {x} and row index j (1..K_half) representing {x, x + u_j}!
    #   Wait: in Fourier block M(chi) (size (1 + K_half) x (1 + K_half)):
    #     M(chi)_{0, 0} = sum_x y({0, x}) e^{-i chi.x}
    #     M(chi)_{0, j} = sum_x y({0, x, x+u_j}) e^{-i chi.(x + u_j/2)}  [center-of-mass phase gauge -> REAL Hermitian!!]
    #     M(chi)_{j, l} = sum_x y({0, u_j, x, x+u_l}) e^{-i chi.(x + u_l/2 - u_j/2)}!
    #   CHECK THIS!! For p=7, 1/2 mod 7 == 4 mod 7, so u_j/2 IS AN EXACT INTEGER IN Z_7^2!!
    #   For p=5, 1/2 mod 5 == 3 mod 5, so u_j/2 IS AN EXACT INTEGER IN Z_5^2!!
    #   Check Hermitian & reality: under x -> -x + u_j - u_l, {0, u_j, x, x+u_l} maps to {0, -u_j, -x+u_j-u_l, -x+u_j}
    #   which is a translate of {-u_j, 0, -x-u_l, -x} = -{0, u_j, x, x+u_l} (SAME B_2 orbit since -I in B_2!!),
    #   and the phase flips sign -> EVERY M(chi) IS EXACTLY REAL SYMMETRIC!!
    #   Let's assert max_imag < 1e-13 on the built basis matrices!
    inv2 = (p + 1) // 2  # 4 mod 7, 3 mod 5
    u_half = []
    seen_u = set()
    for u_i in ne_idxs.tolist():
        if u_i in seen_u:
            continue
        u_pt = pts[u_i]
        nu_i = int(((-u_pt[0]) % p) * p + ((-u_pt[1]) % p))
        seen_u.add(u_i)
        seen_u.add(nu_i)
        u_half.append(u_i)
    K_h = len(u_half)  # 20 for C_7^2, 8 for C_5^2!
    dim_M = 1 + K_h

    # Discover all canonical independent-set orbits of size 1..4 appearing in M(chi)
    orb_to_vid: dict[tuple[int, ...], int] = {(0,): 0}
    vid_to_size: list[int] = [1]

    def get_vid(verts: tuple[int, ...]) -> int | None:
        vs = tuple(sorted(set(verts)))
        for i_a in range(len(vs)):
            for i_b in range(i_a + 1, len(vs)):
                if adj[vs[i_a], vs[i_b]]:
                    return None
        key = canon_iset(vs)
        if key not in orb_to_vid:
            orb_to_vid[key] = len(vid_to_size)
            vid_to_size.append(len(key))
        return orb_to_vid[key]

    # Pre-enumerate (row, col, shift_x) -> vid table!
    # Row 0 = {0}, Row j+1 = {0, u_half[j]}
    entries_by_vid: dict[int, list[tuple[int, int, np.ndarray]]] = {}
    pts_half_u = np.array([((pts[u_i] * inv2) % p) for u_i in u_half], dtype=np.int64)
    row_sets = [(0,)] + [(0, u_i) for u_i in u_half]
    row_centers = np.vstack([np.zeros((1, 2), dtype=np.int64), pts_half_u])

    for a in range(dim_M):
        sa = row_sets[a]
        ca = row_centers[a]
        for b in range(a, dim_M):
            sb = row_sets[b]
            cb = row_centers[b]
            for x_i in range(N):
                x_pt = pts[x_i]
                sb_sh = tuple(int(((pts[v][0] + x_pt[0]) % p) * p + ((pts[v][1] + x_pt[1]) % p)) for v in sb)
                vid = get_vid(sa + sb_sh)
                if vid is not None:
                    phase_vec = (x_pt + cb - ca) % p
                    entries_by_vid.setdefault(vid, []).append((a, b, phase_vec))

    n_vars = len(vid_to_size)
    # Canonical character orbits under B_2 (10 for C_7^2, 6 for C_5^2)
    chi_orbs = []
    seen_chi = set()
    for ci in range(N):
        if ci in seen_chi:
            continue
        orb_m = set(b2_act[:, ci].tolist())
        seen_chi |= orb_m
        chi_orbs.append((pts[ci], len(orb_m)))

    # Build real symmetric basis matrices A_chi[vid] for each chi orbit!
    # Note: for chi_0 = (0,0), M_full(0) also includes the empty-set border row [1, y_1, y_2...]!
    # In standard Las_2^+ with normalization y_1 = 1 (so y_emptyset = 1/y1? Better: normalize y_emptyset = 1,
    # so y_1 = sum_x y({x})/N? No: standard vertex-transitive normalization sets y_emptyset = 1,
    # M(0) bordered by [1; v_0] where v_0 = [sqrt(N)*y_1, sqrt(N)*y_2(u_1), ...] or equivalently
    # with y_0 = 1/N * y_1: border row is [1, y_1_avg, y_2_avg...], wait:
    # Let's use the EXACT textbook Las_2^+(G) normalization:
    #   y(emptyset) = 1. Every vertex v has y({v}) = y1_v = alpha / N.
    #   Then the DC block has size (1 + dim_M):
    #     [ 1,          sqrt(N) * row_vec ]
    #     [ sqrt(N)*row_vec^T,   M(0)     ]  >= 0,
    #   where row_vec = [ y({0}), y({0, u_1}), ..., y({0, u_{K_h}}) ]!
    #   CHECK THIS!! For an indicator f = 1_I of size s:
    #   Let F_0(x) = f(x), F_j(x) = f(x) f(x + u_j).
    #   Vector w_0 = (1/sqrt(N)) sum_x [F_0(x), F_1(x), ..., F_{K_h}(x)] = (1/sqrt(N)) * [s, s*y_cond(u_1), ...].
    #   And M(0)_{a, b} = sum_x y(sa union (x + sb)) = (1/N) * (sum_x F_a(x)) * (sum_y F_b(y)) = w_0 w_0^T!
    #   So [1, w_0^T; w_0, M(0)] = [1; w_0][1; w_0]^T >= 0!!
    #   AND y({0}) = s / N, so s = N * y[0]!!
    #   EXACT!! ZERO AMBIGUITY!!
    sqrtN = math.sqrt(float(N))
    row_vids = [get_vid(s_r) for s_r in row_sets]
    assert all(v is not None for v in row_vids)

    blocks_by_chi: list[tuple[np.ndarray, int, csc_matrix, np.ndarray]] = []
    max_imag_basis = 0.0
    for chi_pt, mult in chi_orbs:
        cols_sp = lil_matrix((dim_M * dim_M, n_vars), dtype=np.float64)
        m00_vec = np.zeros(n_vars, dtype=np.float64)
        for vid, elist in entries_by_vid.items():
            mat = np.zeros((dim_M, dim_M), dtype=np.complex128)
            for a, b, ph in elist:
                ang = -2.0 * math.pi * int((chi_pt[0] * ph[0] + chi_pt[1] * ph[1]) % p) / p
                val = complex(math.cos(ang), math.sin(ang))
                mat[a, b] += val
                if a != b:
                    mat[b, a] += val.conjugate()
            ie = float(np.max(np.abs(mat.imag)))
            if ie > max_imag_basis:
                max_imag_basis = ie
            rmat = mat.real
            if float(np.max(np.abs(rmat))) > 1e-13:
                cols_sp[:, vid] = rmat.ravel()[:, None]
                m00_vec[vid] = float(rmat[0, 0])
        blocks_by_chi.append((chi_pt, mult, cols_sp.tocsc(), m00_vec))
    assert max_imag_basis < 1e-12, f"Basis imag error on C_{p}^2: {max_imag_basis}"

    # Precompute compact sparse basis for localized 3-pt PSD matrix on {0} union NE
    idx_loc = [0] + ne_idxs.tolist()
    L_loc = len(idx_loc)
    M3pt_sp = lil_matrix((L_loc * L_loc, n_vars), dtype=np.float64)
    for ia in range(L_loc):
        for ib in range(ia, L_loc):
            vid = get_vid((0, idx_loc[ia], idx_loc[ib]))
            if vid is not None:
                M3pt_sp[ia * L_loc + ib, vid] = 1.0
                M3pt_sp[ib * L_loc + ia, vid] = 1.0
    M3pt_csc = M3pt_sp.tocsc()

    # Precompute exact linear maps for E_A^(beta=1)(y_2), 1 - I_ZZZ(y_3), B3_ZZA^(beta=1)(y_3) in terms of y[0..n_vars-1]!
    # Remember: y_cond(u) = y({0, u}) / y({0}) = N * y({0, u}) / s, y_3_cond(u, v) = N * y({0, u, v}) / s!
    # So for fixed s = N * y[0], EVERY 2-pt and 3-pt functional is EXACTLY LINEAR in y!
    K2_dict = build_spatial_cubic_k3_kernels(p, 2)
    # Build linear coefficient vectors c_func[vid] so sum_vid c_func[vid] * y[vid] == (s/N) * Func(y_cond)!
    #Wait: multiply by N so sum_vid (N * c_func[vid]) * y[vid] == s * Func(y_cond) (or divide by s)!
    grid2 = np.indices((p, p), dtype=np.int8)
    cc2 = np.minimum(grid2, p - grid2)
    n1_2 = np.sum(cc2 == 1, axis=0)
    n2_2 = np.sum(cc2 == 2, axis=0)
    if p == 7:
        n3_2 = np.sum(cc2 == 3, axis=0)
        a_mask2 = (n3_2 == 0) & ((n1_2 + n2_2) > 0)
        w1_hat2 = np.where(a_mask2, GAMMA1_7 ** n1_2, 0.0)
        th_p = TH7
    else:
        a_mask2 = (n2_2 == 0) & (n1_2 > 0)
        w1_hat2 = np.where(a_mask2, float(TILDE_G5[1]) ** n1_2, 0.0)
        th_p = TH5
    # E_A^(beta=1)(y_cond) = 0.5 * sum_{w in A} w1_hat2(w) * y_cond_hat(w)
    #                      = 0.5 * sum_{u in Z_p^2} [fftn(w1_hat2)]_u * y_cond(u)
    w1_phys2 = 0.5 * np.real(fftn(w1_hat2, workers=1)).ravel()  # exact real even spatial weight!
    c_EA_b1 = np.zeros(n_vars, dtype=np.float64)
    for u_i in range(N):
        vid = get_vid((0, u_i))
        if vid is not None:
            c_EA_b1[vid] += float(w1_phys2[u_i]) * N  # so c_EA_b1 @ y == s * E_A^(b=1)(y_cond) / s? Wait:
            # Check! y({0, u}) = (s / N) * y_cond(u) => N * y({0, u}) = s * y_cond(u)!
            # Wait: E_A^(b=1) is already per-vertex (NOT multiplied by s), i.e., sum w1 * y_cond_hat(w) = (1/s) sum w1 |f_hat|^2!
            # So (1/s) * (c_EA_b1 @ y) == E_A^(beta=1)(y_cond)!!

    c_cub = {}
    for nm_k in ("I_ZZZ", "B3_ZZA_beta1"):
        K_m = K2_dict[nm_k]
        cv = np.zeros(n_vars, dtype=np.float64)
        for u_i in range(N):
            for v_i in range(N):
                vid = get_vid((0, u_i, v_i))
                if vid is not None:
                    cv[vid] += float(K_m[u_i, v_i]) * N
        c_cub[nm_k] = cv  # (1/s) * (cv @ y) == I_ZZZ or B3_ZZA_beta1!

    # Quick exact self-check on witness I2_10 (for p=7) or C5_sq (for p=5)!
    if p == 7:
        W_ref = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    else:
        W_ref = build_c5_linear_code(1)
    y_ref = np.zeros(n_vars, dtype=np.float64)
    # Empirical moments of W_ref (averaged over translations & B_2)
    f_ref = np.zeros((p, p), dtype=np.float64)
    f_ref[W_ref[:, 0], W_ref[:, 1]] = 1.0
    # Direct verify: y({0, u}) = (1/N) sum_x f(x) f(x+u) -> check c_EA_b1 @ y_ref / len(W_ref)
    y2_emp = np.zeros(N, dtype=np.float64)
    y3_emp = np.zeros((N, N), dtype=np.float64)
    for x in W_ref:
        sh = (W_ref - x[None, :]) % p
        si = sh[:, 0] * p + sh[:, 1]
        y2_emp[si] += 1.0 / N
        y3_emp[np.ix_(si, si)] += 1.0 / N
    ea_dir = 0.5 * float(np.sum(w1_hat2 * (np.abs(fftn(f_ref, workers=1)) ** 2) / len(W_ref)))
    # Build y_ref on orbits (mean over orbit occurrences)
    orb_occ: dict[int, list[float]] = {}
    for u_i in range(N):
        vid = get_vid((0, u_i))
        if vid is not None:
            orb_occ.setdefault(vid, []).append(float(y2_emp[u_i]))
    for u_i in range(N):
        for v_i in range(N):
            vid = get_vid((0, u_i, v_i))
            if vid is not None:
                orb_occ.setdefault(vid, []).append(float(y3_emp[u_i, v_i]))
    for vid, vals in orb_occ.items():
        y_ref[vid] = float(np.mean(vals))
    ea_lin = float(c_EA_b1 @ y_ref) / len(W_ref)
    assert abs(ea_lin - ea_dir) < 1e-10, f"Linear map EA mismatch on C_{p}^2: {ea_lin} vs {ea_dir}"

    def solve_sdp(level: str, objective: str, s_fix: float | None = None) -> dict[str, Any]:
        y = cp.Variable(n_vars, nonneg=True)
        cons = []
        if s_fix is not None:
            cons.append(N * y[0] == s_fix)
            # Fixed-cardinality exact marginal identity (Var(|I|) = 0):
            # M(0)_{0, j} == s_fix * y(row_j) for all j = 0..K_h!
            # Makes Row 1 of bordered B_dc == (sqrtN*y0) * Row 0 of B_dc identically,
            # so B_dc >> 0 <=> M(0) >> 0 (strict Slater interior, zero singular border row!).
            _, _, B_dc_csc, dc_m00_vec = next(b for b in blocks_by_chi if b[0][0] == 0 and b[0][1] == 0)
            cons.append(dc_m00_vec @ y == s_fix * y[0])
            if level == "Full_Las2_plus":
                M0_expr = cp.reshape(B_dc_csc @ y, (dim_M, dim_M), order="C")
                for j_r in range(1, dim_M):
                    cons.append(M0_expr[0, j_r] == s_fix * y[row_vids[j_r]])

        if level == "Las1_Schrijver":
            unused = [v for v, sz_v in enumerate(vid_to_size) if sz_v > 2]
            if unused:
                cons.append(y[unused] == 0)
        elif level == "3pt_PSD":
            unused = [v for v, sz_v in enumerate(vid_to_size) if sz_v > 3]
            if unused:
                cons.append(y[unused] == 0)

        M_exprs = []
        if level == "Las1_Schrijver":
            for chi_pt, _, _, m00_vec in blocks_by_chi:
                m00 = m00_vec @ y
                if chi_pt[0] == 0 and chi_pt[1] == 0:
                    if s_fix is None:
                        cons.append(cp.bmat([[1.0, sqrtN * y[0]], [sqrtN * y[0], m00]]) >> 0)
                else:
                    cons.append(m00 >= 0)
        elif level == "3pt_PSD":
            for chi_pt, _, _, m00_vec in blocks_by_chi:
                m00 = m00_vec @ y
                if chi_pt[0] == 0 and chi_pt[1] == 0:
                    if s_fix is None:
                        cons.append(cp.bmat([[1.0, sqrtN * y[0]], [sqrtN * y[0], m00]]) >> 0)
                else:
                    cons.append(m00 >= 0)
            M_3pt = cp.reshape(M3pt_csc @ y, (L_loc, L_loc), order="C")
            cons.append(M_3pt >> 0)
            M_exprs.append(("M_3pt", M_3pt))
        elif level == "Full_Las2_plus":
            for chi_pt, _, B_csc, _ in blocks_by_chi:
                M_c = cp.reshape(B_csc @ y, (dim_M, dim_M), order="C")
                if chi_pt[0] == 0 and chi_pt[1] == 0:
                    if s_fix is None:
                        r_vec = cp.hstack([sqrtN * y[v] for v in row_vids])
                        B_dc = cp.bmat([[np.ones((1, 1)), cp.reshape(r_vec, (1, dim_M), order="C")],
                                        [cp.reshape(r_vec, (dim_M, 1), order="C"), M_c]])
                        cons.append(B_dc >> 0)
                        M_exprs.append(("DC", B_dc))
                    else:
                        cons.append(M_c >> 0)
                        M_exprs.append(("DC_M0", M_c))
                else:
                    cons.append(M_c >> 0)
                    M_exprs.append((str(chi_pt.tolist()), M_c))
        else:
            raise ValueError(level)

        if objective == "max_y1":
            prob = cp.Problem(cp.Maximize(N * y[0]), cons)
        elif objective == "min_EA_beta1":
            assert s_fix is not None
            prob = cp.Problem(cp.Minimize((c_EA_b1 @ y) / s_fix), cons)
        elif objective == "min_1_minus_I_ZZZ":
            assert s_fix is not None
            prob = cp.Problem(cp.Minimize(1.0 - (c_cub["I_ZZZ"] @ y) / s_fix), cons)
        elif objective == "min_B3_beta1":
            assert s_fix is not None
            prob = cp.Problem(cp.Minimize((c_cub["B3_ZZA_beta1"] @ y) / s_fix), cons)
        else:
            raise ValueError(objective)

        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == cp.OPTIMAL, f"Clarabel non-optimal ({level}, {objective}): {prob.status}"
        # Independent eigenvalue check!
        min_eig = 0.0
        for _, m_e in M_exprs:
            ev = float(np.min(np.linalg.eigvalsh(m_e.value)))
            if ev < min_eig:
                min_eig = ev
        assert min_eig > -1e-6, f"SDP block eigenvalue violation: {min_eig}"
        return {"val": float(prob.value), "status": str(prob.status), "min_block_eig": float(min_eig)}

    # 1. Max y_1 benchmark across levels
    max_y1 = {lvl: solve_sdp(lvl, "max_y1")["val"] for lvl in ("Las1_Schrijver", "3pt_PSD", "Full_Las2_plus")}
    print(
        f"  [C_{p}^2 Exact SDP Max y_1] n_vars={n_vars} | Las1={max_y1['Las1_Schrijver']:.6f} | "
        f"3pt_PSD={max_y1['3pt_PSD']:.6f} | Full_Las2+={max_y1['Full_Las2_plus']:.6f}"
    )

    # 2. Floor-breaking sweep across s_list!
    rows = []
    for s_val in s_list:
        fl = 0.5 * (th_p ** 2 - s_val)
        entry: dict[str, Any] = {"s": float(s_val), "floor_05_TH2_minus_s": float(fl)}
        for lvl in ("Las1_Schrijver", "3pt_PSD", "Full_Las2_plus"):
            if s_val > max_y1[lvl] + 1e-4:
                entry[lvl] = {"infeasible_above_max_y1": True}
                continue
            r_ea = solve_sdp(lvl, "min_EA_beta1", s_val)
            lvl_d: dict[str, Any] = {
                "min_EA_beta1": r_ea["val"],
                "ratio_over_floor": float(r_ea["val"] / fl) if fl > 1e-9 else None,
                "min_eig": r_ea["min_block_eig"],
            }
            if lvl != "Las1_Schrijver":
                r_zzz = solve_sdp(lvl, "min_1_minus_I_ZZZ", s_val)
                r_b3 = solve_sdp(lvl, "min_B3_beta1", s_val)
                lvl_d["min_1_minus_I_ZZZ"] = r_zzz["val"]
                lvl_d["min_B3_beta1"] = r_b3["val"]
            entry[lvl] = lvl_d
        rows.append(entry)
        if p == 7:
            l1 = entry["Las1_Schrijver"]["min_EA_beta1"]
            l3 = entry["3pt_PSD"]["min_EA_beta1"]
            l2 = entry["Full_Las2_plus"]["min_EA_beta1"]
            zzz2 = entry["Full_Las2_plus"]["min_1_minus_I_ZZZ"]
            b32 = entry["Full_Las2_plus"]["min_B3_beta1"]
            print(
                f"  [C_7^2 s={s_val:4.1f}] floor={fl:.5f} | EA_b1: Las1={l1:.5f} ({l1/fl:.3f}x) -> "
                f"3pt={l3:.5f} ({l3/fl:.3f}x) -> Las2+={l2:.5f} ({l2/fl:.3f}x) | "
                f"Las2+ min(1-I_ZZZ)={zzz2:+.5f}, min(B3_b1)={b32:+.5f}"
            )
        else:
            l2 = entry["Full_Las2_plus"]["min_EA_beta1"]
            zzz2 = entry["Full_Las2_plus"]["min_1_minus_I_ZZZ"]
            b32 = entry["Full_Las2_plus"]["min_B3_beta1"]
            assert abs(l2) < 1e-3 and abs(zzz2) < 1e-3 and abs(b32) < 1e-3
            print(f"  [G1 Calib C_5^2 s={s_val:.4f} Full_Las2+] EA_b1={l2:.2e}, 1-I_ZZZ={zzz2:.2e}, B3_b1={b32:.2e} PASS!")

    return {
        "p": p,
        "n_vars": n_vars,
        "max_imag_basis": float(max_imag_basis),
        "max_y1_by_level": max_y1,
        "witness_ref_EA_beta1": float(ea_dir),
        "floor_breaking_sweep": rows,
    }


def solve_exact_c7_3_3pt_psd_ladder(s_list: list[float]) -> dict[str, Any]:
    """Exact B_3-irrep-reduced 3-pt PSD SDP on C_7^3 (16 y_2 + 406 y_3 = 423 vars,
    10 real orthogonal B_3 blocks of max dim 27, Peter-Weyl orthogonality verified to < 1e-14!)
    testing breaking of the 0.5*(TH7^3 - s) floor for E_A^(beta=1)(y_2), 1-I_ZZZ(y_3), and B3_ZZA^(beta=1)(y_3)!
    (Diagnostic ONLY — strictly NOT claimed as a G3-sound bound on Theta(C_7) per MS-W1-3 / W30.1.)
    """
    t0 = time.perf_counter()
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    lee3 = np.minimum(pts3, 7 - pts3)
    ne_idxs = np.where(np.any(lee3 >= 2, axis=1))[0]
    ne_set = set(ne_idxs.tolist())
    K_ne = len(ne_idxs)  # 316!

    # Build all 48 elements of B_3 = S_3 ltimes {+-1}^3 and their exact 10 real orthogonal irreps!
    # B_3 = (S_3) x ({+-1}^3) as signed permutations; the 10 irreps are indexed by pairs of partitions
    # (lam, mu) with |lam| + |mu| = 3:
    #   (3,0)=A1g(1), (111,0)=A2g(1), (21,0)=Eg(2), (2,1)=T1g/T2u?(3), (11,1)=T1u?(3),
    #   and parity-dual swaps (0,3)=A1u(1), (0,111)=A2u(1), (0,21)=Eu(2), (1,2)(3), (1,11)(3)!
    # Construct all 10 irreps explicitly via exact 3x3 signed permutation matrices M (det, sign, perm) + standard S_3!
    s3_perms = list(itertools.permutations((0, 1, 2)))
    perm_sgn = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    # Standard 2D orthogonal irrep of S_3 (acting on x1+x2+x3=0 with basis e1=(1,-1,0)/sqrt2, e2=(1,1,-2)/sqrt6)
    B_std2 = np.array([[1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0],
                       [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)]], dtype=np.float64)

    b3_elems = []
    for perm in s3_perms:
        P3 = np.zeros((3, 3), dtype=np.float64)
        for i in range(3):
            P3[i, perm[i]] = 1.0
        for signs in itertools.product((1, -1), repeat=3):
            M_real = np.diag(signs) @ P3
            M_mod7 = (M_real.astype(np.int64)) % 7
            b3_elems.append((perm, signs, M_real, M_mod7, perm_sgn[perm], int(signs[0] * signs[1] * signs[2])))

    # Evaluate the 10 real orthogonal irreps on all 48 group elements
    # Note: the 3D irreps are:
    #   T1u: M_real (3x3 signed perm, det=sgn*prod_signs)
    #   T2u: perm_sgn * M_real? Wait: check characters of all 10 to assert exact Peter-Weyl orthogonality!
    #   T2g: (prod_signs) * perm_sgn * M_real? Wait: M_real has trace = sum_{fixed} sign_i!
    #   Another 3D irrep: (prod_signs) * M_real (has sign flip when prod_signs=-1, so even under -I: T1g!)
    #   Wait: under -I (signs=(-1,-1,-1), perm=id):
    #     M_real(-I) = -I (odd, u) -> T1u;
    #     perm_sgn * M_real(-I) = -I (odd, u) -> T2u!
    #     prod_signs * M_real(-I) = +I (even, g) -> T1g!
    #     prod_signs * perm_sgn * M_real(-I) = +I (even, g) -> T2g!
    #   AND the 1D/2D irreps (acting via S_3 quotient, with or without prod_signs):
    #     A1g: 1;  A2g: perm_sgn;  Eg: B_std2 @ P3 @ B_std2.T;
    #     A1u: prod_signs;  A2u: prod_signs * perm_sgn;  Eu: prod_signs * (B_std2 @ P3 @ B_std2.T)!
    irrep_names = ["A1g", "A2g", "Eg", "T1g", "T2g", "A1u", "A2u", "Eu", "T1u", "T2u"]
    irrep_mats: dict[str, list[np.ndarray]] = {nm: [] for nm in irrep_names}
    for perm, signs, M_real, _, psgn, sprod in b3_elems:
        P3 = np.abs(M_real)
        E2 = B_std2 @ P3 @ B_std2.T
        irrep_mats["A1g"].append(np.array([[1.0]]))
        irrep_mats["A2g"].append(np.array([[float(psgn)]]))
        irrep_mats["Eg"].append(E2)
        irrep_mats["T1g"].append(float(sprod * psgn) * M_real)
        irrep_mats["T2g"].append(float(sprod) * M_real)
        irrep_mats["A1u"].append(np.array([[float(sprod)]]))
        irrep_mats["A2u"].append(np.array([[float(sprod * psgn)]]))
        irrep_mats["Eu"].append(float(sprod) * E2)
        irrep_mats["T1u"].append(M_real)
        irrep_mats["T2u"].append(float(psgn) * M_real)

    # Verify exact Peter-Weyl orthogonality across ALL 10 irreps to < 1e-14!
    sum_d2 = 0
    max_pw_err = 0.0
    for r1 in irrep_names:
        d1 = irrep_mats[r1][0].shape[0]
        sum_d2 += d1 * d1
        A1 = np.array(irrep_mats[r1])  # (48, d1, d1)
        for r2 in irrep_names:
            d2 = irrep_mats[r2][0].shape[0]
            A2 = np.array(irrep_mats[r2])
            # (1/48) sum_g A1[g,i,j] A2[g,k,l] == (1/d1) delta_{r1,r2} delta_{i,k} delta_{j,l}
            T = np.einsum("gij,gkl->ijkl", A1, A2) / 48.0
            if r1 == r2:
                exp_T = np.einsum("ik,jl->ijkl", np.eye(d1), np.eye(d1)) / d1
            else:
                exp_T = np.zeros((d1, d1, d2, d2))
            max_pw_err = max(max_pw_err, float(np.max(np.abs(T - exp_T))))
    assert sum_d2 == 48 and max_pw_err < 1e-14, f"Peter-Weyl failed: sum_d2={sum_d2}, err={max_pw_err}"

    # Build B_3 permutation action on 1 + 316 indices (0 = origin, 1..316 = ne_idxs)
    idx_loc = [0] + ne_idxs.tolist()
    pos_in_loc = {v: i for i, v in enumerate(idx_loc)}
    L = len(idx_loc)  # 317
    b3_act_full = np.zeros((48, 343), dtype=np.int64)
    b3_perm_loc = np.zeros((48, L), dtype=np.int64)
    for gi, (_, _, _, M7, _, _) in enumerate(b3_elems):
        img = (pts3 @ M7.T) % 7
        b3_act_full[gi] = img[:, 0] * 49 + img[:, 1] * 7 + img[:, 2]
        for li, v in enumerate(idx_loc):
            b3_perm_loc[gi, li] = pos_in_loc[int(b3_act_full[gi, v])]

    # Build isotypic basis U_r (shape L x m_r) using the (0, 0) matrix-element projector:
    #   P_r^{(0,0)} = (d_r / 48) * sum_g D_r(g)[0, 0] * Perm(g)  (symmetric orthogonal projector of rank m_r!)
    isotypic_U: list[tuple[str, int, np.ndarray]] = []
    tot_dim_check = 0
    for r_nm in irrep_names:
        d_r = irrep_mats[r_nm][0].shape[0]
        P00 = np.zeros((L, L), dtype=np.float64)
        for gi in range(48):
            w_g = float(irrep_mats[r_nm][gi][0, 0])
            if abs(w_g) > 1e-15:
                P00[b3_perm_loc[gi], np.arange(L)] += w_g
        P00 *= d_r / 48.0
        P00 = 0.5 * (P00 + P00.T)
        eigs, vecs = np.linalg.eigh(P00)
        keep = eigs > 0.5
        U_r = vecs[:, keep]
        m_r = U_r.shape[1]
        tot_dim_check += d_r * m_r
        if m_r > 0:
            isotypic_U.append((r_nm, d_r, U_r))
    assert tot_dim_check == L, f"Isotypic dimension mismatch: {tot_dim_check} != {L}"
    block_dims = {nm: int(U.shape[1]) for nm, _, U in isotypic_U}

    # Build exact B_3 x S_3 orbit indexing for y_1 (vid=0), 16 y_2 orbits (vid=1..16), 406 y_3 orbits (vid=17..422)!
    ne_orb_id: dict[int, int] = {}
    ne_orb_reps: list[int] = []
    for u_i in ne_idxs.tolist():
        if u_i in ne_orb_id:
            continue
        oid = len(ne_orb_reps) + 1
        ne_orb_reps.append(u_i)
        for m_i in set(b3_act_full[:, u_i].tolist()):
            ne_orb_id[m_i] = oid
    assert len(ne_orb_reps) == 16

    tri_orb_id: dict[tuple[int, int], int] = {}
    n_t3 = 0
    for u_i in ne_orb_reps:
        u_pt = pts3[u_i]
        for v_i in ne_idxs.tolist():
            if v_i == u_i:
                continue
            duv = (u_pt - pts3[v_i]) % 7
            duv_i = int(duv[0] * 49 + duv[1] * 7 + duv[2])
            if duv_i not in ne_set or (u_i, v_i) in tri_orb_id:
                continue
            v_pt = pts3[v_i]
            nu_i = int(((-u_pt) % 7)[0] * 49 + ((-u_pt) % 7)[1] * 7 + ((-u_pt) % 7)[2])
            nv_i = int(((-v_pt) % 7)[0] * 49 + ((-v_pt) % 7)[1] * 7 + ((-v_pt) % 7)[2])
            vmu_i = int(((v_pt - u_pt) % 7)[0] * 49 + ((v_pt - u_pt) % 7)[1] * 7 + ((v_pt - u_pt) % 7)[2])
            s3_prs = [(u_i, v_i), (v_i, u_i), (nu_i, vmu_i), (vmu_i, nu_i), (nv_i, duv_i), (duv_i, nv_i)]
            vid = 17 + n_t3
            n_t3 += 1
            for a_i, b_i in s3_prs:
                for ga, gb in zip(b3_act_full[:, a_i].tolist(), b3_act_full[:, b_i].tolist()):
                    tri_orb_id[(ga, gb)] = vid
    n_vars = 17 + n_t3  # 423!
    assert n_t3 == 406

    # Build compressed block basis matrices U_r^T E_vid U_r for each of the 10 B_3 blocks!
    # Map each (ia, ib) in L x L to its vid (or None if edge!)
    vid_entries: dict[int, list[tuple[int, int]]] = {}
    vid_entries[0] = [(0, 0)]
    for ia in range(1, L):
        u_i = idx_loc[ia]
        oid = ne_orb_id[u_i]
        vid_entries.setdefault(oid, []).extend([(0, ia), (ia, 0), (ia, ia)])
    for ia in range(1, L):
        u_i = idx_loc[ia]
        for ib in range(ia + 1, L):
            v_i = idx_loc[ib]
            tid = tri_orb_id.get((u_i, v_i))
            if tid is not None:
                vid_entries.setdefault(tid, []).extend([(ia, ib), (ib, ia)])

    # Project each vid sparse symmetric matrix into each block U_r as ONE compact csc_matrix!
    block_bases: list[tuple[str, int, csc_matrix]] = []
    for r_nm, d_r, U_r in isotypic_U:
        m_r = U_r.shape[1]
        B_sp = lil_matrix((m_r * m_r, n_vars), dtype=np.float64)
        for vid, pairs in vid_entries.items():
            ia_arr = np.array([pr[0] for pr in pairs], dtype=np.int64)
            ib_arr = np.array([pr[1] for pr in pairs], dtype=np.int64)
            B_mat = U_r[ia_arr].T @ U_r[ib_arr]
            B_mat = 0.5 * (B_mat + B_mat.T)
            if float(np.max(np.abs(B_mat))) > 1e-13:
                B_sp[:, vid] = B_mat.ravel()[:, None]
        block_bases.append((r_nm, m_r, B_sp.tocsc()))

    # Build exact 20 B_3 character Fourier constraints on y_2 (y_hat(chi) >= 0)!
    # Normalization: y[0] == 1.0 (conditioned on 0 in I!), y[1..16] = y_2_cond(u), y[17..422] = y_3_cond(u, v)!
    # Wait: sum(y_2_cond) = 1 + sum_{oid=1..16} size_oid * y[oid] = s!
    orb_sizes = np.zeros(17, dtype=np.float64)
    orb_sizes[0] = 1.0
    for u_i in ne_idxs.tolist():
        orb_sizes[ne_orb_id[u_i]] += 1.0

    chi_orbs = []
    seen_c = set()
    for ci in range(343):
        if ci in seen_c:
            continue
        seen_c |= set(b3_act_full[:, ci].tolist())
        chi_orbs.append(pts3[ci])
    assert len(chi_orbs) == 20

    # Matrix F_chi (20 x 17) mapping y[:17] -> y_2_hat(chi)
    F_chi = np.zeros((20, 17), dtype=np.float64)
    F_chi[:, 0] = 1.0
    for ci_i, chi_pt in enumerate(chi_orbs):
        ang = (pts3[ne_idxs] @ chi_pt) % 7
        cvals = COS7[ang]
        for u_i, cv in zip(ne_idxs.tolist(), cvals.tolist()):
            F_chi[ci_i, ne_orb_id[u_i]] += cv

    # Linear functionals for E_A^(beta=1)(y_2), 1 - I_ZZZ(y_3), and B3_ZZA^(beta=1)(y_3)
    grid3 = np.indices((7, 7, 7), dtype=np.int8)
    c3 = np.minimum(grid3, 7 - grid3)
    n1_3 = np.sum(c3 == 1, axis=0)
    n2_3 = np.sum(c3 == 2, axis=0)
    n3_3 = np.sum(c3 == 3, axis=0)
    a_mask3 = (n3_3 == 0) & ((n1_3 + n2_3) > 0)
    w1_hat3 = np.where(a_mask3, GAMMA1_7 ** n1_3, 0.0)
    w1_phys3 = 0.5 * np.real(fftn(w1_hat3, workers=1)).ravel()
    c_EA_b1 = np.zeros(n_vars, dtype=np.float64)
    c_EA_b1[0] = float(w1_phys3[0])
    for u_i in ne_idxs.tolist():
        c_EA_b1[ne_orb_id[u_i]] += float(w1_phys3[u_i])

    K3_dict = build_spatial_cubic_k3_kernels(7, 3)
    c_cub = {}
    for nm_k in ("I_ZZZ", "B3_ZZA_beta1"):
        K_m = K3_dict[nm_k]
        cv = np.zeros(n_vars, dtype=np.float64)
        cv[0] = float(K_m[0, 0])
        for u_i in ne_idxs.tolist():
            cv[ne_orb_id[u_i]] += float(K_m[0, u_i] + K_m[u_i, 0] + K_m[u_i, u_i])
        for (u_i, v_i), tid in tri_orb_id.items():
            cv[tid] += float(K_m[u_i, v_i])
        c_cub[nm_k] = cv

    # Independent verification on I3_33!
    I3 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    y3_I3 = np.zeros((343, 343), dtype=np.float64)
    for x in I3:
        sh = (I3 - x[None, :]) % 7
        si = sh[:, 0] * 49 + sh[:, 1] * 7 + sh[:, 2]
        y3_I3[np.ix_(si, si)] += 1.0 / len(I3)
    y_I3_vec = np.zeros(n_vars, dtype=np.float64)
    y_I3_vec[0] = 1.0
    occ_sum = np.zeros(n_vars, dtype=np.float64)
    occ_cnt = np.zeros(n_vars, dtype=np.float64)
    for u_i in ne_idxs.tolist():
        oid = ne_orb_id[u_i]
        occ_sum[oid] += y3_I3[0, u_i]
        occ_cnt[oid] += 1.0
    for (u_i, v_i), tid in tri_orb_id.items():
        occ_sum[tid] += y3_I3[u_i, v_i]
        occ_cnt[tid] += 1.0
    y_I3_vec[1:] = occ_sum[1:] / occ_cnt[1:]
    assert abs(float(orb_sizes @ y_I3_vec[:17]) - 33.0) < 1e-10
    f3 = np.zeros((7, 7, 7), dtype=np.float64)
    f3[I3[:, 0], I3[:, 1], I3[:, 2]] = 1.0
    ea_I3_dir = 0.5 * float(np.sum(w1_hat3 * (np.abs(fftn(f3, workers=1)) ** 2) / len(I3)))
    assert abs(float(c_EA_b1 @ y_I3_vec) - ea_I3_dir) < 1e-10

    def solve_c73(level: str, objective: str, s_fix: float | None = None) -> dict[str, Any]:
        y = cp.Variable(n_vars, nonneg=True)
        cons = [y[0] == 1.0, F_chi @ y[:17] >= 0]
        if s_fix is not None:
            cons.append(orb_sizes @ y[:17] == s_fix)
        if level == "Las1_Schrijver":
            cons.append(y[17:] == 0)
        blk_exprs = []
        if level == "3pt_PSD":
            for r_nm, m_r, B_csc in block_bases:
                M_b = cp.reshape(B_csc @ y, (m_r, m_r), order="C")
                cons.append(M_b >> 0)
                blk_exprs.append((r_nm, M_b))
        obj_scale = 1.0
        if objective == "max_y1":
            prob = cp.Problem(cp.Maximize(orb_sizes @ y[:17]), cons)
        elif objective == "min_EA_beta1":
            prob = cp.Problem(cp.Minimize(c_EA_b1 @ y), cons)
        elif objective == "min_1_minus_I_ZZZ":
            obj_scale = 100.0
            prob = cp.Problem(cp.Minimize(obj_scale * (1.0 - c_cub["I_ZZZ"] @ y)), cons)
        elif objective == "min_B3_beta1":
            obj_scale = 100.0
            prob = cp.Problem(cp.Minimize(obj_scale * (c_cub["B3_ZZA_beta1"] @ y)), cons)
        else:
            raise ValueError(objective)
        prob.solve(
            solver=cp.CLARABEL,
            max_threads=1,
            max_iter=500,
            tol_gap_abs=1e-6,
            tol_gap_rel=1e-6,
            tol_feas=1e-6,
        )
        assert prob.status == cp.OPTIMAL, f"Clarabel C7^3 non-optimal ({level}, {objective}): {prob.status}"
        min_eig = 0.0
        for _, m_e in blk_exprs:
            ev = float(np.min(np.linalg.eigvalsh(m_e.value)))
            if ev < min_eig:
                min_eig = ev
        assert min_eig > -1e-5
        return {"val": float(prob.value) / obj_scale, "status": str(prob.status), "min_block_eig": float(min_eig)}

    max_y1_l1 = solve_c73("Las1_Schrijver", "max_y1")["val"]
    max_y1_3pt = solve_c73("3pt_PSD", "max_y1")["val"]
    print(
        f"  [C_7^3 Exact B_3 3-pt PSD] PW_err={max_pw_err:.2e}, blocks={block_dims} | "
        f"max y_1: Las1={max_y1_l1:.6f}, 3pt_PSD={max_y1_3pt:.6f} (root={max_y1_3pt**(1/3):.6f})"
    )

    sweep = []
    for s_val in s_list:
        fl = 0.5 * (TH7 ** 3 - s_val)
        r_l1 = solve_c73("Las1_Schrijver", "min_EA_beta1", s_val)
        r_3ea = solve_c73("3pt_PSD", "min_EA_beta1", s_val)
        r_3zzz = solve_c73("3pt_PSD", "min_1_minus_I_ZZZ", s_val)
        r_3b3 = solve_c73("3pt_PSD", "min_B3_beta1", s_val)
        sweep.append({
            "s": float(s_val),
            "floor_05_TH7_3_minus_s": float(fl),
            "Las1_min_EA_beta1": r_l1["val"],
            "Las1_ratio": float(r_l1["val"] / fl),
            "3pt_PSD_min_EA_beta1": r_3ea["val"],
            "3pt_PSD_ratio": float(r_3ea["val"] / fl),
            "3pt_PSD_min_1_minus_I_ZZZ": r_3zzz["val"],
            "3pt_PSD_min_B3_beta1": r_3b3["val"],
            "min_block_eig": float(min(r_3ea["min_block_eig"], r_3zzz["min_block_eig"], r_3b3["min_block_eig"])),
        })
        print(
            f"  [C_7^3 s={s_val:4.1f}] floor={fl:.5f} | EA_b1: Las1={r_l1['val']:.5f} ({r_l1['val']/fl:.3f}x) -> "
            f"3pt_PSD={r_3ea['val']:.5f} ({r_3ea['val']/fl:.3f}x) | "
            f"3pt min(1-I_ZZZ)={r_3zzz['val']:+.5f}, min(B3_b1)={r_3b3['val']:+.5f}"
        )

    return {
        "n_vars": n_vars,
        "peter_weyl_err": float(max_pw_err),
        "b3_block_dims": block_dims,
        "max_y1_Las1": float(max_y1_l1),
        "max_y1_3pt_PSD": float(max_y1_3pt),
        "I3_33_EA_beta1": float(ea_I3_dir),
        "I3_33_1_minus_I_ZZZ": float(1.0 - c_cub["I_ZZZ"] @ y_I3_vec),
        "I3_33_B3_beta1": float(c_cub["B3_ZZA_beta1"] @ y_I3_vec),
        "floor_breaking_sweep": sweep,
        "elapsed_s": float(time.perf_counter() - t0),
    }


# ---------------------------------------------------------------------------
# PART 3: Plane 2 z_b0-Coupled Cubic L^3 Functional Across All 15 Witnesses
# ---------------------------------------------------------------------------

def part3_zb0_coupled_cubic_census(p2_data: dict[str, Any]) -> dict[str, Any]:
    print("\n=== Part 3 (P1-H2.v2 Phase B): Plane 2 z_b0-Coupled Cubic L^3 Functional Across All 15 Witnesses ===")
    dd = p2_data["primary_c7_3_full_las2"]["dual_decomposition"]
    zb0_001 = dd["wt_le1_templates"]["(0, 0, 1)"]["z_b0_by_u_orbit"]
    zb0_003 = dd["wt_le1_templates"]["(0, 0, 3)"]["z_b0_by_u_orbit"]

    # Build spatial 3D convolution kernel K_zb0_001 on Z_7^3 from Plane 2's [0,0,1] active dual z_b0!
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    K_001_3d = np.zeros((7, 7, 7), dtype=np.float64)
    K_003_3d = np.zeros((7, 7, 7), dtype=np.float64)
    for pt in pts3:
        lk = str(tuple(sorted(int(min(x, 7 - x)) for x in pt)))
        if lk in zb0_001:
            K_001_3d[pt[0], pt[1], pt[2]] = float(zb0_001[lk]["mean_z_b0"])
            K_003_3d[pt[0], pt[1], pt[2]] = float(zb0_003[lk]["mean_z_b0"])
    # Normalize kernels to unit L2 norm for clean cross-dimension comparison!
    K_001_3d /= float(np.linalg.norm(K_001_3d))
    K_003_3d /= float(np.linalg.norm(K_003_3d))
    K_001_hat3 = fftn(K_001_3d, workers=1)
    K_003_hat3 = fftn(K_003_3d, workers=1)

    # Load all 15 witnesses (G1 C5^{2,4,6} + C7^k + C7^4_shift105 + Rule #1)
    c5_sq = build_c5_linear_code(1)
    c5_4_lin = build_c5_linear_code(2)
    c5_4_nl = build_c5_nonlin_25()
    c5_6_lin = build_c5_linear_code(3)
    c5_6_nl = build_c5_nonlin_125()

    I2 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    I3 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    I4 = np.array(json.loads((CERT_DIR / "witness_k4_108.json").read_text())["words"], dtype=np.int64)
    I5 = np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=np.int64)
    I7 = np.array(json.loads((CERT_DIR / "witness_k7_3686.json").read_text())["words"], dtype=np.int64)
    I6_raw = json.loads(D6_WITNESS_PATH.read_text())
    I6 = np.array(I6_raw["witness"] if "witness" in I6_raw else I6_raw["words"], dtype=np.int64)
    shift105 = build_shift_symmetric_c7_p4((1, 2, 3, 1))
    I2_sq = np.array([a.tolist() + b.tolist() for a in I2 for b in I2], dtype=np.int64)
    I2_cb = np.array([a.tolist() + b.tolist() + c.tolist() for a in I2 for b in I2 for c in I2], dtype=np.int64)
    I2_x_I3 = np.array([a.tolist() + b.tolist() for a in I2 for b in I3], dtype=np.int64)

    witnesses = [
        ("C5_sq", 5, 2, c5_sq),
        ("C5^4_lin25", 5, 4, c5_4_lin),
        ("C5^4_nonlin25", 5, 4, c5_4_nl),
        ("C5^6_lin125", 5, 6, c5_6_lin),
        ("C5^6_nonlin125", 5, 6, c5_6_nl),
        ("I2_10", 7, 2, I2),
        ("I3_33", 7, 3, I3),
        ("C7_sq^2_100", 7, 4, I2_sq),
        ("C7^4_shift105", 7, 4, shift105),
        ("I4_108", 7, 4, I4),
        ("I2_x_I3_330", 7, 5, I2_x_I3),
        ("I5_367", 7, 5, I5),
        ("C7_sq^3_1000", 7, 6, I2_cb),
        ("I6_1109", 7, 6, I6),
        ("I7_3686", 7, 7, I7),
    ]

    census = []
    for nm, mc, kc, pts in witnesses:
        verify_indep_cycle_power(pts, mc)
        sz = len(pts)
        N = mc ** kc
        shape = (mc,) * kc
        f = np.zeros(shape, dtype=np.float64)
        f[tuple(pts[:, j] for j in range(kc))] = 1.0
        f_hat = fftn(f, workers=1)
        grid = np.indices(shape, dtype=np.int8)
        cc = np.minimum(grid, mc - grid)
        if mc == 7:
            n1 = np.sum(cc == 1, axis=0)
            n2 = np.sum(cc == 2, axis=0)
            n3 = np.sum(cc == 3, axis=0)
            z0_mask = (n3 >= 1) | ((n1 == 0) & (n2 == 0))
            a_mask = (n3 == 0) & ((n1 + n2) > 0)
            w1_a = GAMMA1_7 ** n1[a_mask]
            w0_a = (GAMMA1_7 ** n1[a_mask]) * (GAMMA2_7 ** n2[a_mask])
            th_m = TH7
        else:
            n1 = np.sum(cc == 1, axis=0)
            n2 = np.sum(cc == 2, axis=0)
            z0_mask = (n2 >= 1) | (n1 == 0)
            a_mask = (n2 == 0) & (n1 > 0)
            w1_a = float(TILDE_G5[1]) ** n1[a_mask]
            w0_a = w1_a
            th_m = TH5

        gZ = np.real(ifftn(np.where(z0_mask, f_hat, 0.0j), workers=1))
        fA = f - gZ
        cub_poly = gZ * (1.0 - gZ) * (1.0 - 2.0 * gZ)
        D3_cub_L1 = float(np.sum(np.abs(cub_poly))) / sz

        p2_a = (np.abs(f_hat[a_mask]) ** 2) / sz
        fl = 0.5 * (th_m ** kc - sz)
        EA_b1 = 0.5 * float(np.sum(w1_a * p2_a))
        EA_ratio = float(EA_b1 / fl) if fl > 1e-8 else 0.0

        gZ2_hat = fftn(gZ * gZ, workers=1)
        pair_spec = np.real(gZ2_hat[a_mask] * np.conj(f_hat[a_mask])) / (N * sz)
        B3_b1 = float(np.sum(w1_a * pair_spec))

        # Plane 2 z_b0-coupled cubic L^3 functional (defined on k >= 3 for C_7 via coordinate-triple lift
        # of Plane 2's K_001_3d / K_003_3d, and exact 0 on C_5 since fA == 0 identically!)
        if mc == 5:
            phi_001_signed = 0.0
            phi_001_abs = 0.0
            phi_003_signed = 0.0
            assert float(np.max(np.abs(fA))) < 1e-12
        elif kc >= 3:
            # Apply 3D convolution K_001_3d on axes (0, 1, 2) via 3D FFT along first 3 axes (fast & exact!)
            # Note: averaging over cyclic triple shifts (0,1,2), (1,2,3), ..., (k-1,0,1) keeps O(k) cost (< 0.1s at k=7!)
            conv_001 = np.zeros(shape, dtype=np.float64)
            conv_003 = np.zeros(shape, dtype=np.float64)
            triples = [(i, (i + 1) % kc, (i + 2) % kc) for i in range(kc)] if kc > 3 else [(0, 1, 2)]
            for tr in triples:
                # Multiply f_hat along axes tr by K_001_hat3!
                # Broadcast K_001_hat3 onto axes tr
                f_tr = np.fft.fftn(f, axes=tr)
                bc_shape = [1] * kc
                bc_shape[tr[0]] = 7
                bc_shape[tr[1]] = 7
                bc_shape[tr[2]] = 7
                # Transpose K_001_hat3 to match axis order in shape
                ord_tr = np.argsort(tr)
                K001_b = np.transpose(K_001_hat3, ord_tr).reshape(bc_shape)
                K003_b = np.transpose(K_003_hat3, ord_tr).reshape(bc_shape)
                conv_001 += np.real(np.fft.ifftn(f_tr * K001_b, axes=tr)) / len(triples)
                conv_003 += np.real(np.fft.ifftn(f_tr * K003_b, axes=tr)) / len(triples)
            # Non-2-pt cubic functional: (1/|I|) sum_x g_Z(x) * (K_zb0 * f)(x) * f_A(x)
            phi_001_signed = float(np.sum(gZ * conv_001 * fA)) / sz
            phi_001_abs = float(np.sum(np.abs(gZ * conv_001 * fA))) / sz
            phi_003_signed = float(np.sum(gZ * conv_003 * fA)) / sz
        else:
            # k=2: project K_001_3d onto 2D slice z=0
            K001_2 = K_001_3d[:, :, 0]
            K003_2 = K_003_3d[:, :, 0]
            c1 = np.real(ifftn(f_hat * fftn(K001_2, workers=1), workers=1))
            c3_v = np.real(ifftn(f_hat * fftn(K003_2, workers=1), workers=1))
            phi_001_signed = float(np.sum(gZ * c1 * fA)) / sz
            phi_001_abs = float(np.sum(np.abs(gZ * c1 * fA))) / sz
            phi_003_signed = float(np.sum(gZ * c3_v * fA)) / sz

        row = {
            "name": nm,
            "m": mc,
            "k": kc,
            "size": sz,
            "EA_beta1_over_floor": EA_ratio,
            "D3_cub_L1": D3_cub_L1,
            "B3_ZxZ_to_A_beta1": B3_b1,
            "Phi_zb0_001_signed": phi_001_signed,
            "Phi_zb0_001_abs": phi_001_abs,
            "Phi_zb0_003_signed": phi_003_signed,
        }
        census.append(row)
        print(
            f"  [{nm:14s}] EA_b1/fl={EA_ratio:6.2f}x | D3_L1={D3_cub_L1:.4f} | B3_b1={B3_b1:+.4f} | "
            f"Phi_zb0(001={phi_001_signed:+.5f}, abs={phi_001_abs:.5f}, 003={phi_003_signed:+.5f})"
        )

    by_nm = {r["name"]: r for r in census}
    g1_max = max(
        max(by_nm[nm]["D3_cub_L1"], abs(by_nm[nm]["B3_ZxZ_to_A_beta1"]), by_nm[nm]["Phi_zb0_001_abs"])
        for nm in ("C5_sq", "C5^4_lin25", "C5^4_nonlin25", "C5^6_lin125", "C5^6_nonlin125")
    )
    assert g1_max < 1e-11
    rule1 = {
        "witnesses": ["I2_10", "C7_sq^2_100", "C7_sq^3_1000"],
        "EA_beta1_over_floor": [by_nm[n]["EA_beta1_over_floor"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "D3_cub_L1_GROWS": [by_nm[n]["D3_cub_L1"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "B3_ZxZ_to_A_beta1_DECAYS": [by_nm[n]["B3_ZxZ_to_A_beta1"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "Phi_zb0_001_abs": [by_nm[n]["Phi_zb0_001_abs"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
    }
    return {
        "g1_c5_all5_max_err": float(g1_max),
        "g1_c5_all5_pass": True,
        "rule1_scaling_distinction": rule1,
        "witness_census_15": census,
    }


def main() -> None:
    t0 = time.perf_counter()
    p2_data = json.loads(P2_HANDOFF_PATH.read_text())

    p1 = part1_plane2_ingestion_and_alignment(p2_data)
    print("\n=== Part 2 (P1-H2.v2 Phase B): Exact SDP Floor-Breaking Ladder (C_5^2 G1, C_7^2 Las_2^+, C_7^3 3-pt PSD) ===")
    p2_c52 = solve_exact_c_p_2_las2_ladder(5, [5.0])
    p2_c72 = solve_exact_c_p_2_las2_ladder(7, [9.0, 10.0])
    p2_c73 = solve_exact_c7_3_3pt_psd_ladder([32.0, 33.0, 34.0, 35.0])
    p3 = part3_zb0_coupled_cubic_census(p2_data)

    rss_mib, vmp_mib = process_mem_mib()
    assert rss_mib < 1024.0, f"Peak RSS exceeded 1 GiB: {rss_mib:.1f} MiB"

    out = {
        "hypothesis": "P1-H2.v2",
        "phase": "Wave2_PhaseB",
        "owner": "theorist-linear-hom",
        "ingested_plane2_handoff": str(P2_HANDOFF_PATH),
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(rss_mib),
        "peak_vm_mib": float(vmp_mib),
        "w30_1_compliance_note": (
            "All finite-k 3-pt PSD and Las_2^+ drops are analyzed strictly as floor-breaking "
            "and structural diagnostics; NO finite-k SDP drop is claimed as a G3-sound upper bound on Theta(C_7)."
        ),
        "part1_plane2_alignment": p1,
        "part2_sdp_floor_breaking": {
            "C5_2_G1_calibration": p2_c52,
            "C7_2_exact_Las2_plus": p2_c72,
            "C7_3_exact_B3_3pt_PSD": p2_c73,
        },
        "part3_zb0_coupled_cubic_census": p3,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_h2_v2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | Peak RSS={rss_mib:.1f} MiB, VmPeak={vmp_mib:.1f} MiB")


if __name__ == "__main__":
    main()
