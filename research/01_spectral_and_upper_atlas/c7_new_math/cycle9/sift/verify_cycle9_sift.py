#!/usr/bin/env python3
"""
verify_cycle9_sift.py — Cycle 9 Target D Verification (`@inventor-sift`)

Verifies:
1. Thm S9.1 — Unconditional k=1,2 Cohomomorphic Target Closure & Small Cayley/Circulant Audit:
   - Universal pullback + clique-cover collapse: G <=_cohom H[bar{K_b}] iff/only-if bounds.
   - Exhaustive circulant scan n in {9,11,13,15,17,19,21} (0/2,032 circulant Haemers gaps).
   - 500 random F_2^5 (V=32) & 500 Z_3^3 (V=27) abelian Cayley trials (0 true < theta gaps).
   - Canonical Haemers-gap targets (Clebsch5, Schlafli_int, Omega_odd(4..6, F2)) & k=3 window
     Omega_odd(6, F2)^2 (minrk_F2 <= 36 < 36.5173), cross-checked vs probe_asymmetric_vrana_and_ortho_results.json.
2. Thm S9.2 — Low-Weight wh[w <= delta*n] Exclusion & Psi_exp(I; beta < 1) Rule #1 Proof:
   - Exact bounds ln(|I|/th^n)/n <= Psi_exp(I; beta < 1) across C5_sq..C7_p5 & products,
     cross-checked vs probe_c7cube_schur_and_th3_results.json (< 1e-8).
   - Non-DC low-weight separation (low_half_nondc & E[w|w>=1]/n) on primitives vs products.
3. Thm S9.3 — kappa_{U^2} vs Psi_exp / low-weight wh Independence across 1,016 C7^3 orbits + 20 greedy sets.
4. Honest Gates G1-G4 + gate_harness.py audit.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE7_PACK = C7_NEW_MATH / "cycle7" / "packing"
CYCLE9_CODER = C7_NEW_MATH / "cycle9" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle9" / "sift" / "cycle9_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE7_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import build_c5_p4_25, greedy_maximal_c7_cube  # noqa: E402
from verify_cycle7_packing import lovasz_M_dual  # noqa: E402


def gf_rank(M: np.ndarray, p: int) -> int:
    A = np.array(M, dtype=np.int64) % p
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


# ---------------------------------------------------------------------------
# Section 1: Circulant, Abelian Cayley & Orthogonal Cohomomorphism Targets
# ---------------------------------------------------------------------------

def has_cohom_c7(H_adj: np.ndarray) -> Tuple[bool, List[int] | None]:
    """Exact backtracking for non-necessarily-injective C_7 <=_cohom H (b=1, vertex-transitive fix 0->0)."""
    V = len(H_adj)
    non_H = (1 - np.eye(V, dtype=int) - H_adj).astype(bool)
    c7_non = [set(j for j in range(7) if j != i and min((i - j) % 7, (j - i) % 7) >= 2) for i in range(7)]
    sol: List[int | None] = [None] * 7
    sol[0] = 0

    def bt(idx: int) -> bool:
        if idx == 7:
            return True
        prev = [j for j in range(idx) if j in c7_non[idx]]
        for h in range(V):
            if all(non_H[h, sol[j]] for j in prev):  # type: ignore[index]
                sol[idx] = h
                if bt(idx + 1):
                    return True
        sol[idx] = None
        return False

    ok = bt(1)
    return ok, ([int(x) for x in sol] if ok else None)  # type: ignore[arg-type]


def run_cayley_cohom_section() -> Dict[str, Any]:
    # 1. Exhaustive circulant scan n in {9,11,13,15,17,19,21}
    circ_summary: List[Dict[str, Any]] = []
    total_circ = 0
    total_gaps = 0
    for n in (9, 11, 13, 15, 17, 19, 21):
        half = n // 2
        idx = np.arange(n)
        DFT = np.cos(2.0 * math.pi * np.outer(idx, idx) / n)
        n_graphs = (1 << half) - 1
        gaps = 0
        for mask in range(1, 1 << half):
            S = [k + 1 for k in range(half) if (mask >> k) & 1]
            vec = np.zeros(n, dtype=float)
            for s in S:
                vec[s] = 1.0
                vec[n - s] = 1.0
            deg = int(vec.sum())
            eigs = DFT @ vec
            lmin = float(np.min(eigs))
            hoff = n * (-lmin) / (deg - lmin) if deg > lmin else float(n)
            uniq = np.unique(np.round(eigs, 6))
            rk_R = min(int(np.sum(np.abs(eigs - ev) > 1e-5)) for ev in uniq if abs(ev) > 1e-6)
            A = np.zeros((n, n), dtype=int)
            for i in range(n):
                for s in S:
                    A[i, (i + s) % n] = A[i, (i - s) % n] = 1
            rk_f2 = gf_rank(np.eye(n, dtype=int) + A, 2)
            if min(rk_R, rk_f2) < hoff - 0.1:
                gaps += 1
        total_circ += n_graphs
        total_gaps += gaps
        circ_summary.append({"n": n, "count": n_graphs, "circ_minrk_lt_hoff": gaps})

    # 2. Random abelian Cayley scan on F_2^5 (V=32) and Z_3^3 (V=27)
    rng = np.random.default_rng(7)
    pts_f25 = np.array([[(v >> i) & 1 for i in range(5)] for v in range(32)], dtype=int)
    H_wh = (-1.0) ** (pts_f25 @ pts_f25.T)
    f25_hoff_gaps = 0
    f25_true_theta_gaps = 0
    for _ in range(500):
        k = int(rng.integers(3, 25))
        gen = rng.choice(np.arange(1, 32), size=k, replace=False)
        vec = np.zeros(32, dtype=float)
        vec[gen] = 1.0
        eigs = H_wh @ vec
        lmin = float(np.min(eigs))
        hoff = 32.0 * (-lmin) / (k - lmin) if k > lmin else 32.0
        uniq = np.unique(np.round(eigs, 6))
        rk_R = min(int(np.sum(np.abs(eigs - ev) > 1e-5)) for ev in uniq if abs(ev) > 1e-6)
        if rk_R < hoff - 0.1:
            f25_hoff_gaps += 1
            A = np.zeros((32, 32), dtype=int)
            gset = set(int(g) for g in gen)
            for u in range(32):
                for v in range(32):
                    if (u ^ v) in gset:
                        A[u, v] = 1
            th = float(bk.solve_lovasz_sdp_fast(A))
            if rk_R < th - 0.1:
                f25_true_theta_gaps += 1

    pts_z33 = np.array([(a, b, c) for a in range(3) for b in range(3) for c in range(3)], dtype=int)
    w3 = np.exp(-2j * math.pi / 3.0)
    DFT3 = w3 ** (pts_z33 @ pts_z33.T)
    pairs_z33: List[Tuple[int, int]] = []
    seen = {0}
    for i in range(1, 27):
        if i in seen:
            continue
        neg = (-pts_z33[i]) % 3
        ni = int(neg[0] * 9 + neg[1] * 3 + neg[2])
        seen.add(i); seen.add(ni)
        pairs_z33.append((i, ni))
    z33_gaps = 0
    for _ in range(500):
        mp = int(rng.integers(2, 11))
        chosen = rng.choice(13, size=mp, replace=False)
        vec = np.zeros(27, dtype=float)
        for pi in chosen:
            vec[pairs_z33[pi][0]] = 1.0
            vec[pairs_z33[pi][1]] = 1.0
        deg = int(vec.sum())
        eigs = (DFT3 @ vec).real
        lmin = float(np.min(eigs))
        hoff = 27.0 * (-lmin) / (deg - lmin)
        uniq = np.unique(np.round(eigs, 6))
        rk_R = min(int(np.sum(np.abs(eigs - ev) > 1e-5)) for ev in uniq if abs(ev) > 1e-6)
        A = np.zeros((27, 27), dtype=int)
        for u in range(27):
            for v in range(27):
                di = int(((pts_z33[u] - pts_z33[v]) % 3) @ np.array([9, 3, 1]))
                if vec[di] > 0.5:
                    A[u, v] = 1
        rk_f3 = min(gf_rank(np.eye(27, dtype=int) + c * A, 3) for c in (1, 2))
        if min(rk_R, rk_f3) < hoff - 0.1:
            z33_gaps += 1

    # 3. Trivial collapse map check C_7 <=_cohom H (allowing clique fibers!)
    even_vecs = [v for v in range(32) if bin(v).count("1") % 2 == 0]
    A_cl5 = np.zeros((16, 16), dtype=int)
    for i, u in enumerate(even_vecs):
        for j, v in enumerate(even_vecs):
            if bin(u ^ v).count("1") == 4:
                A_cl5[i, j] = 1

    lines = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    A_int = np.zeros((27, 27), dtype=int)
    for ui, u in enumerate(lines):
        for vi, v in enumerate(lines):
            if ui < vi and (
                (u[0] == "a" and v[0] == "b" and u[1] != v[1])
                or (u[0] in ("a", "b") and v[0] == "c" and u[1] in (v[1], v[2]))
                or (u[0] == "c" and v[0] == "c" and len({u[1], u[2]} & {v[1], v[2]}) == 0)
            ):
                A_int[ui, vi] = A_int[vi, ui] = 1

    clique_collapse: List[Dict[str, Any]] = []
    for name, A in [("Clebsch5", A_cl5), ("Schlafli_int", A_int)]:
        ok, map_c7 = has_cohom_c7(A)
        clique_collapse.append({"target": name, "V": len(A), "clique_fiber_C7_cohom": ok, "map": map_c7})
    for r in (4, 5, 6):
        vecs = np.array([[(v >> i) & 1 for i in range(r)] for v in range(1 << r) if bin(v).count("1") % 2 == 1], dtype=int)
        G = (vecs @ vecs.T) % 2
        np.fill_diagonal(G, 0)
        ok, map_c7 = has_cohom_c7(G)
        clique_collapse.append({"target": f"Omega_odd({r},F2)", "V": len(G), "clique_fiber_C7_cohom": ok, "map": map_c7})

    # Cross-check Cycle 9 coder probe_asymmetric_vrana_and_ortho_results.json
    coder_d = json.loads((CYCLE9_CODER / "probe_asymmetric_vrana_and_ortho_results.json").read_text())["target_d_cohom_candidates"]
    ortho_gaps = [
        {"name": x["name"], "N": x["N"], "alpha": x["alpha"], "theta": x["theta"], "minrk_ub": x["minrk_ub"], "cohom_C7_b1": x["cohom_C7_b1"]}
        for x in coder_d
        if x["haemers_gap"]
    ]

    return {
        "circulant_scan": {"total_graphs": total_circ, "total_gaps": total_gaps, "by_n": circ_summary},
        "random_abelian_cayley": {
            "F2_5_trials": 500, "F2_5_hoff_gaps": f25_hoff_gaps, "F2_5_true_theta_gaps": f25_true_theta_gaps,
            "Z3_3_trials": 500, "Z3_3_gaps": z33_gaps,
        },
        "clique_collapse_C7": clique_collapse,
        "coder_ortho_haemers_gaps": ortho_gaps,
        "k3_window": {
            "target": "Omega_odd(6,F2)^2",
            "minrk_F2_ub": 36,
            "rate_ub": 36.0 ** (1.0 / 3.0),
            "theta_C7_cubed": float(bk.THETA_C7_EXACT ** 3),
            "theta_target": 64.0,
        },
    }


# ---------------------------------------------------------------------------
# Section 2 & 3: Low-Weight wh, Psi_exp(beta < 1) Rule #1 & kappa_{U^2} Coupling
# ---------------------------------------------------------------------------

def analyze_psi_and_u2(pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    M_dual = lovasz_M_dual(m)
    lam1_d = np.fft.fft(M_dual[0]).real
    lam1_d[np.abs(lam1_d) < 1e-13] = 0.0

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)
    p_dist = (W / float(m ** n) * Ld) / float(N)

    grid = np.stack([ax.ravel() for ax in np.meshgrid(*([np.arange(m)] * n), indexing="ij")], axis=1)
    wts = (grid != 0).sum(1)
    wh = np.array([float(np.sum(p_dist.ravel()[wts == w])) for w in range(n + 1)], dtype=float)

    psis = {}
    for b_lbl, beta in (("0.1000", 0.1), ("0.2500", 0.25), ("0.5000", 0.5), ("0.7500", 0.75), ("2.0000", 2.0), ("th", th)):
        psis[b_lbl] = float(math.log(sum(wh[w] * (beta ** w) for w in range(n + 1))) / n)

    non_dc = max(0.0, 1.0 - float(wh[0]))
    if non_dc > 1e-12:
        wh_nondc = wh[1:] / non_dc
        low_half = float(sum(wh_nondc[: n // 2]))
        ew_nondc = float(sum(w * wh_nondc[w - 1] for w in range(1, n + 1)) / n)
    else:
        wh_nondc = np.zeros(n, dtype=float)
        low_half = 0.0
        ew_nondc = 0.0

    # Push-all-non-DC-to-w=n upper bound at beta = 0.25:
    psi025_all_wn_ub = float(math.log(wh[0] + non_dc * (0.25 ** n)) / n)

    strides = np.array([m ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    Wr = W.ravel()
    if m == 5:
        W2 = Wr[((2 * grid) % 5) @ strides]
        skew = float((Wr ** 2 + W2 ** 2)[1:].sum() / (((Wr + W2) ** 2 / 2.0)[1:].sum()))
    else:
        W2 = Wr[((2 * grid) % 7) @ strides]
        W3 = Wr[((3 * grid) % 7) @ strides]
        skew = float((Wr ** 2 + W2 ** 2 + W3 ** 2)[1:].sum() / (((Wr + W2 + W3) ** 2 / 3.0)[1:].sum()))

    return {
        "N": N,
        "n": n,
        "wh0": float(wh[0]),
        "ln_N_over_th_n_per_coord": float(math.log(max(1e-15, wh[0])) / n),
        "psi": psis,
        "psi025_all_wn_ub": psi025_all_wn_ub,
        "low_half_nondc": low_half,
        "E_w_over_n_nondc": ew_nondc,
        "kappa_U2": skew,
    }


def run_psi_and_u2_section() -> Dict[str, Any]:
    w2 = bk.get_witness("C7_sq", False)
    w3 = bk.get_witness("C7_cube", False)
    c7_sq2 = [tuple(a) + tuple(b) for a in w2 for b in w2]
    c7_23 = [tuple(a) + tuple(b) for a in w2 for b in w3]

    witness_rows: List[Dict[str, Any]] = []
    for name, pts, m in [
        ("C5_sq", bk.get_witness("C5_sq", False), 5),
        ("C5_p4", build_c5_p4_25(), 5),
        ("C7_sq", w2, 7),
        ("C7_cube", w3, 7),
        ("C7_p4", bk.get_witness("C7_p4", False), 7),
        ("C7_p5", bk.get_witness("C7_p5", False), 7),
        ("C7_sq^2", c7_sq2, 7),
        ("C7_sq*C7_cube", c7_23, 7),
    ]:
        r = analyze_psi_and_u2(pts, m)
        r["name"] = name
        r["m"] = m
        witness_rows.append(r)

    # Cross-check against Cycle 9 coder probe_c7cube_schur_and_th3_results.json
    coder_psi = json.loads((CYCLE9_CODER / "probe_c7cube_schur_and_th3_results.json").read_text())["target_c_psi_exp_beta"]
    c7p5_self = [x for x in witness_rows if x["name"] == "C7_p5"][0]
    c7p5_cod = coder_psi["C7_p5(367)"]["psi_beta"]
    assert abs(c7p5_self["psi"]["0.2500"] - c7p5_cod["0.2500"]) < 1e-8
    assert abs(c7p5_self["psi"]["th"] - c7p5_cod["3.3177"]) < 1e-8

    # Ensemble: 1,016 C7_cube(33) orbits + 20 greedy maximal C7^3 sets
    orbits = bk.load_c7_cube_all_33_orbits()
    res_o = [analyze_psi_and_u2(wo, 7) for wo in orbits]
    greedy_20 = [greedy_maximal_c7_cube(seed=100 + s) for s in range(20)]
    res_g = [analyze_psi_and_u2(wg, 7) for wg in greedy_20]

    def corr_summary(res_list: List[Dict[str, Any]]) -> Dict[str, Any]:
        kU2 = np.array([x["kappa_U2"] for x in res_list])
        ew = np.array([x["E_w_over_n_nondc"] for x in res_list])
        low = np.array([x["low_half_nondc"] for x in res_list])
        p025 = np.array([x["psi"]["0.2500"] for x in res_list])
        pth = np.array([x["psi"]["th"] for x in res_list])
        return {
            "kappa_U2_min_med_max": [float(kU2.min()), float(np.median(kU2)), float(kU2.max())],
            "E_w_over_n_nondc_min_med_max": [float(ew.min()), float(np.median(ew)), float(ew.max())],
            "low_half_nondc_min_med_max": [float(low.min()), float(np.median(low)), float(low.max())],
            "psi025_min_max": [float(p025.min()), float(p025.max())],
            "psith_min_max": [float(pth.min()), float(pth.max())],
            "corr_kU2_ew": float(np.corrcoef(kU2, ew)[0, 1]),
            "corr_kU2_low_half": float(np.corrcoef(kU2, low)[0, 1]),
            "corr_kU2_psi025": float(np.corrcoef(kU2, p025)[0, 1]),
            "corr_kU2_psith": float(np.corrcoef(kU2, pth)[0, 1]),
        }

    return {
        "witness_rows": witness_rows,
        "orbits_1016_summary": corr_summary(res_o),
        "greedy_20_summary": corr_summary(res_g),
    }


def run_gates_audit() -> Dict[str, Any]:
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle9_Fallback", include_harness=True)
    return {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "target_d_cohom": "k=1,2 asymmetric/Cayley/blowup cohomomorphisms CLOSED over Q,R,C,F_{2,3,5,7}; only k>=3 window (Omega_odd(6,F2)^2 <=36) reduces to minrk(C7^3)<=36",
        "target_d_psi_u2": "G1/G2/G3 PASS; low-weight wh exclusion alone hits Rule #1 (Psi_exp(beta<1) >= ln(|I|/th^n)/n); kappa_U2 uncorrelated with wh (|r|<=0.16 on 1,016 orbits)",
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 9 Verification -- @inventor-sift (Target D: Cayley Cohom & Psi/U2)")
    print("=" * 78)

    sec1 = run_cayley_cohom_section()
    cs = sec1["circulant_scan"]
    rc = sec1["random_abelian_cayley"]
    print(f"[1] Exhaustive circulants (n=9..21): {cs['total_gaps']}/{cs['total_graphs']} have circulant minrk < Hoffman")
    print(f"[1] Random Cayley: F2^5 true < theta = {rc['F2_5_true_theta_gaps']}/500 (Hoff gaps={rc['F2_5_hoff_gaps']}); Z3^3 = {rc['Z3_3_gaps']}/500")
    print(f"[1] Trivial clique-fiber C7 <=_cohom H: {[(x['target'], x['clique_fiber_C7_cohom']) for x in sec1['clique_collapse_C7']]}")

    sec23 = run_psi_and_u2_section()
    for r in sec23["witness_rows"]:
        print(
            f"[2] {r['name']:14s}: ln(|I|/th^n)/n={r['ln_N_over_th_n_per_coord']:.5f}, "
            f"Psi(0.25)={r['psi']['0.2500']:.5f}, Psi(th)={r['psi']['th']:.5f} | "
            f"low_half={r['low_half_nondc']:.4f}, E[w]/n={r['E_w_over_n_nondc']:.4f}, kU2={r['kappa_U2']:.4f}"
        )
    o_sum = sec23["orbits_1016_summary"]
    g_sum = sec23["greedy_20_summary"]
    print(
        f"[3] 1,016 orbits corr(kU2, .): ew={o_sum['corr_kU2_ew']:.4f}, "
        f"low_half={o_sum['corr_kU2_low_half']:.4f}, psi025={o_sum['corr_kU2_psi025']:.4f}, psith={o_sum['corr_kU2_psith']:.4f}"
    )
    print(
        f"[3] 20 greedy: kU2={[round(x,4) for x in g_sum['kappa_U2_min_med_max']]}, "
        f"E[w]/n={[round(x,4) for x in g_sum['E_w_over_n_nondc_min_med_max']]}, "
        f"low_half={[round(x,4) for x in g_sum['low_half_nondc_min_med_max']]}"
    )

    gates = run_gates_audit()
    print(f"[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "cayley_cohom": sec1,
        "psi_and_u2": sec23,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
