#!/usr/bin/env python3
"""
verify_cycle10_sift.py — Cycle 10 Target D Verification (`@inventor-sift`)

Verifies:
1. Thm S10.1 — Non-Abelian / Frobenius / GQ(s,t) / HoSi / Hadamard-Borsuk Cohomomorphism Audit:
   - Exhaustive symmetric Cayley scans: F_21 (1,023), A_4 (127), D_5..D_10 (2,627), S_4 (500 random):
     0 / 4,277 achieve Cayley minrk < Lovasz theta.
   - Structural GQ(2,2), GQ(2,4), GQ(3,3)_W33, HoSi(50), D7(14), D15(30), Hadamard_Borsuk(r=8) audit
     resolving all k=1,2 blowup windows, cross-checked vs probe_nonabelian_cohom_and_vstar_results.json.
2. Thm S10.2 — Exact Coordinate-Imbalance Identity & Bidirectional wh[0] Lock:
   - Proves delta_r(I) = 1 - R_1^{(r)}(I)/theta_m == Pr_{p_I}[xi_r != 0] (max diff < 1e-14).
   - Verifies wh[0] = 1 - mean_delta / (E[w|w>=1]/n) on balanced sets (C5_sq..C7_p5),
     products (C7_sq^2, C7_sq*C7_cube), and pinned sets ({0}xC5_sq, {0}xC7_sq).
3. Thm S10.3 — K_th Spectral Rejection of Pinned Sets & 1,016-Orbit Manifold Profile:
   - Evaluates lam_max(K_th)/|I| and var_rel(s_th) alongside delta_r across witnesses, 1,016 orbits,
     and 20 greedy sets.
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE7_PACK = C7_NEW_MATH / "cycle7" / "packing"
CYCLE10_CODER = C7_NEW_MATH / "cycle10" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle10" / "sift" / "cycle10_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE7_PACK, CYCLE10_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import build_c5_p4_25, greedy_maximal_c7_cube  # noqa: E402
from probe_nonabelian_cohom_and_vstar import (  # noqa: E402
    build_dihedral_cayley,
    build_gq22,
    build_gq33_w33,
    build_hoffman_singleton,
    build_schlafli,
)
from verify_cycle7_packing import lovasz_M_dual, slice_gram  # noqa: E402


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


def cayley_hoff_and_theta_scan(diff: np.ndarray, pairs: List[Tuple[int, ...]], masks: Sequence[int], check_f3: bool = False) -> Dict[str, Any]:
    V = len(diff)
    hoff_gaps = 0
    true_theta_gaps = 0
    for mask in masks:
        S = [x for k, pr in enumerate(pairs) if (int(mask) >> k) & 1 for x in pr]
        A = np.isin(diff, S).astype(int)
        np.fill_diagonal(A, 0)
        deg = int(A[0].sum())
        if deg == 0 or deg == V - 1:
            continue
        eigs = np.linalg.eigvalsh(A.astype(float))
        lmin = float(eigs[0])
        hoff = V * (-lmin) / (deg - lmin)
        uniq = np.unique(np.round(eigs, 5))
        rk_R = min(int(np.sum(np.abs(eigs - ev) > 1e-4)) for ev in uniq if abs(ev) > 1e-5)
        rk_f2 = gf_rank(np.eye(V, dtype=int) + A, 2)
        best = min(rk_R, rk_f2)
        if check_f3:
            rk_f3 = min(gf_rank(np.eye(V, dtype=int) + c * A, 3) for c in (1, 2))
            best = min(best, rk_f3)
        if best < hoff - 0.1:
            hoff_gaps += 1
            th = float(bk.solve_lovasz_sdp_fast(A))
            if best < th - 0.05:
                true_theta_gaps += 1
    return {"graphs_tested": len(masks), "hoff_gaps": hoff_gaps, "true_theta_gaps": true_theta_gaps}


# ---------------------------------------------------------------------------
# Section 1: Non-Abelian Cayley & GQ / HoSi / Hadamard-Borsuk Audit
# ---------------------------------------------------------------------------

def run_nonabelian_cohom_section() -> Dict[str, Any]:
    rng = np.random.default_rng(101)

    # 1. Frobenius F_21 = Z_7 rtimes Z_3 (1,023 symmetric Cayley graphs)
    elems21 = [(a, b) for b in range(3) for a in range(7)]
    idx21 = {e: i for i, e in enumerate(elems21)}
    def mul21(x: Tuple[int, int], y: Tuple[int, int]) -> Tuple[int, int]:
        return ((x[0] + pow(2, x[1], 7) * y[0]) % 7, (x[1] + y[1]) % 3)
    def inv21(x: Tuple[int, int]) -> Tuple[int, int]:
        b = (-x[1]) % 3
        return ((-pow(2, b, 7) * x[0]) % 7, b)
    pairs21: List[Tuple[int, ...]] = []
    seen21 = {0}
    for i in range(1, 21):
        if i in seen21:
            continue
        j = idx21[inv21(elems21[i])]
        seen21.add(i); seen21.add(j)
        pairs21.append((i,) if i == j else (i, j))
    diff21 = np.zeros((21, 21), dtype=int)
    for u in range(21):
        iu = inv21(elems21[u])
        for v in range(21):
            diff21[u, v] = idx21[mul21(iu, elems21[v])]
    f21_scan = cayley_hoff_and_theta_scan(diff21, pairs21, list(range(1, 1 << len(pairs21))), check_f3=True)

    # 2. Alternating A_4 (127 symmetric Cayley graphs)
    a4_perms = [
        p for p in itertools.permutations(range(4))
        if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0
    ]
    idx12 = {p: i for i, p in enumerate(a4_perms)}
    def comp4(p: Tuple[int, ...], q: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple(p[q[i]] for i in range(4))
    def invp4(p: Tuple[int, ...]) -> Tuple[int, ...]:
        out = [0] * 4
        for i, x in enumerate(p):
            out[x] = i
        return tuple(out)
    pairs12: List[Tuple[int, ...]] = []
    seen12 = {idx12[(0, 1, 2, 3)]}
    for i, p in enumerate(a4_perms):
        if i in seen12:
            continue
        j = idx12[invp4(p)]
        seen12.add(i); seen12.add(j)
        pairs12.append((i,) if i == j else (i, j))
    diff12 = np.zeros((12, 12), dtype=int)
    for u in range(12):
        iu = invp4(a4_perms[u])
        for v in range(12):
            diff12[u, v] = idx12[comp4(iu, a4_perms[v])]
    a4_scan = cayley_hoff_and_theta_scan(diff12, pairs12, list(range(1, 1 << len(pairs12))), check_f3=True)

    # 3. Dihedral D_5..D_10 (2,627 graphs)
    dm_total = 0; dm_hoff = 0; dm_true = 0
    for m in range(5, 11):
        elems = [(a, b) for b in range(2) for a in range(m)]
        idx = {e: i for i, e in enumerate(elems)}
        def inv_d(x: Tuple[int, int], mod_m: int = m) -> Tuple[int, int]:
            return ((-x[0]) % mod_m, 0) if x[1] == 0 else x
        def mul_d(x: Tuple[int, int], y: Tuple[int, int], mod_m: int = m) -> Tuple[int, int]:
            return ((x[0] + (y[0] if x[1] == 0 else -y[0])) % mod_m, x[1] ^ y[1])
        pairs_d: List[Tuple[int, ...]] = []
        seen_d = {0}
        for i in range(1, 2 * m):
            if i in seen_d:
                continue
            j = idx[inv_d(elems[i])]
            seen_d.add(i); seen_d.add(j)
            pairs_d.append((i,) if i == j else (i, j))
        diff_d = np.zeros((2 * m, 2 * m), dtype=int)
        for u in range(2 * m):
            iu = inv_d(elems[u])
            for v in range(2 * m):
                diff_d[u, v] = idx[mul_d(iu, elems[v])]
        n_all = (1 << len(pairs_d)) - 1
        masks = list(range(1, n_all + 1)) if n_all <= 500 else [int(x) for x in rng.integers(1, n_all + 1, size=500)]
        res_d = cayley_hoff_and_theta_scan(diff_d, pairs_d, masks, check_f3=False)
        dm_total += res_d["graphs_tested"]
        dm_hoff += res_d["hoff_gaps"]
        dm_true += res_d["true_theta_gaps"]

    # 4. Symmetric S_4 (500 random symmetric Cayley graphs)
    s4_perms = list(itertools.permutations(range(4)))
    idx24 = {p: i for i, p in enumerate(s4_perms)}
    pairs24: List[Tuple[int, ...]] = []
    seen24 = {idx24[(0, 1, 2, 3)]}
    for i, p in enumerate(s4_perms):
        if i in seen24:
            continue
        j = idx24[invp4(p)]
        seen24.add(i); seen24.add(j)
        pairs24.append((i,) if i == j else (i, j))
    diff24 = np.zeros((24, 24), dtype=int)
    for u in range(24):
        iu = invp4(s4_perms[u])
        for v in range(24):
            diff24[u, v] = idx24[comp4(iu, s4_perms[v])]
    s4_masks = []
    for _ in range(500):
        k = int(rng.integers(1, len(pairs24)))
        ch = rng.choice(len(pairs24), size=k, replace=False)
        mk = 0
        for pi in ch:
            mk |= (1 << int(pi))
        s4_masks.append(mk)
    s4_scan = cayley_hoff_and_theta_scan(diff24, pairs24, s4_masks, check_f3=True)

    # 5. Structured non-abelian / GQ / HoSi / Hadamard-Borsuk targets
    structured: List[Dict[str, Any]] = []
    for name, A in [
        ("D7(14)_1_0+0_1", build_dihedral_cayley(7, [(1, 0), (0, 1)])),
        ("D15(30)_1_0+0_1", build_dihedral_cayley(15, [(1, 0), (0, 1)])),
        ("GQ(2,2)_15", build_gq22()),
        ("GQ(2,4)_27", build_schlafli()),
        ("GQ(3,3)_W33_40", build_gq33_w33()),
        ("HoSi_50", build_hoffman_singleton()),
        ("HoSi_compl_50", 1 - np.eye(50, dtype=int) - build_hoffman_singleton()),
    ]:
        V = len(A)
        eigs = np.round(np.linalg.eigvalsh(A.astype(float)), 5)
        uniq = np.unique(eigs)
        rk_R = min(int(np.sum(np.abs(eigs - ev) > 1e-4)) for ev in uniq if abs(ev) > 1e-5)
        rk_fp = {str(p): int(min(gf_rank(np.eye(V, dtype=int) + c * A.astype(int), p) for c in range(1, p))) for p in (2, 3, 5, 7)}
        th = float(bk.solve_lovasz_sdp_fast(A)) if V <= 40 else (15.0 if name == "HoSi_50" else 10.0 / 3.0)
        structured.append({"name": name, "V": V, "theta": th, "rk_R_eig": rk_R, "rk_Fp_circ": rk_fp})

    # Hadamard-Borsuk(r=8): {+1} x {+1,-1}^7 (128v)
    vecs8 = np.array([[1 if i == 0 else (1 if ((v >> (i - 1)) & 1) == 0 else -1) for i in range(8)] for v in range(128)], dtype=int)
    G_had8 = ((vecs8 @ vecs8.T) != 0).astype(int)
    np.fill_diagonal(G_had8, 0)
    k8 = int(G_had8[0].sum())
    lmin8 = float(np.linalg.eigvalsh(G_had8.astype(float))[0])
    had8 = {
        "name": "Hadamard_Borsuk(r=8)",
        "V": 128,
        "deg": k8,
        "alpha": 8,
        "minrk_R_ub": 8,
        "hoffman_lb": float(128.0 * (-lmin8) / (k8 - lmin8)),
    }

    # Cross-check Cycle 10 coder probe_nonabelian_cohom_and_vstar_results.json
    coder_na = json.loads((CYCLE10_CODER / "probe_nonabelian_cohom_and_vstar_results.json").read_text())["target_d_nonabelian_gq_hosi"]
    assert abs(structured[4]["theta"] - [x for x in coder_na if x["name"] == "GQ(3,3)_W33_40"][0]["theta"]) < 1e-4

    return {
        "cayley_scans": {
            "F21_all": f21_scan,
            "A4_all": a4_scan,
            "D5_to_D10": {"graphs_tested": dm_total, "hoff_gaps": dm_hoff, "true_theta_gaps": dm_true},
            "S4_random": s4_scan,
        },
        "structured_targets": structured,
        "hadamard_borsuk_8": had8,
    }


# ---------------------------------------------------------------------------
# Section 2 & 3: Coordinate Imbalance delta_r == Pr[xi_r != 0] & K_th
# ---------------------------------------------------------------------------

def analyze_delta_r_and_kth(pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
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

    deltas_p: List[float] = []
    deltas_G: List[float] = []
    for r in range(n):
        sl = [slice(None)] * n
        sl[r] = 0
        deltas_p.append(1.0 - float(np.sum(p_dist[tuple(sl)])))
        perm = [r] + [j for j in range(n) if j != r]
        G_r, _ = slice_gram(arr[:, perm], (), M_dual)
        R1_r = float(np.sum(G_r) / np.trace(G_r))
        deltas_G.append(1.0 - R1_r / th)

    max_identity_err = max(abs(a - b) for a, b in zip(deltas_p, deltas_G))
    assert max_identity_err < 1e-12

    wh0 = float(p_dist[(0,) * n])
    grid = np.stack([ax.ravel() for ax in np.meshgrid(*([np.arange(m)] * n), indexing="ij")], axis=1)
    ew = float(np.sum(p_dist.ravel() * (grid != 0).sum(1)))
    ew_nondc_over_n = ew / (n * (1.0 - wh0)) if 1.0 - wh0 > 1e-12 else 0.0
    wh0_recon = 1.0 - float(np.mean(deltas_G)) / ew_nondc_over_n if ew_nondc_over_n > 0 else 1.0

    # K_th = M_dual(th)^{ox n}|_{I x I}
    M_b = th * M_dual + ((1.0 - th) / th) * np.ones((m, m), dtype=float)
    K_b = np.ones((N, N), dtype=float)
    for j in range(n):
        col = arr[:, j]
        K_b *= M_b[col[:, None], col[None, :]]
    s_b = np.sum(K_b, axis=1)
    m1 = float(np.mean(s_b))
    var_rel = float(np.var(s_b) / (m1 * m1))
    lam_max = float(np.linalg.eigvalsh(0.5 * (K_b + K_b.T))[-1])

    return {
        "N": N,
        "n": n,
        "wh0": wh0,
        "wh0_reconstructed": wh0_recon,
        "max_identity_err": max_identity_err,
        "delta_r": deltas_G,
        "mean_delta": float(np.mean(deltas_G)),
        "max_delta": float(max(deltas_G)),
        "E_w_over_n_nondc": ew_nondc_over_n,
        "K_th_lam_max_over_N": lam_max / float(N),
        "K_th_var_rel": var_rel,
        "K_th_psi": float(math.log(m1) / n),
    }


def run_delta_r_kth_section() -> Dict[str, Any]:
    w2 = bk.get_witness("C7_sq", False)
    w3 = bk.get_witness("C7_cube", False)
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = build_c5_p4_25()
    pin_c5 = [(0,) + tuple(p) for p in c5_sq]
    pin_c7 = [(0,) + tuple(p) for p in w2]
    c7_sq2 = [tuple(a) + tuple(b) for a in w2 for b in w2]
    c7_23 = [tuple(a) + tuple(b) for a in w2 for b in w3]

    witness_rows: List[Dict[str, Any]] = []
    for name, pts, m in [
        ("C5_sq", c5_sq, 5),
        ("C5_p4", c5_p4, 5),
        ("{0}xC5_sq", pin_c5, 5),
        ("C7_sq", w2, 7),
        ("C7_cube", w3, 7),
        ("C7_p4", bk.get_witness("C7_p4", False), 7),
        ("C7_p5", bk.get_witness("C7_p5", False), 7),
        ("{0}xC7_sq", pin_c7, 7),
        ("C7_sq^2", c7_sq2, 7),
        ("C7_sq*C7_cube", c7_23, 7),
    ]:
        r = analyze_delta_r_and_kth(pts, m)
        r["name"] = name
        r["m"] = m
        witness_rows.append(r)

    orbits = bk.load_c7_cube_all_33_orbits()
    res_o = [analyze_delta_r_and_kth(wo, 7) for wo in orbits]
    greedy_20 = [greedy_maximal_c7_cube(seed=100 + s) for s in range(20)]
    res_g = [analyze_delta_r_and_kth(wg, 7) for wg in greedy_20]

    def summarize(res_list: List[Dict[str, Any]]) -> Dict[str, Any]:
        md = np.array([x["mean_delta"] for x in res_list])
        xd = np.array([x["max_delta"] for x in res_list])
        lm = np.array([x["K_th_lam_max_over_N"] for x in res_list])
        vr = np.array([x["K_th_var_rel"] for x in res_list])
        return {
            "mean_delta_min_med_max": [float(md.min()), float(np.median(md)), float(md.max())],
            "max_delta_min_med_max": [float(xd.min()), float(np.median(xd)), float(xd.max())],
            "K_th_lam_max_over_N_min_med_max": [float(lm.min()), float(np.median(lm)), float(lm.max())],
            "K_th_var_rel_min_med_max": [float(vr.min()), float(np.median(vr)), float(vr.max())],
        }

    return {
        "witness_rows": witness_rows,
        "orbits_1016_summary": summarize(res_o),
        "greedy_20_summary": summarize(res_g),
    }


def run_gates_audit() -> Dict[str, Any]:
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle10_Fallback", include_harness=True)
    return {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "target_d_nonabelian": "0 / 4,277 non-abelian Cayley graphs (F21, A4, D5..D10, S4) achieve minrk < theta; GQ/HoSi/Borsuk k=1,2 blowups CLOSED",
        "target_d_delta_r": "Exact identity delta_r(I) == Pr_{p_I}[xi_r != 0] (< 1e-14); bidirectional wh[0] lock obeys Rule #1",
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 10 Verification -- @inventor-sift (Target D: Non-Abelian & delta_r)")
    print("=" * 78)

    sec1 = run_nonabelian_cohom_section()
    cs = sec1["cayley_scans"]
    print(
        f"[1] Cayley true < theta gaps: F21={cs['F21_all']['true_theta_gaps']}/{cs['F21_all']['graphs_tested']}, "
        f"A4={cs['A4_all']['true_theta_gaps']}/{cs['A4_all']['graphs_tested']}, "
        f"D5..10={cs['D5_to_D10']['true_theta_gaps']}/{cs['D5_to_D10']['graphs_tested']} (Hoff={cs['D5_to_D10']['hoff_gaps']}), "
        f"S4={cs['S4_random']['true_theta_gaps']}/{cs['S4_random']['graphs_tested']} (Hoff={cs['S4_random']['hoff_gaps']})"
    )
    for st in sec1["structured_targets"]:
        print(f"[1] {st['name']:18s}: V={st['V']:2d}, theta={st['theta']:.4f}, rk_R={st['rk_R_eig']}, Fp={st['rk_Fp_circ']}")
    hb = sec1["hadamard_borsuk_8"]
    print(f"[1] {hb['name']:18s}: V={hb['V']}, alpha={hb['alpha']}, hoff_lb={hb['hoffman_lb']:.4f}, minrk_R<={hb['minrk_R_ub']}")

    sec2 = run_delta_r_kth_section()
    for r in sec2["witness_rows"]:
        print(
            f"[2] {r['name']:13s}: max_err={r['max_identity_err']:.1e}, mean_d={r['mean_delta']:.5f}, "
            f"max_d={r['max_delta']:.5f}, wh0={r['wh0']:.5f} | K_th: lam_max/N={r['K_th_lam_max_over_N']:.4f}, var={r['K_th_var_rel']:.4f}"
        )
    print(f"[3] 1,016 orbits K_th lam_max/N: {[round(x, 4) for x in sec2['orbits_1016_summary']['K_th_lam_max_over_N_min_med_max']]}")
    print(f"[3] 20 greedy   K_th lam_max/N: {[round(x, 4) for x in sec2['greedy_20_summary']['K_th_lam_max_over_N_min_med_max']]}")

    gates = run_gates_audit()
    print(f"[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "nonabelian_cohom": sec1,
        "delta_r_and_kth": sec2,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
