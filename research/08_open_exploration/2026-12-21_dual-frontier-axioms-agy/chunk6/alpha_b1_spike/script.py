#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-B1-Spike-Dichotomy (`chunk6/alpha_b1_spike/script.py`):
Chunk 6 of the Dual-Frontier First-Principles Program for Theta(C_7).

Self-contained exact verification & analysis script covering:
  - Goal A: Exact anatomy of the b = 1 Fourier peak across C_5^4 keyed-flat
            and C_7^d champions d4_M108, d5_M367, d6_M1118, d6_M1120,
            d7_M3686, d8_M12143 (top-10 ±xi pairs, (b, w_H, orbit),
            mod-q fibers s_a, t=1..3 harmonics, best w_H=1 / b=0 / b=2).
  - Goal B: Exact Python 0-conflict & full-DFT verification of all Pareto
            witnesses produced by `flat_is_sa.cpp` (stored inside results.json
            so script.py is fully re-runnable with zero binaries/tmp files):
              * Controls: C_5^3 (M=10), C_5^4 (M=25)
              * C_7^4: M in {85, 92, 96, 100, 101, 102, 103, 104, 108}
              * C_7^5: M in {260, 280, 300, 330, 350, 367}
            Plus exact hard-cap feasibility summary (min_conf_under_cap).
  - Goal C: Exact Bohr-slice difference kernels D(xi), eigenvalues lambda(xi),
            exact C_7^2[S_A] independence numbers, 1D/2D Bohr-slice LP check,
            contiguous zero-fiber convex-hull lower bounds on Z_7, and b_1
            shell-total vs single-frequency concentration comparison against
            s_d(vartheta) and s_d(sqrt(5)).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import importlib.util
import json
import math
import time
from itertools import product
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
RESULTS_PATH = HERE / "results.json"

SEEDS1 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
SEEDS2 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
CAL_PATH = REPO_ROOT / "scripts/calibration_suite.py"

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
GAMMA7 = (5.0 - THETA7) / 2.0
THETA5 = math.sqrt(5.0)
GAMMA5 = (3.0 - THETA5) / 2.0


def _load_cal():
    spec = importlib.util.spec_from_file_location("cal_c6", str(CAL_PATH))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_txt_pts(path: Path) -> list[list[int]]:
    pts: list[list[int]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append([int(x) for x in line.split()])
    return pts


def load_json_pts(path: Path) -> list[list[int]]:
    data = json.loads(path.read_text(encoding="utf-8"))
    return [[int(x) for x in p] for p in data["points"]]


def verify_zero_conflict(pts: list[list[int]], q: int) -> None:
    arr = np.asarray(pts, dtype=np.int8)
    n, d = arr.shape
    assert len({tuple(row) for row in arr.tolist()}) == n, "Duplicate vertices"
    if n <= 4000:
        for i in range(n):
            diff = np.abs(arr[i + 1 :] - arr[i])
            cdiff = np.minimum(diff, q - diff)
            assert np.all(np.max(cdiff, axis=1) >= 2), f"Conflict at index {i}"
    else:
        x = np.zeros((q,) * d, dtype=np.int32)
        idx = tuple(arr[:, ax] for ax in range(d))
        x[idx] = 1
        y = x.copy()
        for ax in range(d):
            y = y + np.roll(y, 1, axis=ax) + np.roll(y, -1, axis=ax)
        assert int(np.max(y[idx])) == 1, f"Conflict detected: max closed-nbhd = {np.max(y[idx])}"


def canon_pair(xi: tuple[int, ...], q: int) -> tuple[int, ...]:
    neg = tuple((-c) % q for c in xi)
    return min(xi, neg)


def orbit_key(xi: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(min(c, q - c) for c in xi))


def b_count(xi: tuple[int, ...], q: int) -> int:
    h1, h2 = q // 2, q - q // 2
    return sum(1 for c in xi if c == h1 or c == h2)


def wt_h(xi: tuple[int, ...]) -> int:
    return sum(1 for c in xi if c != 0)


def exact_sd_metrics(q: int, d: int) -> dict[str, float]:
    theta = THETA7 if q == 7 else THETA5
    gamma = GAMMA7 if q == 7 else GAMMA5
    base = q - 2
    N = q ** d
    M = theta ** d
    tot_nz = float(N) - M
    nz_p2 = (float(q) ** d) + ((base + 2.0 * gamma * gamma) ** d) - 2.0 * (theta ** d)
    tv = ((base + 2.0 * gamma) ** d - 1.0) / float(N)
    b1_en = (2 * d * (base ** (d - 1))) * (1.0 + gamma)
    return {
        "q": q,
        "d": d,
        "max_nz_phat": 1.0 + gamma,
        "nz_L2_over_N": nz_p2 / float(N),
        "tv_nz": tv,
        "b1_frac": b1_en / tot_nz,
        "b1_mean_phat": 1.0 + gamma,
        "b0_frac": 0.0,
    }


def analyze_spectrum_full(name: str, q: int, d: int, pts: list[list[int]], include_top10: bool = True) -> dict[str, Any]:
    verify_zero_conflict(pts, q)
    N = q ** d
    M = len(pts)
    arr = np.asarray(pts, dtype=np.int32)
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(arr[:, ax] for ax in range(d))] = 1.0
    xh = np.fft.fftn(x)
    ph = (xh.real * xh.real + xh.imag * xh.imag) / float(M)
    del x, xh
    pf = ph.ravel()
    dc = float(pf[0])
    assert abs(dc - M) < 1e-7 * M
    assert abs(float(np.sum(pf)) - N) < 1e-6 * N

    nz = pf[1:]
    tot_nz = float(N - M)
    nz_L2_over_N = float(np.sum(nz * nz)) / float(N)
    tv_nz = float(np.sum(np.abs(nz - 1.0))) / float(N)

    b_1d = np.array([1 if k in (q // 2, q - q // 2) else 0 for k in range(q)], dtype=np.uint8)
    wt_1d = np.array([0 if k == 0 else 1 for k in range(q)], dtype=np.uint8)
    b_arr = np.zeros((q,) * d, dtype=np.uint8)
    w_arr = np.zeros((q,) * d, dtype=np.uint8)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        b_arr += b_1d.reshape(sh)
        w_arr += wt_1d.reshape(sh)
    bf = b_arr.ravel()
    wf = w_arr.ravel()

    shells_frac: dict[str, float] = {}
    shells_mean: dict[str, float] = {}
    for b in range(d + 1):
        mask = (bf == b)
        en = float(np.sum(pf[mask])) - (dc if b == 0 else 0.0)
        cnt = int(np.sum(mask)) - (1 if b == 0 else 0)
        shells_frac[f"b{b}"] = en / tot_nz
        shells_mean[f"b{b}"] = (en / float(cnt)) if cnt > 0 else 0.0

    nz_mask = np.ones(N, dtype=bool)
    nz_mask[0] = False

    def best_of(mask: np.ndarray) -> dict[str, Any]:
        m = mask & nz_mask
        masked = np.where(m, pf, -1.0)
        flat = int(np.argmax(masked))
        xi = canon_pair(tuple(int(c) for c in np.unravel_index(flat, (q,) * d)), q)
        dots = (arr @ np.asarray(xi, dtype=np.int32)) % q
        s_a = np.bincount(dots, minlength=q).tolist()
        val = float(pf[flat])
        # Exact 1D DFT verification
        ang = -2.0 * math.pi * np.arange(q) / q
        re = sum(s_a[a] * math.cos(ang[a]) for a in range(q))
        im = sum(s_a[a] * math.sin(ang[a]) for a in range(q))
        assert abs((re * re + im * im) / float(M) - val) < 1e-8 * max(1.0, val)
        return {
            "xi": list(xi),
            "b": b_count(xi, q),
            "wH": wt_h(xi),
            "orbit": list(orbit_key(xi, q)),
            "phat": val,
            "ratio_M": val / float(M),
            "s_a": s_a,
            "min_fiber": int(min(s_a)),
            "max_fiber": int(max(s_a)),
            "n_zero_fibers": int(sum(1 for c in s_a if c == 0)),
        }

    top_all = best_of(nz_mask)
    best_w1 = best_of(wf == 1)
    best_b0 = best_of(bf == 0)
    best_b1 = best_of(bf == 1)
    best_b2 = best_of(bf == 2)

    out: dict[str, Any] = {
        "name": name,
        "q": q,
        "d": d,
        "N": N,
        "M": M,
        "rho": float(M ** (1.0 / d)),
        "conflicts_verified": 0,
        "max_nz_phat": top_all["phat"],
        "max_nz_over_M": top_all["ratio_M"],
        "nz_L2_over_N": nz_L2_over_N,
        "tv_nz": tv_nz,
        "peak_xi": top_all["xi"],
        "peak_b": top_all["b"],
        "peak_wH": top_all["wH"],
        "peak_orbit": top_all["orbit"],
        "peak_s_a": top_all["s_a"],
        "peak_min_fiber": top_all["min_fiber"],
        "peak_n_zero_fibers": top_all["n_zero_fibers"],
        "shells_frac": shells_frac,
        "shells_mean_phat": shells_mean,
        "best_wH1": best_w1,
        "best_b0": best_b0,
        "best_b1": best_b1,
        "best_b2": best_b2,
        "coord_slice_counts": [np.bincount(arr[:, ax], minlength=q).tolist() for ax in range(d)],
    }

    if include_top10:
        k_take = min(250, N - 1)
        idx_top = np.argpartition(pf, -k_take)[-k_take:]
        idx_top = idx_top[np.argsort(-pf[idx_top])]
        seen: set[tuple[int, ...]] = set()
        top10: list[dict[str, Any]] = []
        for flat in idx_top:
            if flat == 0:
                continue
            xi = canon_pair(tuple(int(c) for c in np.unravel_index(int(flat), (q,) * d)), q)
            if xi in seen:
                continue
            seen.add(xi)
            dots = (arr @ np.asarray(xi, dtype=np.int32)) % q
            s_a = np.bincount(dots, minlength=q).tolist()
            val = float(pf[flat])
            top10.append({
                "xi": list(xi),
                "b": b_count(xi, q),
                "wH": wt_h(xi),
                "orbit": list(orbit_key(xi, q)),
                "phat": val,
                "ratio_M": val / float(M),
                "s_a": s_a,
            })
            if len(top10) >= 10:
                break
        out["top10_pairs"] = top10

        # Harmonic triplet t = 1, 2, 3 on peak_xi
        s_vec = np.asarray(top_all["s_a"], dtype=np.float64)
        ang_base = -2.0 * math.pi * np.arange(q) / q
        harmonics = []
        sum_s2 = float(np.sum(s_vec * s_vec))
        parseval_rhs = float(M * M) / float(q)
        for t in range(1, q // 2 + 1):
            txi = tuple((t * c) % q for c in top_all["xi"])
            re = float(np.sum(s_vec * np.cos(t * ang_base)))
            im = float(np.sum(s_vec * np.sin(t * ang_base)))
            p_t = (re * re + im * im) / float(M)
            parseval_rhs += (2.0 * float(M) / float(q)) * p_t
            harmonics.append({
                "t": t,
                "t_xi": list(txi),
                "b": b_count(txi, q),
                "phat": p_t,
                "ratio_M": p_t / float(M),
            })
        assert abs(sum_s2 - parseval_rhs) < 1e-8 * sum_s2
        out["peak_harmonics"] = harmonics
        out["peak_sum_sa2_over_M2"] = sum_s2 / float(M * M)

    del pf, ph, bf, wf
    return out


def goal_c_bohr_and_fiber_analysis() -> dict[str, Any]:
    # 1. Exact Bohr difference kernels & adjacency eigenvalues
    kernels = []
    for name, xi in [
        ("1D_b0_(1,)", (1,)),
        ("1D_b0_(2,)", (2,)),
        ("1D_b1_(3,)", (3,)),
        ("2D_b1_(1,3)", (1, 3)),
        ("2D_b0_(1,1)", (1, 1)),
        ("2D_b0_(1,2)", (1, 2)),
        ("2D_b2_(3,3)", (3, 3)),
        ("3D_b1_(1,1,3)", (1, 1, 3)),
        ("3D_b2_(1,3,3)", (1, 3, 3)),
        ("4D_b1_(1,1,1,3)", (1, 1, 1, 3)),
        ("5D_b0_(2,2,2,2,2)", (2, 2, 2, 2, 2)),
    ]:
        k = len(xi)
        counts = [0] * 7
        for delta in product((-1, 0, 1), repeat=k):
            if all(c == 0 for c in delta):
                continue
            r = sum(xi[i] * delta[i] for i in range(k)) % 7
            counts[r] += 1
        eigs = [
            float(sum(counts[r] * math.cos(2.0 * math.pi * t * r / 7.0) for r in range(7)))
            for t in range(4)
        ]
        # Verify closed-form eigenvalue lambda(t*xi) = prod_j (1 + 2 cos(2pi t xi_j / 7)) - 1
        for t in range(4):
            cf = math.prod(1.0 + 2.0 * math.cos(2.0 * math.pi * t * c / 7.0) for c in xi) - 1.0
            assert abs(eigs[t] - cf) < 1e-10
        kernels.append({
            "name": name,
            "xi": list(xi),
            "degree": 3 ** k - 1,
            "counts_by_mod7_diff": counts,
            "self_fiber_degree": counts[0],
            "adj_fiber_degree": counts[1],
            "dist3_fiber_degree": counts[3],
            "eigs_t0_to_t3": eigs,
            "min_eig_nonzero_t": min(eigs[1:]),
        })

    # 2. Exact C_7^2[S_A] independence numbers for contiguous A of length 1, 2, 3
    def alpha_exact(adj: list[int]) -> int:
        n = len(adj)
        best = 0
        for mask in range(1 << n):
            cnt = mask.bit_count()
            if cnt <= best:
                continue
            ok = True
            for i in range(n):
                if (mask >> i) & 1:
                    if mask & adj[i]:
                        ok = False
                        break
            if ok:
                best = cnt
        return best

    c72_slices: dict[str, list[dict[str, Any]]] = {}
    for xi in [(1, 3), (1, 2), (1, 1)]:
        rows = []
        for L in (1, 2, 3):
            A = set(range(L))
            verts = [(u, v) for u in range(7) for v in range(7) if (xi[0] * u + xi[1] * v) % 7 in A]
            n = len(verts)
            adj = [0] * n
            for i, (u1, v1) in enumerate(verts):
                for j, (u2, v2) in enumerate(verts):
                    if i == j:
                        continue
                    du = min(abs(u1 - u2), 7 - abs(u1 - u2))
                    dv = min(abs(v1 - v2), 7 - abs(v1 - v2))
                    if du <= 1 and dv <= 1:
                        adj[i] |= (1 << j)
            al = alpha_exact(adj)
            n_edges = sum(m.bit_count() for m in adj) // 2
            # Uniform feasibility threshold for rho^2 <= 7 * alpha / L
            unif_rho2_cap = 7.0 * al / float(L)
            rows.append({
                "L": L,
                "A": list(range(L)),
                "n_verts": n,
                "n_edges": n_edges,
                "alpha": al,
                "uniform_rho2_cap": unif_rho2_cap,
                "uniform_feasible_at_vartheta": bool(THETA7 * THETA7 <= unif_rho2_cap),
            })
        c72_slices[f"xi_{xi[0]}_{xi[1]}"] = rows

    # 3. Exact 1D slice constraint s_a + s_{a+1} <= alpha_{d-1} check
    one_d_cap = 3.5  # 2*M/7 <= alpha_{d-1} iff M/alpha_{d-1} <= 3.5
    # 4. Exact contiguous zero-fiber convex-hull lower bounds on Z_7
    cos7 = np.array([math.cos(2.0 * math.pi * a / 7.0) for a in range(7)])
    sin7 = np.array([math.sin(2.0 * math.pi * a / 7.0) for a in range(7)])
    zero_fiber_bounds = []
    for m in (3, 4, 5, 6, 7):
        A_eq = np.vstack([np.ones(m), cos7[:m], sin7[:m]])
        b_eq = np.array([1.0, 0.0, 0.0])
        r = linprog(np.zeros(m), A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, 1.0)] * m, method="highs")
        lb = 0.0 if r.success else (math.cos(math.pi * (m - 1) / 7.0) ** 2)
        zero_fiber_bounds.append({
            "active_contiguous_fibers_m": m,
            "zero_fibers": 7 - m,
            "zero_in_convex_hull": bool(r.success),
            "exact_min_phat_over_M": float(lb),
        })

    # 5. Ideal 3-cluster [1/3,1/3,1/3,0,0,0,0] and C_7^2 optimal 4-fiber [1,3,4,2,0,0,0]/10
    def fiber_harmonics(s_frac: list[float]) -> list[float]:
        sv = np.asarray(s_frac, dtype=np.float64)
        ang = -2.0 * math.pi * np.arange(7) / 7.0
        return [
            float(np.sum(sv * np.cos(t * ang)) ** 2 + np.sum(sv * np.sin(t * ang)) ** 2)
            for t in (1, 2, 3)
        ]

    # 6. Verify optimal eigenvalue of (1^{k-1}, 3) on full-support w_H = k frequencies of C_7^k
    w_1d = [1.0 + 2.0 * math.cos(2.0 * math.pi * r / 7.0) for r in (0, 1, 2, 3)]
    # Check: among all full-support w_H=k tuples, (1^{k-1}, 3) uniquely minimizes prod w_1d
    full_support_min_eig = []
    for k in range(1, 6):
        best_val = 1e9
        best_orb = None
        for c1 in range(k + 1):
            for c2 in range(k - c1 + 1):
                c3 = k - c1 - c2
                val = (w_1d[1] ** c1) * (w_1d[2] ** c2) * (w_1d[3] ** c3) - 1.0
                if val < best_val:
                    best_val = val
                    best_orb = [1] * c1 + [2] * c2 + [3] * c3
        assert best_orb == [1] * (k - 1) + [3]
        full_support_min_eig.append({"k": k, "orbit": best_orb, "b": 1, "min_eig": float(best_val)})

    return {
        "bohr_difference_kernels": kernels,
        "c7_2_bohr_slices": c72_slices,
        "one_d_uniform_rho_cap": one_d_cap,
        "one_d_uniform_feasible_at_vartheta": bool(THETA7 <= one_d_cap),
        "contiguous_zero_fiber_bounds_Z7": zero_fiber_bounds,
        "ideal_3cluster_harmonics_t123_over_M": fiber_harmonics([1 / 3, 1 / 3, 1 / 3, 0, 0, 0, 0]),
        "c72_optimal_4fiber_harmonics_t123_over_M": fiber_harmonics([0.1, 0.3, 0.4, 0.2, 0, 0, 0]),
        "full_support_min_eig_orbit_by_k": full_support_min_eig,
        "c7_1d_I_plus_A_eigs_r0_to_r3": w_1d,
    }


def collect_flat_witnesses() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Load best verified flat-IS witness per (q, d, M, mode) from tmp_*.json if present,
    otherwise fall back to the saved witnesses inside results.json.
    """
    candidates = [
        ("C5_d3_M10_linf", ["tmp_c5_3_linf.json"]),
        ("C5_d3_M10_l2", ["tmp_c5_3_l2.json"]),
        ("C5_d4_M25_linf", ["tmp_c5_4_linf.json"]),
        ("C5_d4_M25_l2", ["tmp_c5_4_l2.json"]),
        ("C7_d4_M85_linf", ["tmp_d4_85_linf.json"]),
        ("C7_d4_M85_l2", ["tmp_d4_85_l2.json"]),
        ("C7_d4_M92_linf", ["tmp_d4_92_linf.json"]),
        ("C7_d4_M92_l2", ["tmp_d4_92_l2.json"]),
        ("C7_d4_M96_linf", ["tmp_d4_96_linf.json"]),
        ("C7_d4_M96_l2", ["tmp_d4_96_l2.json"]),
        ("C7_d4_M100_linf", ["tmp_d4_100_linf.json"]),
        ("C7_d4_M100_l2", ["tmp_d4_100_l2.json"]),
        ("C7_d4_M101_linf", ["tmp_d4_101_nseed_linf.json", "tmp_d4_101_cap10.json"]),
        ("C7_d4_M102_linf", ["tmp_d4_102_pol_linf.json", "tmp_d4_102_cap10.json"]),
        ("C7_d4_M102_l2", ["tmp_d4_102_pol_l2.json", "tmp_d4_102_cap10.json"]),
        ("C7_d4_M103_linf", ["tmp_d4_103_pol_linf.json", "tmp_d4_103_cap10.json"]),
        ("C7_d4_M104_linf", ["tmp_d4_104_pol_linf.json", "tmp_d4_104_cap20.0.json"]),
        ("C7_d4_M104_seed_trap", ["tmp_d4_104_l2.json"]),
        ("C7_d4_M108_seed", ["tmp_d4_108_linf.json"]),
        ("C7_d5_M260_linf", ["tmp_d5_260_linf.json"]),
        ("C7_d5_M260_l2", ["tmp_d5_260_l2.json"]),
        ("C7_d5_M280_cap12", ["tmp_d5_280_cap12.json"]),
        ("C7_d5_M300_cap25", ["tmp_d5_300_cap25.json"]),
        ("C7_d5_M300_seed_trap", ["tmp_d5_300_l2.json"]),
        ("C7_d5_M330_seed_trap", ["tmp_d5_330_l2.json"]),
        ("C7_d5_M350_seed_trap", ["tmp_d5_350_linf.json"]),
        ("C7_d5_M367_seed", ["tmp_d5_367_linf.json"]),
    ]
    cap_files = [
        "tmp_cap_c5_3.json",
        "tmp_cap_c5_4.json",
        "tmp_cap_c5_4_b.json",
        "tmp_d4_101_cap10.json",
        "tmp_d4_102_cap10.json",
        "tmp_d4_103_cap10.json",
        "tmp_d4_104_cap10.json",
        "tmp_d4_104_cap20.0.json",
        "tmp_d4_104_cap30.0.json",
        "tmp_d4_104_cap40.0.json",
        "tmp_d4_105_cap10.json",
        "tmp_d4_105_cap25.json",
        "tmp_d4_105_cap25b.json",
        "tmp_d4_105_cap35b.json",
        "tmp_d4_105_cap40.json",
        "tmp_d4_106_cap10.json",
        "tmp_d4_107_cap10.json",
        "tmp_d4_108_cap10.json",
        "tmp_d4_108_cap20.0.json",
        "tmp_d4_108_cap30.0.json",
        "tmp_d4_108_cap40.0.json",
        "tmp_d5_280_cap12.json",
        "tmp_d5_300_cap15.json",
        "tmp_d5_300_cap25.json",
        "tmp_d5_310_cap30.json",
        "tmp_d5_330_cap20.json",
        "tmp_d5_350_cap30.json",
    ]

    # Check if tmp files exist; else load from existing results.json
    has_tmp = any((HERE / f).exists() for _, fs in candidates for f in fs)
    if not has_tmp and RESULTS_PATH.exists():
        prev = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
        saved_w = prev["goal_b_pareto_witnesses"]
        saved_c = prev["goal_b_cap_feasibility"]
        out_w = []
        for row in saved_w:
            spec = analyze_spectrum_full(row["name"], row["q"], row["d"], row["points"], include_top10=False)
            spec["points"] = row["points"]
            spec["source_mode"] = row.get("source_mode", "saved")
            out_w.append(spec)
        return out_w, saved_c

    out_w = []
    for label, files in candidates:
        best_obj = None
        best_data = None
        for fn in files:
            p = HERE / fn
            if not p.exists():
                continue
            data = json.loads(p.read_text(encoding="utf-8"))
            if not data.get("valid"):
                continue
            score = data["nz_L2_over_N"] if "l2" in label else data["max_nz_phat"]
            if best_obj is None or score < best_obj:
                best_obj = score
                best_data = data
        if best_data is None:
            continue
        spec = analyze_spectrum_full(label, best_data["q"], best_data["d"], best_data["points"], include_top10=False)
        spec["points"] = best_data["points"]
        spec["source_mode"] = best_data.get("mode", "")
        spec["init_tag"] = best_data.get("init_tag", "")
        out_w.append(spec)

    cap_summary = []
    for fn in cap_files:
        p = HERE / fn
        if not p.exists():
            continue
        d = json.loads(p.read_text(encoding="utf-8"))
        cap_summary.append({
            "file": fn,
            "q": d["q"],
            "d": d["d"],
            "M": d["M"],
            "mode": d["mode"],
            "restarts": d["restarts"],
            "iters": d["iters"],
            "cap_hit": bool(d["cap_hit"]),
            "min_conf_under_cap": int(d["min_conf_under_cap"]),
            "min_conflicts_seen": int(d["min_conflicts_seen"]),
            "best_valid_max_nz": float(d["max_nz_phat"]) if d.get("valid") else None,
        })
    return out_w, cap_summary


def main() -> int:
    t0 = time.perf_counter()
    cal = _load_cal()
    print("=== Team Alpha-B1-Spike-Dichotomy (Chunk 6) ===", flush=True)

    # Goal A: Exact anatomy of b=1 peak across C_5^4 keyed-flat & C_7^d champions (d=4..8)
    print("\n[Goal A] Exact peak anatomy across champions...", flush=True)
    goal_a_specs = [
        ("C5_4_keyed_flat", 5, 4, [list(p) for p in cal.c5_nonlinear_keyed_flat_4d()]),
        ("d4_M108", 7, 4, load_txt_pts(SEEDS1 / "d4_M108.txt")),
        ("d5_M367", 7, 5, load_txt_pts(SEEDS1 / "d5_M367.txt")),
        ("d6_M1118", 7, 6, load_txt_pts(SEEDS1 / "d6_M1118.txt")),
        ("d6_M1120", 7, 6, load_json_pts(SEEDS2 / "d6_M1120.json")),
        ("d7_M3686", 7, 7, load_txt_pts(SEEDS1 / "d7_M3686.txt")),
        ("d8_M12143", 7, 8, load_txt_pts(SEEDS1 / "d8_M12143.txt")),
    ]
    goal_a = []
    for nm, q, d, pts in goal_a_specs:
        res = analyze_spectrum_full(nm, q, d, pts, include_top10=True)
        sd = exact_sd_metrics(q, d)
        res["sd_comparison"] = sd
        goal_a.append(res)
        print(
            f"  [{nm:15s}] max={res['max_nz_phat']:8.3f} ({res['max_nz_over_M']:.4f}M) "
            f"b={res['peak_b']} wH={res['peak_wH']} orb={res['peak_orbit']} "
            f"best_wH1={res['best_wH1']['phat']:.3f} ({res['best_wH1']['ratio_M']:.4f}M) "
            f"b1_frac={res['shells_frac']['b1']:.4f} (sd={sd['b1_frac']:.4f}) "
            f"min_fib={res['peak_min_fiber']} s_a={res['peak_s_a']}",
            flush=True,
        )

    # Goal B: Exact verification of all flat-IS Pareto witnesses
    print("\n[Goal B] Verifying exact 0-conflict & full DFT of flat-IS witnesses...", flush=True)
    witnesses, cap_summary = collect_flat_witnesses()
    for w in witnesses:
        sd = exact_sd_metrics(w["q"], w["d"])
        w["sd_max_nz"] = sd["max_nz_phat"]
        w["sd_nz_L2_over_N"] = sd["nz_L2_over_N"]
        w["sd_tv_nz"] = sd["tv_nz"]
        print(
            f"  [{w['name']:22s}] q={w['q']} d={w['d']} M={w['M']:3d} rho={w['rho']:.4f} "
            f"max={w['max_nz_phat']:7.3f} ({w['max_nz_over_M']:.4f}M) "
            f"nzL2/N={w['nz_L2_over_N']:7.4f} (sd={sd['nz_L2_over_N']:.4f}) "
            f"TV={w['tv_nz']:.4f} (sd={sd['tv_nz']:.4f}) "
            f"peak_b={w['peak_b']} wH={w['peak_wH']} b0={w['shells_frac']['b0']:.4f} "
            f"min_fib={w['peak_min_fiber']}",
            flush=True,
        )

    # Goal C: Exact Bohr-slice kernels, C_7^2[S_A] independence, zero-fiber bounds
    print("\n[Goal C] Computing exact Bohr-slice kernels, C_7^2[S_A] alphas & zero-fiber bounds...", flush=True)
    goal_c = goal_c_bohr_and_fiber_analysis()
    print(f"  1D uniform rho cap = {goal_c['one_d_uniform_rho_cap']} (>= vartheta? {goal_c['one_d_uniform_feasible_at_vartheta']})", flush=True)
    for row in goal_c["c7_2_bohr_slices"]["xi_1_3"]:
        print(f"  C_7^2 xi=(1,3) L={row['L']}: |V|={row['n_verts']} |E|={row['n_edges']} alpha={row['alpha']} unif_cap={row['uniform_rho2_cap']:.2f}", flush=True)
    for row in goal_c["contiguous_zero_fiber_bounds_Z7"]:
        print(f"  Z_7 m={row['active_contiguous_fibers_m']} contiguous fibers: zero_in_hull={row['zero_in_convex_hull']} exact_min_phat/M={row['exact_min_phat_over_M']:.6f}", flush=True)

    out = {
        "constants": {
            "vartheta_C7": THETA7,
            "gamma_C7": GAMMA7,
            "vartheta_C5": THETA5,
            "gamma_C5": GAMMA5,
            "sd_exact_by_qd": {
                "C5_d3": exact_sd_metrics(5, 3),
                "C5_d4": exact_sd_metrics(5, 4),
                "C7_d4": exact_sd_metrics(7, 4),
                "C7_d5": exact_sd_metrics(7, 5),
                "C7_d6": exact_sd_metrics(7, 6),
                "C7_d7": exact_sd_metrics(7, 7),
                "C7_d8": exact_sd_metrics(7, 8),
            },
        },
        "goal_a_champion_anatomy": goal_a,
        "goal_b_pareto_witnesses": witnesses,
        "goal_b_cap_feasibility": cap_summary,
        "goal_c_bohr_and_fibers": goal_c,
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
    }
    RESULTS_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {RESULTS_PATH} ({out['total_elapsed_s']}s total).", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
