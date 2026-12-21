#!/usr/bin/env python3
"""p1_ac_lead — Independent audit & synthesis of additive_combinatorics (p1_ac_w1..w3).

Independently verifies every key theorem, numerical identity, cross-worker metric,
and exact kill across p1_ac_w1 (Kelley-Meka spectral positivity & sifting),
p1_ac_w2 (Behrend shells, quadratic-Bohr, Gowers U^3/U^4), and p1_ac_w3
(Schoen-Shkredov higher-order E_k & Lovasz Shell-1 bump), plus tests cross-worker
combinations (w1 + w3: B_0=0 KKT floor and J-from-Shell-1 convolution; w2 + w3:
4-AP step reduction).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
SUBTEAM_DIR = HERE.parent
REPO_ROOT = Path(__file__).resolve().parents[9]
assert (REPO_ROOT / "scripts" / "calibration_suite.py").is_file(), f"Bad REPO_ROOT={REPO_ROOT}"
assert (SUBTEAM_DIR / "p1_ac_w1" / "submission.json").is_file()
assert (SUBTEAM_DIR / "p1_ac_w2" / "submission.json").is_file()
assert (SUBTEAM_DIR / "p1_ac_w3" / "submission.json").is_file()

# Exact constants matching checks/verify_candidate.py and scripts/calibration_suite.py
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
GAMMA_C7 = ((1.0 - U1_C7) / U1_C7) * (7.0 / VARTHETA_C7)

SQRT5 = math.sqrt(5.0)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
GAMMA_C5 = ((1.0 - U1_C5) / U1_C5) * (5.0 / SQRT5)

VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}

# Canonical Lean-verified C7^3 (M=33) codes (same tuple audited in p1_ac_w1)
C7_POW3_33_CODES = (
    8, 30, 32, 42, 47, 60, 62, 70, 94, 107, 122, 124, 139, 141, 151, 153,
    161, 176, 186, 198, 215, 220, 230, 250, 252, 267, 282, 284, 287, 297, 311, 313, 328,
)

STAGED_C7 = [
    ("d4_108", 4, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", "json"),
    ("d5_367", 5, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", "json"),
    ("d6_1109", 6, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", "txt"),
    ("d7_3670", 7, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", "txt"),
    ("d7_3686", 7, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", "txt"),
]


def decode_base(codes: tuple[int, ...], base: int, dim: int) -> np.ndarray:
    rows = []
    for c in codes:
        x = int(c)
        digs = [0] * dim
        for pos in range(dim - 1, -1, -1):
            x, r = divmod(x, base)
            digs[pos] = r
        assert x == 0
        rows.append(digs)
    return np.asarray(rows, dtype=np.int64)


def load_witness(path: Path, fmt: str) -> np.ndarray:
    if fmt == "json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return np.asarray(data["vertices"], dtype=np.int64)
    return np.loadtxt(str(path), dtype=np.int64)


def build_c5_linear(k: int) -> np.ndarray:
    base = [(u, (2 * u) % 5) for u in range(5)]
    pts: list[tuple[int, ...]] = [()]
    for _ in range(k):
        pts = [p + b for p in pts for b in base]
    return np.asarray(pts, dtype=np.int64)


def build_c5_nonlin_keyed_flat(k: int) -> np.ndarray:
    pts = []
    for us in itertools.product(range(5), repeat=k):
        tup = []
        for j, u in enumerate(us):
            shift = 0 if j == 0 else (us[j - 1] * us[j - 1]) % 5
            tup.append((u + shift) % 5)
            tup.append((2 * u) % 5)
        pts.append(tup)
    return np.asarray(pts, dtype=np.int64)


def verify_and_analyze_code(name: str, n: int, pts: np.ndarray) -> dict[str, Any]:
    M, d = pts.shape
    N = n ** d
    shape = (n,) * d
    x = np.zeros(shape, dtype=np.float64)
    for row in pts:
        assert np.all((row >= 0) & (row < n))
        x[tuple(int(c) for c in row)] = 1.0
    assert int(round(float(x.sum()))) == M, f"{name}: duplicate vertices"

    # Exact 2^d-clique packing verification: y = 1_{0,1}^d * x <= 1
    y = x.copy()
    for ax in range(d):
        y = y + np.roll(y, 1, axis=ax)
    max_y = int(round(float(y.max())))
    assert max_y == 1, f"{name}: conflict detected (max_y={max_y})"
    assert int(round(float(y.sum()))) == (2 ** d) * M

    # Exact FFT autocorrelation r_{A-A}
    xhat = np.fft.fftn(x)
    abs2 = xhat.real ** 2 + xhat.imag ** 2
    r_raw = np.fft.ifftn(abs2).real
    r = np.rint(r_raw)
    assert float(np.max(np.abs(r_raw - r))) < 1e-6

    coords_1d = [np.minimum(np.arange(n), n - np.arange(n)) for _ in range(d)]
    grid_d = np.meshgrid(*coords_1d, indexing="ij")
    c1 = np.zeros(shape, dtype=np.int8)
    c2 = np.zeros(shape, dtype=np.int8)
    c3 = np.zeros(shape, dtype=np.int8)
    for gd in grid_d:
        c1 += (gd == 1).astype(np.int8)
        c2 += (gd == 2).astype(np.int8)
        c3 += (gd >= 3).astype(np.int8)

    in_B = (c2 == 0) & (c3 == 0)
    is_zero = (c1 == 0) & in_B
    assert int(r[is_zero][0]) == M
    assert float(np.max(np.abs(r[in_B & (~is_zero)]))) == 0.0

    # Exact additive energy G2 / M^3 and M2_I = E[(g_I - 1)^2]
    g2 = float(np.sum(r * r))
    g2_over_m3 = g2 / (M ** 3)
    m2_i = (N / float(M ** 4)) * g2 - 1.0

    # Cube-packed J = I + {0,1}^d variance decomposition (clarifying B_0 vs B_{>=1}!)
    J = y
    J_size = (2 ** d) * M
    tilde_alpha = J_size / float(N)
    jhat = np.fft.fftn(J)
    j_ps = (jhat.real ** 2 + jhat.imag ** 2) / float(J_size ** 2)
    j_ps_nodc = j_ps.copy()
    j_ps_nodc[(0,) * d] = 0.0
    m2_j = float(np.sum(j_ps_nodc ** 2))
    var_j = float(np.sum(j_ps_nodc))
    # Repo convention: B_0 = {0, +-1, +-2}^d for C_7, {0, +-1}^d for C_5;
    # B_{>=1} = complement (at least one coordinate in {+- floor(n/2)})
    max_b0 = 2 if n == 7 else 1
    in_B0 = np.ones(shape, dtype=bool)
    for gd in grid_d:
        in_B0 &= (gd <= max_b0)
    in_Bge1 = ~in_B0
    b0_leak_j = float(np.sum(j_ps[in_B0 & (~is_zero)])) / var_j if var_j > 0 else 0.0
    bge1_share_j = float(np.sum(j_ps[in_Bge1])) / var_j if var_j > 0 else 0.0
    assert abs((b0_leak_j + bge1_share_j) - 1.0) < 1e-12

    # Exact Lovasz Shell-1 identity (Theorem A of p1_ac_w3) WITH exact B_0 leakage term
    u1 = U1_C7 if n == 7 else U1_C5
    theta = VARTHETA_C7 if n == 7 else SQRT5
    KL_r = r.copy()
    for ax in range(d):
        KL_r = KL_r + u1 * (np.roll(KL_r, 1, axis=ax) + np.roll(KL_r, -1, axis=ax))
    in_S1 = (c2 == 1) & (c3 == 0)
    q_w = np.where(in_S1, u1 ** c1.astype(np.float64), 0.0)
    mu = (M * M) / float(N)
    s1_q_over_mu = float(np.sum(q_w * r) / np.sum(q_w)) / mu

    z_hw1 = (c1 == 1) & (c2 == 0) & (c3 == 0)
    kl_r_hw1_mean = float(np.mean(KL_r[z_hw1]))
    # Exact identity: E_q[r(2,w')] = (mean_{|z|_1=1}(KL_r(z)) - u1*M) / (u1 * (1+2u1)^{d-1})
    rhs_exact = ((kl_r_hw1_mean - u1 * M) / (u1 * ((1.0 + 2.0 * u1) ** (d - 1)))) / mu
    id_err = abs(s1_q_over_mu - rhs_exact)
    assert id_err < 1e-11, f"{name}: shell-1 identity err {id_err}"

    # Decompose KL_r(e_1) = M * (M / theta^d) + sum_{chi in B_0 \ {0}} lambda_L(chi) |xhat(chi)|^2
    # Wait: (K_L)_hat(chi) = prod_j (1 + 2 u1 cos(2pi chi_j / n)) >= 0, vanishes identically on B_{>=1}!
    # And (K_L)_hat(0) = (1 + 2 u1)^d = (n / theta)^d, so DC term is (1/N) * (n/theta)^d * M^2 = M^2 / theta^d!
    # Wait: Check the exact B_0 decomposition of KL_r(e_1):
    #   KL_r(z) = (1/N) sum_{chi in B_0} (K_L)_hat(chi) |xhat(chi)|^2 cos(2pi chi.z / n)
    # At z = e_1:
    #   KL_r(e_1) = M^2 / theta^d + (1/N) sum_{chi in B_0 \ {0}} (K_L)_hat(chi) |xhat(chi)|^2 cos(2pi chi_1 / n).
    # For M = theta^d, KL_r(e_1) = M identically and all B_0\{0} terms vanish identically!
    dc_kl = (M * M) / (theta ** d)
    b0_shift_kl_over_M = (kl_r_hw1_mean - dc_kl) / M
    s1_pred_b0_zero_over_mu = ((M * (1.0 - u1) / u1) / ((n / theta) ** (d - 1))) / mu
    s1_b0_contrib_over_mu = ((kl_r_hw1_mean - M) / (u1 * ((1.0 + 2.0 * u1) ** (d - 1)))) / mu
    # Also exact (M/theta^d - 1) factor when B_0 = 0
    s1_from_dc_over_mu = ((dc_kl - u1 * M) / (u1 * ((1.0 + 2.0 * u1) ** (d - 1)))) / mu

    return {
        "name": name,
        "n": n,
        "d": d,
        "N": N,
        "M": M,
        "indep_max_y": max_y,
        "G2_over_M3": g2_over_m3,
        "M2_I": m2_i,
        "tilde_alpha_J": tilde_alpha,
        "M2_J": m2_j,
        "J_B0_vanishing_leak_share": b0_leak_j,
        "J_Bge1_active_share": bge1_share_j,
        "S1_q_over_mu": s1_q_over_mu,
        "S1_pred_if_B0_zero_over_mu": s1_pred_b0_zero_over_mu,
        "S1_from_DC_only_over_mu": s1_from_dc_over_mu,
        "S1_B0_shift_from_M_over_mu": s1_b0_contrib_over_mu,
        "KL_r_hw1_over_M": kl_r_hw1_mean / M,
        "KL_r_DC_over_M": dc_kl / M,
        "KL_r_B0_shift_over_M": b0_shift_kl_over_M,
        "shell1_identity_err": id_err,
    }


def kkt_m2_j_floor_audit(dims: list[int]) -> list[dict[str, Any]]:
    """Compare unconstrained vs B_0=0 (k3>=1) exact KKT lower bound on M2(J)."""
    cs = [math.cos(math.pi * a / 7.0) ** 2 for a in (0, 1, 2, 3)]
    rows = []
    for d in dims:
        alpha = (VARTHETA_C7 / 7.0) ** d
        tilde_alpha = (2.0 * VARTHETA_C7 / 7.0) ** d
        S_val = 1.0 / alpha - 1.0
        C_val = 1.0 / tilde_alpha - 1.0
        N = 7.0 ** d
        out: dict[str, Any] = {
            "d": d,
            "baseline_3_7_d": (3.0 / 7.0) ** d,
        }
        for key, restrict_k3 in (("all_nondc", False), ("b0_zero_k3_ge1", True)):
            shells = []
            for k0 in range(d + 1):
                for k1 in range(d + 1 - k0):
                    for k2 in range(d + 1 - k0 - k1):
                        k3 = d - k0 - k1 - k2
                        if k0 == d:
                            continue
                        if restrict_k3 and k3 == 0:
                            continue
                        cnt = (
                            math.comb(d, k0)
                            * math.comb(d - k0, k1)
                            * math.comb(d - k0 - k1, k2)
                            * (2 ** (k1 + k2 + k3))
                        )
                        q = (cs[0] ** k0) * (cs[1] ** k1) * (cs[2] ** k2) * (cs[3] ** k3)
                        shells.append((cnt, q))
            cnts = np.array([s[0] for s in shells], dtype=np.float64)
            qs = np.array([s[1] for s in shells], dtype=np.float64)
            q2 = qs * qs
            scale_b = 2.0 * C_val / N
            scale_a = scale_b * (C_val / S_val)
            scale_obj = C_val * scale_b

            def fg(t: np.ndarray) -> tuple[float, np.ndarray]:
                a, b = float(t[0]) * scale_a, float(t[1]) * scale_b
                lin = a + b * qs
                x = np.clip(lin / (2.0 * q2), 0.0, 1.0)
                val = a * S_val + b * C_val - float(np.sum(cnts * (lin * x - q2 * x * x)))
                ga = -(S_val - float(np.sum(cnts * x))) * scale_a / scale_obj
                gb = -(C_val - float(np.sum(cnts * qs * x))) * scale_b / scale_obj
                return -val / scale_obj, np.array([ga, gb], dtype=np.float64)

            res = minimize(fg, np.array([0.0, 1.0]), jac=True, method="BFGS", options={"gtol": 1e-12})
            a, b = float(res.x[0]) * scale_a, float(res.x[1]) * scale_b
            x = np.clip((a + b * qs) / (2.0 * q2), 0.0, 1.0)
            rs = abs(float(np.sum(cnts * x)) - S_val) / S_val
            rc = abs(float(np.sum(cnts * qs * x)) - C_val) / C_val
            obj = float(np.sum(cnts * q2 * x * x))
            assert rs < 1e-8 and rc < 1e-8
            out[key] = obj
            out[f"{key}_max_rel_res"] = max(rs, rc)
        out["b0_zero_over_all"] = out["b0_zero_k3_ge1"] / out["all_nondc"]
        out["baseline_over_b0_zero"] = out["baseline_3_7_d"] / out["b0_zero_k3_ge1"]
        rows.append(out)
    return rows


def audit_km_diagonal_dominance(dims: list[int]) -> list[dict[str, Any]]:
    rows = []
    for d in dims:
        log_N = d * math.log(7.0)
        log_alpha = d * math.log(VARTHETA_C7 / 7.0)
        alpha = math.exp(log_alpha)
        beta_D = math.exp(d * math.log(3.0 / 7.0)) * (1.0 - 3.0 ** (-d))
        p_diag = log_N / (-log_alpha)
        p_km = 1.0 - math.log(beta_D) / math.log(2.0)
        p2_diag_lb = (1.0 + beta_D) - math.exp(-log_N - 2.0 * log_alpha)
        # Exact check of p=3 diagonal-subtracted KM bound:
        # 1 - 1/N - 3*(1-alpha)/M + 3*beta_D - (1/N)*(1/alpha - 1)^3
        # Using log-safe difference for d <= 20
        p3_val = None
        if d <= 20:
            N = 7.0 ** d
            M = VARTHETA_C7 ** d
            d0 = 1.0 / alpha - 1.0
            p3_val = 1.0 - 1.0 / N - 3.0 * (1.0 - alpha) / M + 3.0 * beta_D - (d0 ** 3) / N
        rows.append({
            "d": d,
            "two_alpha": 2.0 * alpha,
            "p_diag_crit": p_diag,
            "p_km_cross": p_km,
            "p2_diag_subtracted_lb": p2_diag_lb,
            "p3_diag_subtracted_lb": p3_val,
        })
    return rows


def audit_d6_d7_forensics() -> dict[str, Any]:
    out: dict[str, Any] = {}
    pts6 = load_witness(STAGED_C7[2][2], "txt")
    phi6 = (pts6[:, 4] ** 2 + 4 * pts6[:, 4]) % 7
    out["d6_1109"] = {
        "M": int(len(pts6)),
        "coord4_hist": np.bincount(pts6[:, 4], minlength=7).tolist(),
        "phase_x4sq_4x4_hist": np.bincount(phi6, minlength=7).tolist(),
        "phase_bias": float(abs(np.sum(np.exp(2j * math.pi * phi6 / 7.0))) / len(pts6)),
    }
    for name, idx_path, pair, coeffs in (
        ("d7_3670", 3, (4, 5), (2, 6, 3)),
        ("d7_3686", 4, (5, 6), (2, 6, 2)),
    ):
        pts = load_witness(STAGED_C7[idx_path][2], "txt")
        a, b = pair
        c_xy, c_x, c_y = coeffs
        grid = np.zeros((7, 7), dtype=np.int64)
        for u, v in pts[:, [a, b]]:
            grid[int(u), int(v)] += 1
        phi = (c_xy * pts[:, a] * pts[:, b] + c_x * pts[:, a] + c_y * pts[:, b]) % 7
        phist = np.bincount(phi, minlength=7)
        top3 = max(int(phist[t] + phist[(t + 1) % 7] + phist[(t + 2) % 7]) for t in range(7))
        dominant = [(u, v, int(grid[u, v])) for u in range(7) for v in range(7) if grid[u, v] >= 300]
        off_fiber = [(u, v, int(grid[u, v])) for u in range(7) for v in range(7) if 0 < grid[u, v] < 300]
        dom_pts = sum(c for _, _, c in dominant)
        off_pts = sum(c for _, _, c in off_fiber)
        # Check C_7^2 conflicts among dominant 10 pairs
        dom_conflicts = 0
        for i in range(len(dominant)):
            for j in range(i + 1, len(dominant)):
                du = min((dominant[i][0] - dominant[j][0]) % 7, (dominant[j][0] - dominant[i][0]) % 7)
                dv = min((dominant[i][1] - dominant[j][1]) % 7, (dominant[j][1] - dominant[i][1]) % 7)
                if max(du, dv) <= 1:
                    dom_conflicts += 1
        out[name] = {
            "M": int(len(pts)),
            "pair": list(pair),
            "dominant_ge300_pairs": len(dominant),
            "dominant_points_total": int(dom_pts),
            "dominant_counts_sorted": sorted(c for _, _, c in dominant),
            "dominant_c7sq_conflicts": int(dom_conflicts),
            "off_fiber_nonzero_pairs": len(off_fiber),
            "off_fiber_points_total": int(off_pts),
            "off_fiber_counts_sorted": sorted(c for _, _, c in off_fiber),
            "phase_hist": phist.tolist(),
            "phase_bias": float(abs(np.sum(np.exp(2j * math.pi * phi / 7.0))) / len(pts)),
            "phase_top3_shells_count": int(top3),
            "phase_top3_shells_frac": float(top3 / len(pts)),
        }
    return out


def audit_worker_schemas_and_cross_checks(lead_codes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    tmpl_path = (
        REPO_ROOT
        / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/templates/SUBMISSION_TEMPLATE.json"
    )
    req_keys = set(json.loads(tmpl_path.read_text(encoding="utf-8")).keys())
    ex_buckets = json.loads(
        (
            REPO_ROOT
            / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/exclusion_buckets.json"
        ).read_text(encoding="utf-8")
    )
    valid_bucket_ids = {b["id"] for b in ex_buckets["buckets"]}

    workers: dict[str, Any] = {}
    for w in ("p1_ac_w1", "p1_ac_w2", "p1_ac_w3"):
        wdir = SUBTEAM_DIR / w
        sub = json.loads((wdir / "submission.json").read_text(encoding="utf-8"))
        files = sub["scripts"] + sub["outputs"] + sub["files"]
        buckets = sub["closed_bucket_check"]["closest_buckets"]
        workers[w] = {
            "status": sub["status"],
            "valid_status": sub["status"] in VALID_STATUSES,
            "is_candidate": bool(sub["is_candidate"]),
            "gate_passed": bool(sub["gate_passed"]),
            "schema_missing_keys": sorted(req_keys - set(sub.keys())),
            "schema_extra_keys": sorted(set(sub.keys()) - req_keys),
            "all_listed_files_exist": all((wdir / f).is_file() for f in files),
            "closest_buckets": buckets,
            "all_bucket_ids_valid": all(b in valid_bucket_ids for b in buckets),
        }

    # Exact numerical cross-checks across w1, w2, w3 vs lead recomputation
    w1_out = json.loads((SUBTEAM_DIR / "p1_ac_w1" / "output.json").read_text(encoding="utf-8"))
    w2_out = json.loads((SUBTEAM_DIR / "p1_ac_w2" / "output.json").read_text(encoding="utf-8"))
    w3_out = json.loads((SUBTEAM_DIR / "p1_ac_w3" / "output.json").read_text(encoding="utf-8"))
    w3_sb = json.loads((SUBTEAM_DIR / "p1_ac_w3" / "shell_bump_check.json").read_text(encoding="utf-8"))
    w3_sw = json.loads((SUBTEAM_DIR / "p1_ac_w3" / "autocorr_ek_sweep.json").read_text(encoding="utf-8"))

    w1_map = {r["name"]: r for r in w1_out["datasets"]}
    w2_map = {r["name"]: r for r in w2_out["witness_results"]}
    w3_map = {r["name"]: r for r in w3_out["staged_records"] + w3_out["small_c7"] + w3_out["c5_controls"]}
    w3_sb_map = {r["name"]: r for r in w3_sb["exact_identity_and_staged_records"] + w3_sb["c7_small"] + w3_sb["c5_controls"]}

    pairs = [
        ("d4_108", "C7_p4_108", "C7_4_rec108", "d4_108"),
        ("d5_367", "C7_p5_367", "C7_5_rec367", "d5_367"),
        ("d6_1109", "C7_p6_1109", "C7_6_rec1109", "d6_1109"),
        ("d7_3670", "C7_p7_3670", "C7_7_rec3670", "d7_3670"),
        ("d7_3686", "C7_p7_3686", "C7_7_rec3686", "d7_3686"),
        ("C5_d4_25_nl", "C5_p4_nonlin25", "C5_4_nl_keyed_flat", "C5_d4_25_nl_keyed_flat"),
    ]
    cross = []
    max_m2_i_err = 0.0
    max_g2_m3_err = 0.0
    max_m2_j_err = 0.0
    max_s1_err = 0.0
    for lk, k1, k2, k3 in pairs:
        lc = lead_codes[lk]
        err_m2_i = abs(lc["M2_I"] - w1_map[k1]["M_p_I"]["p2"])
        err_g2_w2 = abs(lc["G2_over_M3"] - w2_map[k2]["U2"]["G2_over_M3"])
        err_g2_w3 = abs(lc["G2_over_M3"] - w3_map[k3]["ss_ratios"]["E2_over_M3"])
        err_m2_j = abs(lc["M2_J"] - w1_map[k1]["cube_J"]["M_p_J"]["p2"])
        err_s1 = abs(lc["S1_q_over_mu"] - w3_sb_map[k3]["S1_q_mean_over_mu"])
        # Confirm w1's field b0_share_J equals repo's B_{>=1} active share!
        err_bge1 = abs(lc["J_Bge1_active_share"] - w1_map[k1]["cube_J"]["b0_share_J"])
        assert err_bge1 < 1e-12, f"{lk}: b0_share_J naming mismatch check failed ({err_bge1})"
        max_m2_i_err = max(max_m2_i_err, err_m2_i)
        max_g2_m3_err = max(max_g2_m3_err, err_g2_w2, err_g2_w3)
        max_m2_j_err = max(max_m2_j_err, err_m2_j)
        max_s1_err = max(max_s1_err, err_s1)
        cross.append({
            "lead_name": lk,
            "err_M2_I_vs_w1": err_m2_i,
            "err_G2_M3_vs_w2": err_g2_w2,
            "err_G2_M3_vs_w3": err_g2_w3,
            "err_M2_J_vs_w1": err_m2_j,
            "err_S1_q_vs_w3": err_s1,
            "err_w1_b0_share_J_eq_repo_Bge1": err_bge1,
        })

    # Verify w3 autocorr_ek_sweep min_max_s_nondiag == exact gamma_tilde_d for C7 d=1..8 and C5 d=1..4
    sweep_diffs_c7 = []
    for r in w3_sw["c7_at_vartheta"]:
        d = r["d"]
        M = VARTHETA_C7 ** d
        N = 7.0 ** d
        gt = GAMMA_C7 * (1.0 - (3.0 / 7.0) ** d) / (1.0 - VARTHETA_C7 ** (-d))
        sweep_diffs_c7.append(abs(r["min_max_s_nondiag"] - gt))
    sweep_diffs_c5 = []
    for r in w3_sw["c5_at_sqrt5"]:
        d = r["d"]
        gt = GAMMA_C5 * (1.0 - (3.0 / 5.0) ** d) / (1.0 - SQRT5 ** (-d))
        sweep_diffs_c5.append(abs(r["min_max_s_nondiag"] - gt))

    return {
        "workers": workers,
        "cross_checks": cross,
        "max_errors": {
            "M2_I_vs_w1": max_m2_i_err,
            "G2_M3_vs_w2_w3": max_g2_m3_err,
            "M2_J_vs_w1": max_m2_j_err,
            "S1_q_vs_w3": max_s1_err,
            "w3_sweep_min_max_s_vs_exact_C7_d1_8": max(sweep_diffs_c7),
            "w3_sweep_min_max_s_vs_exact_C5_d1_4": max(sweep_diffs_c5),
        },
        "w3_d3_note": {
            "w3_small_c7_d3": [(x["name"], x["M"]) for x in w3_out["small_c7"] if x["d"] == 3],
            "lead_verified_d3_33_S1_q": lead_codes["d3_33"]["S1_q_over_mu"],
        },
        "w1_naming_clarification": (
            "p1_ac_w1's output field cube_J.b0_share_J equals the repo's B_{>=1} active-support "
            "variance share (at least one coordinate in {+- floor(n/2)}, max diff < 1e-12), "
            "NOT the vanishing low-frequency subspace B_0."
        ),
    }


def main() -> int:
    t0 = time.monotonic()

    # 1. Independently load, verify independence, and analyze all canonical & staged codes
    code_specs = [
        ("C5_d2_5", 5, build_c5_linear(1)),
        ("C5_d4_25_lin", 5, build_c5_linear(2)),
        ("C5_d4_25_nl", 5, build_c5_nonlin_keyed_flat(2)),
        ("C5_d6_125_nl", 5, build_c5_nonlin_keyed_flat(3)),
        ("d1_3", 7, np.asarray([[0], [2], [4]], dtype=np.int64)),
        ("d2_10", 7, np.asarray([[0, 0], [0, 2], [1, 4], [2, 0], [2, 2], [3, 4], [4, 1], [4, 6], [5, 3], [6, 5]], dtype=np.int64)),
        ("d3_33", 7, decode_base(C7_POW3_33_CODES, 7, 3)),
    ]
    for name, _, path, fmt in STAGED_C7:
        code_specs.append((name, 7, load_witness(path, fmt)))

    lead_codes = {name: verify_and_analyze_code(name, n, pts) for name, n, pts in code_specs}

    # 2. Tightened KKT floor (unconstrained vs B_0 = 0) and KM diagonal-spike audit
    kkt_audit = kkt_m2_j_floor_audit(list(range(1, 11)))
    km_audit = audit_km_diagonal_dominance([1, 2, 3, 4, 5, 6, 7, 10, 20, 50])

    # 3. Forensic audit of d=6 (1109) and d=7 (3670, 3686)
    forensics = audit_d6_d7_forensics()

    # 4. Worker schema + cross-verification audit
    worker_audit = audit_worker_schemas_and_cross_checks(lead_codes)

    # 5. Cross-worker combination analytic checks
    frac_const_r_check = {
        "four_vartheta_over_7": (4.0 * VARTHETA_C7) / 7.0,
        "strictly_lt_2": (4.0 * VARTHETA_C7) / 7.0 < 2.0,
        "vartheta_sq_over_7_le_vartheta": (VARTHETA_C7 ** 2) / 7.0 <= VARTHETA_C7,
        "note": (
            "On fractional P_d(vartheta), constant r(z) === M^2/N satisfies sum r = M^2, "
            "r(0) = (vartheta^2/7)^d <= vartheta^d, B_0 = 0, r_hat >= 0, and "
            "mu_B . r = (4*vartheta/7)^d * M < 2^d * M identically for all d >= 1."
        ),
    }
    shell1_vs_c5 = {
        "gamma_C7": GAMMA_C7,
        "gamma_C5": GAMMA_C5,
        "k_over_d_thresh_C7": math.log(7.0) / math.log(GAMMA_C7),
        "k_over_d_thresh_C5": math.log(5.0) / math.log(GAMMA_C5),
        "b_core_first_k_gt1_C7": next(k for k in range(2, 60) if ((1.0 + 2.0 ** (1 - k)) / 7.0) * ((7.0 / (2.0 * VARTHETA_C7)) ** k) > 1.0),
        "b_core_first_k_gt1_C5": next(k for k in range(2, 60) if ((1.0 + 2.0 ** (1 - k)) / 5.0) * ((5.0 / (2.0 * SQRT5)) ** k) > 1.0),
        "step_4ap_check_mod7": {
            "3_times_0_mod7": (3 * 0) % 7,
            "3_times_2_mod7": (3 * 2) % 7,
            "3_times_5_mod7": (3 * 5) % 7,
            "note": "s in {0,2,5}^d \\ {0} implies 3s in {0,1,6}^d \\ {0} = edges of C_7^{boxtimes d}, so 4-APs with step in {-2,0,2}^d are strictly ruled out by independence alone.",
        },
    }

    payload = {
        "agent": "p1_ac_lead",
        "pod": "pod1_transplant",
        "subteam": "additive_combinatorics",
        "verdict": {
            "is_candidate": False,
            "gate_passed": False,
            "status": "killed",
            "reason": (
                "No genuinely viable Species 1 or Species 2 candidate breaks C_5 calibration "
                "and separates Theta(C_7) < vartheta(C_7) across all 7^d coordinates; "
                "verify_candidate.py was intentionally not run on vacuous metrics "
                "(e.g. ||f_I||_p >= beta_D^{1/p}, Theta(d*(3/7)^d) -> 0, or gamma(C_7)-1 which also holds on tight C_5^d)."
            ),
        },
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "sqrt5": SQRT5,
            "u1_C7": U1_C7,
            "gamma_C7": GAMMA_C7,
            "u1_C5": U1_C5,
            "gamma_C5": GAMMA_C5,
        },
        "worker_audit": worker_audit,
        "verified_codes": lead_codes,
        "kkt_m2_j_b0_zero_audit": kkt_audit,
        "km_diagonal_dominance_audit": km_audit,
        "d6_d7_forensics": forensics,
        "analytic_cross_checks": {
            "fractional_constant_r_collapse": frac_const_r_check,
            "shell1_and_b_core_and_4ap": shell1_vs_c5,
        },
        "runtime_seconds": round(time.monotonic() - t0, 3),
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"p1_ac_lead audit finished in {payload['runtime_seconds']}s | wrote {out_path.name}")
    print("Worker schema checks:")
    for w, info in worker_audit["workers"].items():
        print(f"  {w}: status={info['status']} is_cand={info['is_candidate']} schema_ok={not info['schema_missing_keys'] and not info['schema_extra_keys']} files_ok={info['all_listed_files_exist']} buckets={info['closest_buckets']}")
    print("Max cross-worker discrepancies:", json.dumps(worker_audit["max_errors"]))
    print(f"d=7 3686 exact 2D (5,6) fiber split: {forensics['d7_3686']['dominant_ge300_pairs']} dominant pairs = {forensics['d7_3686']['dominant_points_total']} pts + {forensics['d7_3686']['off_fiber_nonzero_pairs']} off-fiber pairs = {forensics['d7_3686']['off_fiber_points_total']} pts")
    print(f"KKT M2(J) at d=7: all={kkt_audit[6]['all_nondc']:.3e}, B0=0={kkt_audit[6]['b0_zero_k3_ge1']:.3e}, (3/7)^7={kkt_audit[6]['baseline_3_7_d']:.3e} ({kkt_audit[6]['baseline_over_b0_zero']:.1f}x above B0=0 floor)")
    print(f"Verified d3_33: S1_q={lead_codes['d3_33']['S1_q_over_mu']:.6f}, J_B0_leak={lead_codes['d3_33']['J_B0_vanishing_leak_share']:.4f}, J_Bge1={lead_codes['d3_33']['J_Bge1_active_share']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
