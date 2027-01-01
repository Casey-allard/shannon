#!/usr/bin/env python3
"""Move 126 Track 1 verifier: weighted-Lovasz curvature spectrum c_2(C_p, k),
universal plateau phase transition w_1*(C_p) = 1/2, and Shift-Max weighted Lovasz
calibration & real-code audit (Theorem 126.1).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_curvature_and_plateau.json"


def check_is_cycle(p: int, pts: list[tuple[int, ...]]) -> bool:
    d = len(pts[0])
    n = len(pts)
    if len(set(pts)) != n:
        return False
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            conflict = True
            for ax in range(d):
                diff = (pi[ax] - pj[ax]) % p
                if diff > 1 and diff < p - 1:
                    conflict = False
                    break
            if conflict:
                return False
    return True


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def load_c7_witnesses() -> dict[str, tuple[int, list[tuple[int, ...]]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = build_i10_c7()

    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        w33 = json.load(f)
    i33 = [tuple(int(c) for c in pt) for pt in w33["points"]]
    assert len(i33) == 33

    def load_txt(rel: str, expected_len: int, expected_d: int) -> list[tuple[int, ...]]:
        path = REPO_ROOT / rel
        pts = []
        with path.open() as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue
                parts = s.split() if " " in s else list(s)
                pt = tuple(int(c) for c in parts)
                assert len(pt) == expected_d
                pts.append(pt)
        assert len(pts) == expected_len
        return pts

    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)

    out = {
        "I_3": (1, i3),
        "I_10": (2, i10),
        "I_33": (3, i33),
        "I_108": (4, i108),
        "I_367": (5, i367),
    }
    for name, (d, pts) in out.items():
        assert len(pts[0]) == d
        assert check_is_cycle(7, pts), f"Invalid C_7^{d} witness: {name}"
    return out


def vt_weighted_cycle(p: int, w: np.ndarray, tol: float = 1e-10) -> float:
    w = np.asarray(w, dtype=float)
    assert w.shape == (p,) and np.all(w >= -1e-15)
    s = np.sqrt(np.maximum(w, 0.0))
    Wmat = np.outer(s, s)
    X = cp.Variable((p, p), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, (i + 1) % p] == 0 for i in range(p)]
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=tol,
        tol_gap_rel=tol,
        tol_feas=tol,
        max_iter=500,
    )
    assert prob.status == cp.OPTIMAL, f"CLARABEL status={prob.status} for p={p}"
    return float(prob.value)


def exact_c2_formula(p: int, k: int) -> dict[str, float]:
    h = (p - 1) // 2
    assert 1 <= k <= h
    u1 = 1.0 / (2.0 * math.cos(math.pi / p))
    mu = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / p) for m in range(p)]
    idx = np.arange(p, dtype=float)
    Q0 = np.eye(p)
    for i in range(p):
        Q0[i, (i + 1) % p] = u1
        Q0[(i + 1) % p, i] = u1
    Q0p = np.linalg.pinv(Q0, rcond=1e-13)
    eh_c = np.cos(2.0 * math.pi * h * idx / p)
    eh_c /= np.linalg.norm(eh_c)
    eh_s = np.sin(2.0 * math.pi * h * idx / p)
    eh_s /= np.linalg.norm(eh_s)
    N2 = np.column_stack([eh_c, eh_s])

    dY = np.zeros((p, p))
    for i in range(p):
        v = math.cos(2.0 * math.pi * k * (i + 0.5) / p)
        dY[i, (i + 1) % p] = v
        dY[(i + 1) % p, i] = v

    null_proj = N2.T @ dY @ N2
    null_norm = float(np.linalg.norm(null_proj, ord="fro"))
    schur_err = 0.0
    s_k = 0.0

    if k == 1:
        assert null_norm > 0.5, f"Expected nonzero nullspace lock at k=1 for C_{p}"
        c2 = 0.25 * (mu[0] / mu[1] - 1.0)
        regime = "nullspace_locked"
    elif k == h:
        # At k = h, c_h lies directly in the nullspace {+-h} of Q_0 (mu_h = 0),
        # while h +- h = {0, -1 mod p} misses {+-h}, so N2^T dY_h N2 = 0.
        assert null_norm < 1e-13, f"Expected zero nullspace proj at k=h for C_{p}, got {null_norm}"
        c2 = mu[0] / mu[1]
        assert abs(c2 - (1.0 + 4.0 * 0.25 * (mu[0] / mu[1] - 1.0))) < 1e-14
        regime = "critical_nullspace"
    else:
        assert null_norm < 1e-13, f"Expected zero nullspace proj at p={p}, k={k}, got {null_norm}"
        schur_mat = N2.T @ (dY @ Q0p @ dY) @ N2
        s_k = (
            math.cos(math.pi * (k - 1) / p) ** 2 / mu[(h + k) % p]
            + math.cos(math.pi * (k + 1) / p) ** 2 / mu[(h - k) % p]
        )
        schur_err = float(np.linalg.norm(schur_mat - s_k * np.eye(2), ord="fro"))
        assert schur_err < 1e-13, f"Schur error {schur_err} for C_{p} k={k}"
        # Simplified closed form:
        cos_k2 = math.cos(math.pi * k / p) ** 2
        c2 = (mu[0] * u1 * s_k) / (4.0 * (cos_k2 + u1 * mu[k] * s_k)) - 0.25
        # Cross-check against quadratic minimization F(alpha) = A*alpha^2 - B*alpha + C
        c_p = 2.0 * math.cos(math.pi * k / p) / mu[0]
        A_c = (mu[0] / (2.0 * mu[k])) * (c_p ** 2) + (2.0 * u1 / mu[0]) * s_k
        B_c = (mu[0] / (2.0 * mu[k])) * c_p
        C_c = (mu[0] / (8.0 * mu[k])) - 0.125
        c2_quad = 2.0 * (C_c - (B_c ** 2) / (4.0 * A_c))
        assert abs(c2 - c2_quad) < 1e-15
        regime = "interior_schur"

    return {
        "regime": regime,
        "c2_exact": c2,
        "nullspace_proj_fro": null_norm,
        "s_k": s_k,
        "schur_iso_err": schur_err,
        "mu0_over_muk": (mu[0] / mu[k]) if abs(mu[k]) > 1e-12 else None,
    }


def shift_max_convolution(p: int, d: int, pts: list[tuple[int, ...]], w: np.ndarray) -> dict[str, float]:
    """Compute exact max_s E_{X~I}[prod_j w(X_j + s_j)] via separable FFT."""
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    # sum_{x in I} prod_j w(x_j + s_j) = (1_I * w_rev^{otimes d})(s) where w_rev(a) = w(-a mod p)
    w_rev = w[(-np.arange(p)) % p]
    w_fft = np.fft.fft(w_rev)
    F = np.fft.fftn(arr)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = p
        F *= w_fft.reshape(shape)
    conv = np.fft.ifftn(F).real
    M = len(pts)
    w_bar = float(np.mean(w))
    expect_max = float(np.max(conv) / M)
    expect_min = float(np.min(conv) / M)
    expect_mean = float(np.mean(conv) / M)
    assert abs(expect_mean - w_bar ** d) < 1e-11 * max(1.0, w_bar ** d)
    peak_amp = expect_max / (w_bar ** d)
    return {
        "expect_max": expect_max,
        "expect_min": expect_min,
        "w_bar": w_bar,
        "peak_amp": peak_amp,
    }


def main() -> int:
    t0 = time.perf_counter()

    # 1. Calibration suite
    cal = cs.run_selftest()
    assert cal["status"] == "PASS"

    # 2. Exact closed-form curvature spectrum c_2(C_p, k) across p in {5, 7, 9, 11, 13}
    curvature_rows = []
    max_curv_err = 0.0
    max_schur_err = 0.0
    eps_coarse = 1.0e-2
    eps_fine = 5.0e-3
    asymp_k1 = []
    for p in [5, 7, 9, 11, 13]:
        h = (p - 1) // 2
        vt0 = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        idx = np.arange(p, dtype=float)
        for k in range(1, h + 1):
            info = exact_c2_formula(p, k)
            ck = np.cos(2.0 * math.pi * k * idx / p)
            vc_p = vt_weighted_cycle(p, 1.0 + eps_coarse * ck, tol=1e-10)
            vc_m = vt_weighted_cycle(p, 1.0 - eps_coarse * ck, tol=1e-10)
            vf_p = vt_weighted_cycle(p, 1.0 + eps_fine * ck, tol=1e-10)
            vf_m = vt_weighted_cycle(p, 1.0 - eps_fine * ck, tol=1e-10)
            c2_c = (vc_p + vc_m - 2.0 * vt0) / (vt0 * (eps_coarse ** 2))
            c2_f = (vf_p + vf_m - 2.0 * vt0) / (vt0 * (eps_fine ** 2))
            c2_rich = (4.0 * c2_f - c2_c) / 3.0
            abs_err = abs(c2_rich - info["c2_exact"])
            rel_err = abs_err / info["c2_exact"]
            max_curv_err = max(max_curv_err, rel_err)
            max_schur_err = max(max_schur_err, info["schur_iso_err"])
            assert rel_err < 1e-4, f"Curvature mismatch C_{p} k={k}: rich={c2_rich}, exact={info['c2_exact']}, rel_err={rel_err}"
            if k == 1:
                # Exact limit of p^2 * c_2(C_p, 1) as p -> inf:
                # mu_0 = 1 + 1/cos(pi/p) = 2 + pi^2/(2p^2) + ...
                # mu_1 = 1 + cos(2pi/p)/cos(pi/p) = 2 - 3pi^2/(2p^2) + ...
                # mu_0 / mu_1 - 1 = (2 pi^2 / p^2) / 2 = pi^2 / p^2 => c_2(C_p, 1) ~ pi^2 / (4 p^2)!
                asymp_k1.append({"p": p, "p2_c2": (p ** 2) * info["c2_exact"]})
            curvature_rows.append({
                "p": p,
                "k": k,
                "regime": info["regime"],
                "c2_exact": info["c2_exact"],
                "c2_sdp_coarse": c2_c,
                "c2_sdp_fine": c2_f,
                "c2_sdp_richardson": c2_rich,
                "abs_err": abs_err,
                "rel_err": rel_err,
                "s_k": info["s_k"],
                "schur_iso_err": info["schur_iso_err"],
                "nullspace_proj_fro": info["nullspace_proj_fro"],
            })

    # Also verify exact p -> inf limit of p^2 * c_2(C_p, 1) = pi^2 / 4 at large p
    p_big = 1001
    u1_big = 1.0 / (2.0 * math.cos(math.pi / p_big))
    c2_big = 0.25 * ((1.0 + 2.0 * u1_big) / (1.0 + 2.0 * u1_big * math.cos(2.0 * math.pi / p_big)) - 1.0)
    pi2_over_4 = (math.pi ** 2) / 4.0
    assert abs((p_big ** 2) * c2_big - pi2_over_4) < 1e-4

    # 3. Exact universal plateau phase transition w_1*(C_p) = 1/2
    plateau_rows = []
    for p in [5, 7, 9, 11, 13]:
        h = (p - 1) // 2
        w_half = np.ones(p)
        w_half[1] = 0.5
        w_half[p - 1] = 0.5

        # Exact fractional edge-clique cover of weight h = (p-1)/2
        y = np.zeros(p)
        y[0] = 0.5
        y[p - 1] = 0.5
        for j in range(1, h):
            y[2 * j] = 1.0
        assert abs(float(np.sum(y)) - h) < 1e-15
        for i in range(p):
            covered = y[(i - 1) % p] + y[i]
            assert abs(covered - w_half[i]) < 1e-15

        vt_half = vt_weighted_cycle(p, w_half, tol=1e-10)
        assert abs(vt_half - h) < 1e-8, f"C_{p} plateau failed: {vt_half} vs {h}"

        w_p01 = w_half.copy()
        w_p01[1] = 0.51
        w_p01[p - 1] = 0.51
        vt_p01 = vt_weighted_cycle(p, w_p01, tol=1e-10)
        assert vt_p01 > h + 5e-5, f"C_{p} w1=0.51 did not exit plateau: {vt_p01}"

        w_p05 = w_half.copy()
        w_p05[1] = 0.55
        w_p05[p - 1] = 0.55
        vt_p05 = vt_weighted_cycle(p, w_p05, tol=1e-10)
        assert vt_p05 > h + 5e-4, f"C_{p} w1=0.55 did not exit plateau: {vt_p05}"

        plateau_rows.append({
            "p": p,
            "alpha": h,
            "frac_cover_sum": float(np.sum(y)),
            "vt_at_0_50": vt_half,
            "err_at_0_50": abs(vt_half - h),
            "vt_at_0_51": vt_p01,
            "excess_0_51": vt_p01 - h,
            "vt_at_0_55": vt_p05,
            "excess_0_55": vt_p05 - h,
        })

    # 4. Shift-Max weighted Lovasz calibration (C_5^2, C_5^4 lin, C_5^4 nonlinear keyed-flat)
    i5_2 = [(x, (2 * x) % 5) for x in range(5)]
    i5_4_lin = [(a, b, (2 * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    i5_4_kf = cs.c5_nonlinear_keyed_flat_4d()
    assert check_is_cycle(5, i5_2)
    assert check_is_cycle(5, i5_4_lin)
    assert check_is_cycle(5, i5_4_kf)

    c5_weights = {
        "cos_k1_eps0.3": 1.0 + 0.3 * np.cos(2.0 * np.pi * 1 * np.arange(5) / 5),
        "cos_k2_eps0.3": 1.0 + 0.3 * np.cos(2.0 * np.pi * 2 * np.arange(5) / 5),
        "plateau_0.5": np.array([1.0, 0.5, 1.0, 1.0, 0.5]),
    }
    c5_vt = {wn: vt_weighted_cycle(5, w, tol=1e-10) for wn, w in c5_weights.items()}
    c5_cal_rows = []
    for cname, d, pts in [("C5_2", 2, i5_2), ("C5_4_lin", 4, i5_4_lin), ("C5_4_kf", 4, i5_4_kf)]:
        for wn, w in c5_weights.items():
            sm = shift_max_convolution(5, d, pts, w)
            vt_w = c5_vt[wn]
            ub = (vt_w ** d) / sm["expect_max"]
            rate_ub = ub ** (1.0 / d)
            assert len(pts) <= ub + 1e-10
            if wn.startswith("cos_"):
                assert abs(sm["peak_amp"] - 1.0) < 1e-12, f"{cname} {wn} peak_amp={sm['peak_amp']}"
            c5_cal_rows.append({
                "code": cname,
                "d": d,
                "M": len(pts),
                "weight": wn,
                "vt_w": vt_w,
                "peak_amp": sm["peak_amp"],
                "ub": ub,
                "rate_ub": rate_ub,
            })

    # 5. Shift-Max weighted Lovasz audit on C_7 witnesses I_3, I_10, I_33, I_108, I_367
    c7_w = load_c7_witnesses()
    idx7 = np.arange(7, dtype=float)
    c7_weights = {}
    for k in [1, 2, 3]:
        for eps in [0.3, 0.5]:
            c7_weights[f"cos_k{k}_eps{eps}"] = 1.0 + eps * np.cos(2.0 * np.pi * k * idx7 / 7)
    c7_weights["plateau_0.5"] = np.array([1.0, 0.5, 1.0, 1.0, 1.0, 1.0, 0.5])
    c7_vt = {wn: vt_weighted_cycle(7, w, tol=1e-10) for wn, w in c7_weights.items()}

    vt7 = cs.VARTHETA_C7
    c7_rows = []
    violations = 0
    best_per_code = {}
    for cname, (d, pts) in c7_w.items():
        M = len(pts)
        best_rate = float("inf")
        best_wn = ""
        for wn, w in c7_weights.items():
            sm = shift_max_convolution(7, d, pts, w)
            vt_w = c7_vt[wn]
            ub = (vt_w ** d) / sm["expect_max"]
            rate_ub = ub ** (1.0 / d)
            lovasz_cost = (vt_w / (vt7 * sm["w_bar"])) ** d
            if M > ub + 1e-9:
                violations += 1
            if rate_ub < best_rate:
                best_rate = rate_ub
                best_wn = wn
            c7_rows.append({
                "code": cname,
                "d": d,
                "M": M,
                "weight": wn,
                "vt_w": vt_w,
                "w_bar": sm["w_bar"],
                "peak_amp": sm["peak_amp"],
                "lovasz_cost": lovasz_cost,
                "ub": ub,
                "rate_ub": rate_ub,
                "beats_vt7": rate_ub < vt7 - 1e-9,
            })
        best_per_code[cname] = {
            "d": d,
            "M": M,
            "best_weight": best_wn,
            "best_rate_ub": best_rate,
            "beats_vt7_by": vt7 - best_rate,
        }
    assert violations == 0, f"Found {violations} Shift-Max violations!"

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "calibration_suite": cal,
        "curvature_summary": {
            "pairs_tested": len(curvature_rows),
            "max_rel_err_vs_richardson": max_curv_err,
            "max_schur_iso_err": max_schur_err,
            "asymp_p2_c2_k1": asymp_k1,
            "p1001_p2_c2_k1": (p_big ** 2) * c2_big,
            "pi2_over_4": pi2_over_4,
        },
        "curvature_table": curvature_rows,
        "plateau_table": plateau_rows,
        "c5_shift_max_calibration": c5_cal_rows,
        "c7_shift_max_violations": violations,
        "c7_shift_max_best": best_per_code,
        "c7_shift_max_table": c7_rows,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Track 1 PASS] elapsed={elapsed:.2f}s  pairs={len(curvature_rows)}  max_curv_rel_err={max_curv_err:.2e}  max_schur_err={max_schur_err:.2e}")
    print(f"  p=1001: p^2*c2(k=1) = {(p_big**2)*c2_big:.8f} (pi^2/4 = {pi2_over_4:.8f})")
    print(f"  plateau w1*=1/2 verified for p in [5,7,9,11,13] (max err={max(r['err_at_0_50'] for r in plateau_rows):.2e})")
    print(f"  C_5^2 / C_5^4_lin / C_5^4_kf cosine peak_amp = 1.0 (exact <1e-12)")
    print(f"  C_7 Shift-Max violations = {violations}; best rate_ub per code:")
    for cname, b in best_per_code.items():
        print(f"    {cname:6s} (d={b['d']}, M={b['M']:3d}): {b['best_rate_ub']:.6f}  (beats vt7 by {b['beats_vt7_by']:+.6f}) via {b['best_weight']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
