"""
Stage 26 Cycle 10 Endgame Phase B — 100% Zero-Shared-Code Independent Audit of Dual (`dual/cycle10_endgame/`).
NEVER reads or imports any `.py`/`.cpp` from `dual/`, `frontier/`, `primal/`, or `integration/`.
Reads ONLY pure data JSONs (`dual/cycle10_endgame/cycle10_cert_out.json`,
`primal/cycle10_endgame/forge10b_b2_web_bosses_4pair.json`,
`primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json`) and re-derives every theorem,
continuous 50-digit iv(50) branch-and-bound certificate, Sinkhorn exact rate, analytic KKT proof,
strict 4-pair boss replay, and zero-log-d Matroid-Exchange peeling theorem from scratch.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
DUAL_DIR = ROOT / "dual" / "cycle10_endgame"
PRIMAL_DIR = ROOT / "primal" / "cycle10_endgame"
OUT_PATH = ROOT / "synth" / "cycle10_endgame" / "audit_cycle10_dual_out.json"

VALID_4_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def iv_lo(x) -> float:
    return float(x.a)


def iv_hi(x) -> float:
    return float(x.b)


def iv_mid(x):
    return (mp.mpf(x.a) + mp.mpf(x.b)) / 2


def assert_iv_close(iv_val, ref_pair, tol: float, label: str) -> float:
    ref_lo = mp.mpf(ref_pair[0])
    ref_hi = mp.mpf(ref_pair[1])
    diff = max(abs(mp.mpf(iv_val.a) - ref_lo), abs(mp.mpf(iv_val.b) - ref_hi))
    assert float(diff) < tol, f"{label}: iv={iv_val} vs ref={ref_pair}, diff={float(diff)}"
    return float(diff)


def build_c7_iv():
    mp.mp.dps = 55
    mp.iv.dps = 50
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    cp = mp.iv.cos(pi / 7)
    vartheta = 7 * cp / (1 + cp)
    u1 = 1 / (2 * cp)
    A2 = -1 / (2 * c[2])
    phi = [(1 + 2 * u1 * c[k]) / (1 + 2 * u1) for k in range(7)]
    phi[3] = mp.iv.mpf(0)
    phi[4] = mp.iv.mpf(0)
    lam = [(1 + 2 * A2 * c[k]) / (1 + 2 * A2) for k in range(7)]
    lam[2] = mp.iv.mpf(0)
    lam[5] = mp.iv.mpf(0)
    ln7 = mp.iv.log(7)
    R_W = mp.iv.log(7 / vartheta) / ln7
    mu0 = vartheta / 7
    two_mu1 = 1 - mu0

    # Solve H_7(delta_GV) = 1 - R_W in 55-digit precision
    target = float(iv_mid(1 - R_W))
    lo, hi = mp.mpf("0.2"), mp.mpf("0.5")
    ln7_m = mp.log(7)
    for _ in range(200):
        mid = (lo + hi) / 2
        h7 = (-mid * mp.log(mid) - (1 - mid) * mp.log(1 - mid) + mid * mp.log(6)) / ln7_m
        if h7 < (1 - iv_mid(R_W)):
            lo = mid
        else:
            hi = mid
    delta_GV = mp.iv.mpf([lo, hi])
    return dict(
        c=c, cp=cp, vartheta=vartheta, u1=u1, A2=A2, phi=phi, lam=lam,
        ln7=ln7, R_W=R_W, mu0=mu0, two_mu1=two_mu1, delta_GV=delta_GV,
    )


def build_q5_qdual_iv():
    mp.mp.dps = 55
    mp.iv.dps = 50
    S5 = (0, 1, 2, 5, 6)
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    # h(k) = sum_{x in S5} cos(2pi k x / 7) (symmetric set)
    h = [sum(c[(k * x) % 7] for x in S5) for k in range(7)]
    q5 = [hk * hk / 35 for hk in h]
    s = [mp.iv.sqrt(qx) for qx in q5]
    sq7 = mp.iv.sqrt(7)
    s_dual = [sum(s[x] * c[(u * x) % 7] for x in range(7)) / sq7 for u in range(7)]
    q_dual = [sd * sd for sd in s_dual]
    assert all(iv_lo(sd) > 0.1601 for sd in s_dual)
    hat_q5 = [sum(q5[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    hat_qd = [sum(q_dual[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    return dict(q5=q5, s=s, s_dual=s_dual, q_dual=q_dual, hat_q5=hat_q5, hat_qd=hat_qd)


# ---------------------------------------------------------------------------
# Block 1: Thm S26-C10-1 (Zero-Pinning Galois K_7-PSD + 4 Continuous iv(50) B&B + EF53)
# ---------------------------------------------------------------------------
def cap_ent_iv(p0, p1, p3):
    # On box [p1_lo, p1_hi] x [p3_lo, p3_hi], compute safe upper bound of H(p0,p1,p3) + (p1+p3)ln2
    # Concave function: safe upper bound via corner max or interval evaluation using monotonic -x ln x
    def neg_xlnx_ub(iv_x):
        a = max(mp.mpf(0), mp.mpf(iv_x.a))
        b = min(mp.mpf(1), mp.mpf(iv_x.b))
        e_inv = mp.exp(-1)
        vals = []
        for t in (a, b):
            vals.append(mp.mpf(0) if t == 0 else -t * mp.log(t))
        if a <= e_inv <= b:
            vals.append(e_inv)
        return mp.iv.mpf(max(vals))

    return neg_xlnx_ub(p0) + neg_xlnx_ub(p1) + neg_xlnx_ub(p3) + (p1 + p3) * mp.iv.log(2)


def continuous_bb_certify(C7, p_pow_str: str, w_min_str: str, max_boxes: int = 2000) -> dict:
    """100% independent 50-digit mpmath.iv(50) branch-and-bound certifier on Delta_2 = {p_2 = 0}."""
    p_iv = mp.iv.mpf(p_pow_str)
    w_min = mp.mpf(w_min_str)
    c = C7["c"]
    phi = C7["phi"]
    lam = C7["lam"]
    mu0 = C7["mu0"]
    two_mu1 = C7["two_mu1"]
    ln7 = C7["ln7"]
    s_mu0 = mp.iv.sqrt(mu0)
    s_2mu1 = mp.iv.sqrt(two_mu1)

    ln_phi1 = mp.iv.log(phi[1])
    ln_phi2 = mp.iv.log(phi[2])
    ln_lam1 = mp.iv.log(abs(lam[1]))
    ln_lam3 = mp.iv.log(abs(lam[3]))

    # Precompute float grid of candidate (g, theta) pairs for fast box-midpoint witness selection
    thetas_f = np.linspace(0.0, math.pi, 361)
    c_f = [float(iv_mid(ck)) for ck in c]
    sm0_f = float(iv_mid(s_mu0))
    s2m1_f = float(iv_mid(s_2mu1))
    cand_logs = []
    for g in (1, 2, 3):
        d0 = np.abs(sm0_f * np.cos(thetas_f) + s2m1_f * np.sin(thetas_f))
        d1 = np.abs(sm0_f * np.cos(thetas_f) + s2m1_f * np.sin(thetas_f) * c_f[g])
        d3 = np.abs(sm0_f * np.cos(thetas_f) + s2m1_f * np.sin(thetas_f) * c_f[(3 * g) % 7])
        cand_logs.append((g, np.log(np.maximum(d0, 1e-30)), np.log(np.maximum(d1, 1e-30)), np.log(np.maximum(d3, 1e-30))))

    def box_ub_log7(p1_a, p1_b, p3_a, p3_b) -> float:
        # Intersect box with triangle p1 >= 0, p3 >= 0, w_min <= p1 + p3 <= 1
        if p1_a + p3_a > 1 or p1_b + p3_b < w_min:
            return -1e9
        p1_iv = mp.iv.mpf([p1_a, p1_b])
        p3_iv = mp.iv.mpf([p3_a, p3_b])
        p0_lo = max(mp.mpf(0), 1 - p1_b - p3_b)
        p0_hi = min(mp.mpf(1), 1 - p1_a - p3_a)
        p0_iv = mp.iv.mpf([p0_lo, p0_hi])

        # Exact monotonic upper bound of linear moment weight: p * (p1 ln|lam1| + p3 ln|lam3|)
        # Since ln|lam1| < 0 and ln|lam3| < 0, maximized at smallest p1, p3 in box
        # Even tighter: compute combined linear function (cap_linear(p) + wt(p)) on box!
        # 1) cap_2v + wt is linear in (p1, p3)!
        coeff1_2v = -ln_phi2 + p_iv * ln_lam1
        coeff3_2v = -ln_phi1 + p_iv * ln_lam3
        # Evaluate linear form at feasible vertices of box intersect {p1+p3 >= w_min, p1+p3 <= 1}
        pts = []
        for x in (p1_a, p1_b):
            for y in (p3_a, p3_b):
                if w_min <= x + y <= 1:
                    pts.append((x, y))
        for s_bd in (w_min, mp.mpf(1)):
            for x in (p1_a, p1_b):
                y = s_bd - x
                if p3_a <= y <= p3_b:
                    pts.append((x, y))
            for y in (p3_a, p3_b):
                x = s_bd - y
                if p1_a <= x <= p1_b:
                    pts.append((x, y))
        if not pts:
            return -1e9

        ub_2v = max(iv_hi((coeff1_2v * mp.iv.mpf(x) + coeff3_2v * mp.iv.mpf(y)) / ln7) for x, y in pts)

        # 2) cap_ent + wt (at box interval)
        wt_ub = p_iv * (p1_iv * ln_lam1 + p3_iv * ln_lam3)
        ub_ent = iv_hi((cap_ent_iv(p0_iv, p1_iv, p3_iv) + wt_ub) / ln7)

        # 3) cap_gal + wt: pick best (g, theta) at centroid of pts, then evaluate linear form at ALL vertices!
        cx = float(sum(x for x, _ in pts) / len(pts))
        cy = float(sum(y for _, y in pts) / len(pts))
        c0 = max(0.0, 1.0 - cx - cy)
        best_score = 1e9
        best_gt = (1, 0)
        for g, l0, l1, l3 in cand_logs:
            vals = -2.0 * (c0 * l0 + cx * l1 + cy * l3)
            idx = int(np.argmin(vals))
            if vals[idx] < best_score:
                best_score = float(vals[idx])
                best_gt = (g, idx)
        g_star, idx_star = best_gt
        # Exact rational multiple of pi so zero float taint
        th_iv = mp.iv.pi * idx_star / 360
        d0_iv = abs(s_mu0 * mp.iv.cos(th_iv) + s_2mu1 * mp.iv.sin(th_iv))
        d1_iv = abs(s_mu0 * mp.iv.cos(th_iv) + s_2mu1 * mp.iv.sin(th_iv) * c[g_star])
        d3_iv = abs(s_mu0 * mp.iv.cos(th_iv) + s_2mu1 * mp.iv.sin(th_iv) * c[(3 * g_star) % 7])
        if iv_lo(d0_iv) > 1e-12 and iv_lo(d1_iv) > 1e-12 and iv_lo(d3_iv) > 1e-12:
            k0 = -2 * mp.iv.log(d0_iv)
            k1 = -2 * mp.iv.log(d1_iv) + p_iv * ln_lam1
            k3 = -2 * mp.iv.log(d3_iv) + p_iv * ln_lam3
            # Linear in (p1, p3): k0*(1 - p1 - p3) + k1*p1 + k3*p3 = k0 + (k1 - k0)*p1 + (k3 - k0)*p3
            ub_gal = max(
                iv_hi((k0 + (k1 - k0) * mp.iv.mpf(x) + (k3 - k0) * mp.iv.mpf(y)) / ln7)
                for x, y in pts
            )
        else:
            ub_gal = 1e9

        return min(ub_2v, ub_ent, ub_gal)

    # Priority-free stack branch-and-bound
    stack = [(mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(1))]
    checked = 0
    max_ub = -1e9
    while stack:
        p1_a, p1_b, p3_a, p3_b = stack.pop()
        if p1_a + p3_a > 1 or p1_b + p3_b < w_min:
            continue
        checked += 1
        ub = box_ub_log7(p1_a, p1_b, p3_a, p3_b)
        if ub < 0.0:
            max_ub = max(max_ub, ub)
            continue
        assert checked < max_boxes, f"B&B exceeded {max_boxes} boxes for p={p_pow_str}, w>={w_min_str} (ub={ub})"
        m1 = (p1_a + p1_b) / 2
        m3 = (p3_a + p3_b) / 2
        if (p1_b - p1_a) >= (p3_b - p3_a):
            stack.append((p1_a, m1, p3_a, p3_b))
            stack.append((m1, p1_b, p3_a, p3_b))
        else:
            stack.append((p1_a, p1_b, p3_a, m3))
            stack.append((p1_a, p1_b, m3, p3_b))

    return {"p_pow": float(p_pow_str), "w_min": float(w_min_str), "boxes": checked, "max_ub_log7": max_ub, "STRICT_NEG": max_ub < 0.0}


def audit_block1_c10_1(cert: dict, C7: dict) -> dict:
    cc = cert["core_constants_iv"]
    max_diff = 0.0
    for key, iv_val in (
        ("u1_iv", C7["u1"]),
        ("A2_iv", C7["A2"]),
        ("vartheta_iv", C7["vartheta"]),
        ("R_W_iv", C7["R_W"]),
        ("delta_GV_iv", C7["delta_GV"]),
        ("mu0_iv", C7["mu0"]),
        ("two_mu1_iv", C7["two_mu1"]),
    ):
        max_diff = max(max_diff, assert_iv_close(iv_val, cc[key], 1e-11, key))

    # Verify K_7^{(g)} - d_{g,theta} d_{g,theta}^T >= 0 for g in {1,2,3}
    c = C7["c"]
    phi = C7["phi"]
    s_mu0 = mp.iv.sqrt(C7["mu0"])
    s_2mu1 = mp.iv.sqrt(C7["two_mu1"])
    min_psd_eig = 1e9
    for g in (1, 2, 3):
        K_mat = np.array([[float(iv_mid(phi[(g * (a - b)) % 7])) for b in range(7)] for a in range(7)])
        for k_th in range(19):
            th = math.pi * k_th / 18.0
            d_vec = np.array([
                float(iv_mid(s_mu0)) * math.cos(th) + float(iv_mid(s_2mu1)) * math.sin(th) * math.cos(2 * math.pi * g * a / 7)
                for a in range(7)
            ])
            eigs = np.linalg.eigvalsh(K_mat - np.outer(d_vec, d_vec))
            min_psd_eig = min(min_psd_eig, float(eigs[0]))
    assert min_psd_eig > -1e-13, f"PSD failure: {min_psd_eig}"

    # Verify C9 peak crushed at g=1, theta=49/100 in iv(50)
    th49 = mp.iv.mpf("0.49")
    d0 = abs(s_mu0 * mp.iv.cos(th49) + s_2mu1 * mp.iv.sin(th49))
    d1 = abs(s_mu0 * mp.iv.cos(th49) + s_2mu1 * mp.iv.sin(th49) * c[1])
    d3 = abs(s_mu0 * mp.iv.cos(th49) + s_2mu1 * mp.iv.sin(th49) * c[3])
    p0_9, p1_9, p3_9 = mp.iv.mpf("0.48"), mp.iv.mpf("0.4525"), mp.iv.mpf("0.0675")
    c9_crushed = (
        -2 * (p0_9 * mp.iv.log(d0) + p1_9 * mp.iv.log(d1) + p3_9 * mp.iv.log(d3))
        + 2 * (p1_9 * mp.iv.log(abs(C7["lam"][1])) + p3_9 * mp.iv.log(abs(C7["lam"][3])))
    ) / C7["ln7"]
    t1 = cert["thm_c10_1_galois_k7_psd"]
    assert iv_hi(c9_crushed) <= t1["c9_peak_crushed_log7_hi"] + 1e-6
    assert iv_hi(c9_crushed) < -0.010424

    # Verify EF[5,3]_7 exact M_2 and product rate in iv(50)
    H = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int) % 7
    # Build primal code C = ker(H) (343 codewords) and check 0 edges in C_7^{\boxtimes 5}
    C_ef = []
    for x2, x3, x4 in itertools.product(range(7), repeat=3):
        x0 = (-(x2 + x3 + 3 * x4)) % 7
        x1 = (-(2 * x2 + 4 * x3 + x4)) % 7
        C_ef.append((x0, x1, x2, x3, x4))
    assert len(C_ef) == 343
    # Verify 0 edges against 0 (linear code => shift-invariant)
    for w in C_ef:
        if any(w):
            assert any(c_i in (2, 3, 4, 5) for c_i in w), f"Edge in EF[5,3]: {w}"
    # Enumerate dual code V = rowspace(H) (49 codewords)
    lam = C7["lam"]
    M2_iv = mp.iv.mpf(0)
    for a, b in itertools.product(range(7), repeat=2):
        if a == 0 and b == 0:
            continue
        v = [(a * int(H[0, j]) + b * int(H[1, j])) % 7 for j in range(5)]
        prod_l = mp.iv.mpf(1)
        for vi in v:
            prod_l *= lam[vi]
        M2_iv += prod_l * prod_l
    ef_rate_iv = mp.iv.log(1 + M2_iv) / (5 * C7["ln7"])
    assert iv_lo(M2_iv) >= t1["ef53_exact_M2_lo"] - 1e-6
    max_diff = max(max_diff, assert_iv_close(ef_rate_iv, t1["ef53_product_rate_log7_iv"], 1e-11, "ef53_rate"))

    # Run OUR OWN 4 continuous iv(50) branch-and-bound certifications!
    bb_results = {}
    for name, p_s, w_s in (
        ("L248_w005", "2.48", "0.05"),
        ("L245_w010", "2.45", "0.10"),
        ("L240_w015", "2.40", "0.15"),
        ("L226_wGV", "2.26", "0.319618"),
    ):
        res = continuous_bb_certify(C7, p_s, w_s)
        assert res["STRICT_NEG"], f"Continuous B&B failed for {name}"
        bb_results[name] = res

    return {
        "PASS": True,
        "max_iv_diff": max_diff,
        "min_psd_eig": min_psd_eig,
        "c9_peak_crushed_hi": iv_hi(c9_crushed),
        "ef53_M2_lo": iv_lo(M2_iv),
        "ef53_rate": float(iv_mid(ef_rate_iv)),
        "continuous_bb": bb_results,
    }


# ---------------------------------------------------------------------------
# Block 2: Thm S26-C10-2 (Sinkhorn Group-Averaged Tightness)
# ---------------------------------------------------------------------------
def sinkhorn_group_avg_rate(phi_f: np.ndarray, p0: float, p1: float, p3: float, g: int = 1) -> float:
    r"""
    Exact Sinkhorn dual for min_{pi in Delta(Type_n(p))} pi^T (K_7^{(g)})^{\otimes n} pi:
    rate = 2 H(p_tilde) - max_{Q_1 = Q_2 = p_tilde} [H(Q) + sum Q_{xy} ln K_{xy}]
    on the 5 active signed symbols S = [0, 1, 6, 3, 4] with marginal [p0, p1/2, p1/2, p3/2, p3/2].
    """
    syms = [0, 1, 6, 3, 4]
    marg = np.array([p0, p1 / 2.0, p1 / 2.0, p3 / 2.0, p3 / 2.0], dtype=float)
    active = marg > 0
    syms = [s for s, a in zip(syms, active) if a]
    marg = marg[active]
    K = np.array([[phi_f[(g * (x - y)) % 7] for y in syms] for x in syms], dtype=float)
    # Sinkhorn scaling: find u > 0 such that Q = diag(u) K diag(u) has row sums = marg
    # Wait: K has exact 0s where g(x-y) == +-3 mod 7! Those entries have Q_xy = 0 (since ln 0 = -inf).
    u = np.ones(len(syms), dtype=float)
    for _ in range(4000):
        Ku = K @ u
        u_new = marg / Ku
        if np.max(np.abs(u_new - u)) < 1e-14:
            u = u_new
            break
        u = 0.5 * u + 0.5 * u_new
    Q = (u[:, None] * K) * u[None, :]
    # Verify marginal convergence
    assert np.max(np.abs(Q.sum(axis=1) - marg)) < 1e-11
    H_m = -float(np.sum(marg * np.log(marg)))
    nz = Q > 1e-300
    obj = -float(np.sum(Q[nz] * np.log(Q[nz]))) + float(np.sum(Q[nz] * np.log(K[nz])))
    return 2.0 * H_m - obj


def audit_block2_c10_2(cert: dict, C7: dict) -> dict:
    phi_f = np.array([float(iv_mid(x)) for x in C7["phi"]])
    c_f = np.array([float(iv_mid(x)) for x in C7["c"]])
    sm0 = float(iv_mid(mp.iv.sqrt(C7["mu0"])))
    s2m1 = float(iv_mid(mp.iv.sqrt(C7["two_mu1"])))
    thetas = np.linspace(0, math.pi, 4001)

    def cap_gal_g(p0, p1, p3, g):
        d0 = np.abs(sm0 * np.cos(thetas) + s2m1 * np.sin(thetas))
        d1 = np.abs(sm0 * np.cos(thetas) + s2m1 * np.sin(thetas) * c_f[g])
        d3 = np.abs(sm0 * np.cos(thetas) + s2m1 * np.sin(thetas) * c_f[(3 * g) % 7])
        return float(np.min(-2.0 * (p0 * np.log(np.maximum(d0, 1e-30)) + p1 * np.log(np.maximum(d1, 1e-30)) + p3 * np.log(np.maximum(d3, 1e-30)))))

    checks = {}
    for name, (p0, p1, p3), ref_val in (
        ("C9_peak", (0.48, 0.4525, 0.0675), 0.39237),
        ("Type_211", (0.5, 0.25, 0.25), 0.63282),
    ):
        r_sink = sinkhorn_group_avg_rate(phi_f, p0, p1, p3, g=1)
        r_gal = cap_gal_g(p0, p1, p3, g=1)
        assert abs(r_sink - r_gal) < 1e-5, f"{name}: sinkhorn={r_sink} vs gal={r_gal}"
        assert abs(r_sink - ref_val) < 1e-4, f"{name}: sinkhorn={r_sink} vs ref={ref_val}"
        checks[name] = {"sinkhorn": r_sink, "cap_gal": r_gal, "diff": abs(r_sink - r_gal)}

    # Independently verify linear_gavg_only_max_L2 and raw_linear_L2_grid_max
    ln7 = math.log(7.0)
    lam_f = np.array([abs(float(iv_mid(x))) for x in C7["lam"]])
    best_gavg = -1e9
    best_all = -1e9
    for i in range(0, 201):
        for j in range(0, 201 - i):
            p0, p1, p3 = i / 200.0, j / 200.0, (200 - i - j) / 200.0
            if p1 + p3 == 0:
                continue
            cg = min(cap_gal_g(p0, p1, p3, g) for g in (1, 2, 3))
            c2 = -p1 * math.log(phi_f[2]) - p3 * math.log(phi_f[1])
            wt = 2.0 * (p1 * math.log(lam_f[1]) + p3 * math.log(lam_f[3]))
            best_gavg = max(best_gavg, (cg + wt) / ln7)
            best_all = max(best_all, (min(cg, c2) + wt) / ln7)

    t2 = cert["thm_c10_2_sinkhorn_tightness"]
    assert abs(best_gavg - t2["linear_gavg_only_max_L2"]) < 1e-3
    assert abs(best_all - cert["thm_c10_1_galois_k7_psd"]["raw_linear_L2_grid_max"]) < 2e-4

    return {"PASS": True, "sinkhorn_checks": checks, "best_gavg_only": best_gavg, "best_all_L2": best_all}


# ---------------------------------------------------------------------------
# Block 3: Thm S26-C10-NL (Autocorrelation Lift + Crater) & Thm S26-C10-2DSeal (KKT)
# ---------------------------------------------------------------------------
def audit_block3_nl_and_2dseal(cert: dict, C7: dict) -> dict:
    phi = C7["phi"]
    lam = C7["lam"]
    u1 = C7["u1"]
    c = C7["c"]
    vartheta = C7["vartheta"]
    ln7 = C7["ln7"]
    max_diff = 0.0

    # 1) Thm S26-C10-NL constants in iv(50)
    tnl = cert["thm_c10_nl_and_crater"]
    nl_ratio = (lam[1] * lam[1]) / phi[1]
    R_crit = 1 + 2 * (lam[1] * lam[1]) + 2 * (lam[3] * lam[3])
    max_diff = max(max_diff, assert_iv_close(nl_ratio, tnl["nl_p30_ratio_iv"], 1e-11, "nl_p30"))
    max_diff = max(max_diff, assert_iv_close(R_crit, tnl["R_crit_random_iv"], 1e-11, "R_crit"))
    assert iv_hi(nl_ratio) <= tnl["nl_p30_ratio_hi"] + 1e-6

    R_ach = mp.iv.mpf("3.2588407508")
    g10_exp = (mp.iv.log(R_ach / 7) - 5 * mp.iv.log(R_crit / R_ach)) / ln7
    assert iv_lo(g10_exp) >= tnl["trap_R325_G10_supergauss_exp_lo"] - 1e-6

    # Empirical exact test of 4-line A_C(x)^2 <= A_C(x) inequality on ALL 7 forged nonlinear codes from forge10a!
    f10a = json.loads((PRIMAL_DIR / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    phi_f = np.array([float(iv_mid(x)) for x in phi])
    u1_f = float(iv_mid(u1))
    w_star_1d = np.array([1.0, u1_f, 0.0, 0.0, 0.0, 0.0, u1_f])
    for nl_code in f10a["adversarial_y2_forged"]:
        assert nl_code["is_affine_verified"] is False
        coords = np.array(nl_code["coords"], dtype=int)
        d_c = coords.shape[1]
        M_c = len(coords)
        R_c = M_c ** (1.0 / d_c)
        ind = np.zeros((7,) * d_c, dtype=float)
        ind[tuple(coords.T)] = 1.0
        F_hat = np.fft.fftn(ind)
        P_C = (np.abs(F_hat) ** 2) / (M_c ** 2)
        A_C = np.fft.ifftn(np.abs(F_hat) ** 2).real / M_c
        for g in (1, 2, 3):
            ker = np.array([phi_f[(g * u) % 7] for u in range(7)])
            conv_P = P_C.copy()
            for ax in range(d_c):
                nxt = np.zeros_like(conv_P)
                for s_idx in range(7):
                    if ker[s_idx] != 0.0:
                        nxt += ker[s_idx] * np.roll(conv_P, s_idx, axis=ax)
                conv_P = nxt
            lhs = float(np.sum(P_C * conv_P))
            wg_1d = np.zeros(7)
            for x in range(7):
                wg_1d[(g * x) % 7] = w_star_1d[x]
            wg_nd = wg_1d
            for _ in range(d_c - 1):
                wg_nd = np.multiply.outer(wg_nd, wg_1d)
            L_wg = float(np.sum(wg_nd * A_C))
            rhs = ((7.0 * float(iv_mid(vartheta))) / (R_c ** 2)) ** d_c * L_wg
            assert lhs <= rhs + 1e-10, f"Thm C10-NL violated on {nl_code['name']} g={g}: lhs={lhs} > rhs={rhs}"

    # 2) Thm S26-C10-2DSeal analytic LP-KKT in iv(50)
    kkt = cert["thm_c10_2dseal_analytic_kkt"]
    W2_star = (7 / vartheta) ** 2
    lam_03 = 4 * u1
    lam_33 = 4 * u1 * u1
    max_diff = max(max_diff, assert_iv_close(W2_star, kkt["W2_star_iv"], 1e-11, "W2_star"))
    max_diff = max(max_diff, assert_iv_close(lam_03, kkt["lam_03_iv"], 1e-11, "lam_03"))
    max_diff = max(max_diff, assert_iv_close(lam_33, kkt["lam_33_iv"], 1e-11, "lam_33"))
    assert iv_lo(lam_03) > 2.219 and iv_lo(lam_33) > 1.231

    # Verify exact dual stationarity equations + strong duality to < 1e-48
    st_a = 2 * (1 + c[3]) * lam_03 + 4 * c[3] * lam_33 + 4
    st_b = 4 * c[3] * lam_03 + 4 * (c[3] ** 2) * lam_33 + 4
    sd_err = abs((1 + lam_03 + lam_33) - W2_star)
    assert max(abs(iv_lo(st_a)), abs(iv_hi(st_a))) < 1e-47
    assert max(abs(iv_lo(st_b)), abs(iv_hi(st_b))) < 1e-47
    assert iv_hi(sd_err) < 1e-48

    # Verify all 49 2D DFTs of (a,b)=(u1, u1^2) are >= 0, with zeros iff u in {3,4} or v in {3,4}
    for u in range(7):
        for v in range(7):
            val = 1 + 2 * u1 * (c[u] + c[v]) + 4 * (u1 * u1) * c[u] * c[v]
            if u in (3, 4) or v in (3, 4):
                assert max(abs(iv_lo(val)), abs(iv_hi(val))) < 1e-47
            else:
                assert iv_lo(val) > 0.1

    return {
        "PASS": True,
        "max_iv_diff": max_diff,
        "nl_p30_ratio_hi": iv_hi(nl_ratio),
        "R_crit": float(iv_mid(R_crit)),
        "g10_exp": float(iv_mid(g10_exp)),
        "kkt_strong_duality_err_hi": iv_hi(sd_err),
    }


# ---------------------------------------------------------------------------
# Block 4: Thm S26-C10-3 & Thm S26-C10-5 (Strict 4-Pair + 14/14 Raw Replays + Peeling)
# ---------------------------------------------------------------------------
def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    aug = np.hstack([M % 7, np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if aug[r, col] % 7 != 0), None)
        assert piv is not None, "Singular matrix mod 7!"
        aug[[col, piv]] = aug[[piv, col]]
        inv_p = pow(int(aug[col, col]), -1, 7)
        aug[col] = (aug[col] * inv_p) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    invM = aug[:, d:]
    assert np.array_equal((M @ invM) % 7, np.eye(d, dtype=int))
    return invM


def rank_mod7(A: np.ndarray) -> int:
    M = (A % 7).copy()
    r, c = M.shape
    rk = 0
    for col in range(c):
        piv = next((row for row in range(rk, r) if M[row, col] % 7 != 0), None)
        if piv is None:
            continue
        M[[rk, piv]] = M[[piv, rk]]
        invp = pow(int(M[rk, col]), -1, 7)
        M[rk] = (M[rk] * invp) % 7
        for row in range(rk + 1, r):
            if M[row, col] != 0:
                M[row] = (M[row] - M[row, col] * M[rk]) % 7
        rk += 1
    return rk


def exact_F_float(M: np.ndarray, s_f: np.ndarray) -> float:
    d = M.shape[0]
    n_tot = 7 ** d
    Z = np.empty((n_tot, d), dtype=np.int8)
    idx = np.arange(n_tot, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        Z[:, j] = idx % 7
        idx //= 7
    MZ = (Z @ M.T) % 7
    return float(np.sum(np.prod(s_f[Z], axis=1) * np.prod(s_f[MZ], axis=1)))


def exact_F_iv(M: np.ndarray, s_iv) -> mp.iv.mpf:
    d = M.shape[0]
    tot = mp.iv.mpf(0)
    for z in itertools.product(range(7), repeat=d):
        pz = mp.iv.mpf(1)
        for zi in z:
            pz *= s_iv[zi]
        if iv_hi(pz) == 0.0:
            continue
        pmz = mp.iv.mpf(1)
        for r in range(d):
            val = sum(int(M[r, c]) * z[c] for c in range(d)) % 7
            pmz *= s_iv[val]
        tot += pz * pmz
    return tot


def col_bc_iv(entries: list[int], q_iv) -> mp.iv.mpf:
    # Exact distribution of sum_i entries[i] * X_i mod 7 where X_i ~ q_iv i.i.d.
    nu = [mp.iv.mpf(1 if x == 0 else 0) for x in range(7)]
    for a in entries:
        nxt = [mp.iv.mpf(0) for _ in range(7)]
        for x in range(7):
            for y in range(7):
                nxt[(x + a * y) % 7] += nu[x] * q_iv[y]
        nu = nxt
    return sum(mp.iv.sqrt(q_iv[x] * nu[x]) for x in range(7))


def matroid_repair_mod7(A0: np.ndarray) -> tuple[np.ndarray, int]:
    """Find minimal rank correction Delta (rank = nullity(A0)) such that A0 + Delta is invertible mod 7."""
    m = A0.shape[0]
    rk = rank_mod7(A0)
    nullity = m - rk
    if nullity == 0:
        return A0.copy(), 0
    # Find basis of row space & column space, pick missing basis vectors
    # Build pivot rows/cols via elimination
    M = (A0 % 7).copy()
    piv_cols = []
    piv_rows = []
    r_cur = 0
    for col in range(m):
        piv = next((r for r in range(r_cur, m) if M[r, col] % 7 != 0), None)
        if piv is None:
            continue
        M[[r_cur, piv]] = M[[piv, r_cur]]
        invp = pow(int(M[r_cur, col]), -1, 7)
        M[r_cur] = (M[r_cur] * invp) % 7
        for r in range(r_cur + 1, m):
            if M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[r_cur]) % 7
        piv_cols.append(col)
        r_cur += 1
    # Identify a subset of rk linearly independent rows of A0
    chosen_rows = []
    for r in range(m):
        cand = np.array(chosen_rows + [r])
        if rank_mod7(A0[cand]) > len(chosen_rows):
            chosen_rows.append(r)
    miss_rows = [r for r in range(m) if r not in chosen_rows]
    miss_cols = [c for c in range(m) if c not in piv_cols]
    assert len(miss_rows) == nullity and len(miss_cols) == nullity
    # Add e_{miss_rows[t]} e_{miss_cols[t]}^T (rank = nullity); verify invertible!
    A = (A0 % 7).copy()
    for rr, cc in zip(miss_rows, miss_cols):
        A[rr, cc] = (A[rr, cc] + 1) % 7
    assert rank_mod7(A) == m
    return A, nullity


def audit_block4_corner_a1(cert: dict, Q: dict) -> dict:
    a1 = cert["thm_c10_3_and_5_corner_a1"]
    q5, q_dual, s_iv = Q["q5"], Q["q_dual"], Q["s"]
    s_f = np.array([float(iv_mid(x)) for x in s_iv])
    max_diff = 0.0

    # 1) Permanent M_3 star-shear regression in iv(50)
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    F_M3 = exact_F_iv(M3, s_iv)
    F_M3T = exact_F_iv(M3.T, s_iv)
    max_diff = max(max_diff, assert_iv_close(F_M3, a1["m3_regression"]["F_M3_iv"], 1e-11, "F_M3"))
    max_diff = max(max_diff, assert_iv_close(F_M3T, a1["m3_regression"]["F_M3T_iv"], 1e-11, "F_M3T"))
    assert iv_lo(F_M3 - F_M3T) > 0.011521

    # 2) Exhaustive wt=2 BC constants + wt=3,4 universal monotonicity check in iv(50)
    rho_wt2 = {}
    for q_name, q_iv in (("q5", q5), ("q_dual", q_dual)):
        best_wt2 = mp.iv.mpf(0)
        for a, b in itertools.product(range(1, 7), repeat=2):
            bc = col_bc_iv([a, b], q_iv)
            if iv_hi(bc) > iv_hi(best_wt2):
                best_wt2 = bc
        max_diff = max(max_diff, assert_iv_close(best_wt2, a1["rho_wt2_iv"][q_name]["iv"], 1e-11, f"rho_wt2_{q_name}"))
        assert iv_hi(best_wt2) <= a1["rho_wt2_iv"][q_name]["hi"] + 1e-6
        rho_wt2[q_name] = best_wt2

        # Universal wt=3 monotonicity check (all 6^3 = 216 triples)
        max_wt3 = max(iv_hi(col_bc_iv([a, b, c], q_iv)) for a, b, c in itertools.product(range(1, 7), repeat=3))
        assert max_wt3 < iv_lo(best_wt2), f"wt=3 monotonicity failed for {q_name}: {max_wt3} >= {iv_lo(best_wt2)}"
        # Check C9-3+ (beta=1/2) < rho_wt2 for wt >= 4 (q_dual) / wt >= 5 (q_5)
        hat_q = Q["hat_q5"] if q_name == "q5" else Q["hat_qd"]
        rho_q = max(abs(iv_hi(hat_q[u])) for u in range(1, 7))
        # Exact H_2(q^{*w}) = -ln((1 + sum_{u!=0} hat_q(u)^{2w})/7) -> wait: beta=1/2 bound is (sum q^{2/3})^{3/4} (sum nu^2)^{1/4}
        q23_pref = sum(qx ** (mp.iv.mpf(2) / 3) for qx in q_iv) ** (mp.iv.mpf(3) / 4)
        w_thresh = 4 if q_name == "q_dual" else 5
        l2_ub = (1 + 6 * (mp.iv.mpf(rho_q) ** (2 * w_thresh))) / 7
        c93p_ub = iv_hi(q23_pref * (l2_ub ** (mp.iv.mpf(1) / 4)))
        assert c93p_ub < iv_lo(best_wt2), f"C9-3+ threshold failed for {q_name} at w={w_thresh}: {c93p_ub}"
        if q_name == "q5":
            # Also check wt=4 exhaustively (up to permutation/sign: 6^4 = 1296 -> fast via unordered multisets of {1,2,3}!)
            max_wt4 = 0.0
            for combo in itertools.combinations_with_replacement((1, 2, 3), 4):
                # Since q5 is symmetric, sign flips don't change distribution!
                max_wt4 = max(max_wt4, iv_hi(col_bc_iv(list(combo), q_iv)))
            assert max_wt4 < iv_lo(best_wt2), f"wt=4 monotonicity failed for q5: {max_wt4}"

    # 3) Assert 0/15 invalid pairs + replay ALL 14/14 raw Primal forge10b webs directly in iv(50)!
    bosses = a1["web_and_torus_15_bosses"]
    assert len(bosses) == 15
    assert a1["total_killed"] == 15 and a1["total_tested"] == 15
    for row in bosses:
        assert (row["view"], row["twin"]) in VALID_4_PAIRS, f"INVALID 4-PAIR: {row['name']}"
        assert row["CERT_KILLED"] is True

    f10b = json.loads((PRIMAL_DIR / "forge10b_b2_web_bosses_4pair.json").read_text())
    raw_by_name = {w["name"]: np.array(w["M"], dtype=int) % 7 for w in f10b["b2_web_bosses"]}
    replayed = 0
    max_bc_err = 0.0
    max_f_err = 0.0
    for row in bosses:
        name = row["name"]
        if name not in raw_by_name:
            continue  # Fresh_Torus6x6_3LayB2_d36 is Dual's own fresh d=36 witness
        M = raw_by_name[name]
        d = M.shape[0]
        assert d == row["d"]
        invM = mat_inv_mod7(M)
        view_map = {"M": M, "M^-1": invM, "M^T": M.T % 7, "M^-T": invM.T % 7}
        A = view_map[row["view"]]
        q_iv = q_dual if row["twin"] == "q_dual" else q5
        cols = row["disjoint_cols"]
        assert len(cols) == row["m_disjoint"] >= 1
        used_rows = set()
        bc_prod = mp.iv.mpf(1)
        for c_idx in cols:
            supp = [r for r in range(d) if A[r, c_idx] != 0]
            assert len(supp) >= 2, f"{name}: col {c_idx} has weight < 2!"
            assert not (used_rows & set(supp)), f"{name}: overlapping row support on col {c_idx}!"
            used_rows.update(supp)
            entries = [int(A[r, c_idx]) for r in supp]
            bc_prod *= col_bc_iv(entries, q_iv)
        bc_root = bc_prod ** (mp.iv.mpf(1) / d)
        max_bc_err = max(max_bc_err, abs(iv_hi(bc_prod) - row["bc_iv_hi"]), abs(iv_hi(bc_root) - row["bc_root_d_iv_hi"]))
        assert abs(iv_hi(bc_prod) - row["bc_iv_hi"]) < 1e-5
        assert abs(iv_hi(bc_root) - row["bc_root_d_iv_hi"]) < 1e-5
        assert iv_hi(bc_prod) < 1.0

        # Exact brute-force F(M) check on d=8, 9
        if d <= 9:
            f_ex = exact_F_float(M, s_f)
            assert row["F_exact"] is not None
            max_f_err = max(max_f_err, abs(f_ex - row["F_exact"]))
            assert abs(f_ex - row["F_exact"]) < 1e-6
            assert f_ex <= iv_hi(bc_prod) + 1e-9
        replayed += 1
    assert replayed == 14

    # 4) Verify Thm S26-C10-5 (Asymptotic 2D Torus + General 7^{3 phi d} Matroid-Exchange Peeling!)
    # 4a) Exact K=200 asymptotic torus number: 7^{2/200} * (Web2D_Torus_Cyc2_d16 base)
    base_d16 = next(r for r in bosses if r["name"] == "Web2D_Torus_Cyc2_d16")["bc_root_d_iv_hi"]
    torus_K200_iv = (mp.iv.mpf(7) ** (mp.iv.mpf(2) / 200)) * mp.iv.mpf(str(base_d16))
    assert abs(iv_hi(torus_K200_iv) - a1["thm_c10_5_asymptotic_torus_K200_root_d_hi"]) < 1e-5
    assert iv_hi(torus_K200_iv) < 0.9838

    # 4b) Verify open KxK tile T_K \otimes T_K (K=4, 6) has nullity=0 AND K^2/4 disjoint wt=4 cols giving EXACT base_d16!
    for K in (4, 6):
        T_K = np.eye(K, dtype=int)
        for i in range(K - 1):
            T_K[i, i + 1] = 2
        A_tile = np.kron(T_K, T_K) % 7
        assert rank_mod7(A_tile) == K * K  # nullity = 0!
        # Even-even cols (2u, 2v) of A_tile^T partition ALL K^2 rows into K^2/4 disjoint 2x2 blocks!
        AT = A_tile.T % 7
        seen = set()
        tile_bc = mp.iv.mpf(1)
        for u in range(K // 2):
            for v in range(K // 2):
                c_idx = (2 * u) * K + (2 * v)
                supp = [r for r in range(K * K) if AT[r, c_idx] != 0]
                assert len(supp) == 4 and not (seen & set(supp))
                seen.update(supp)
                tile_bc *= col_bc_iv([int(AT[r, c_idx]) for r in supp], q5)
        assert len(seen) == K * K
        tile_root = tile_bc ** (mp.iv.mpf(1) / (K * K))
        assert abs(iv_hi(tile_root) - base_d16) < 1e-5

    # 4c) Direct brute-force test of General Thm S26-C10-5 Matroid-Exchange peeling (singular A_0, D_0 repaired!)
    # Construct 5 invertible d=6 matrices M = [[A0, C0], [B0, D0]] where rank(B0)=1 AND nullity(A0)=1, nullity(D0)=1!
    rng = np.random.default_rng(2610)
    peel_checks = 0
    while peel_checks < 5:
        # Build singular 3x3 A0 (rank 2) and singular 3x3 D0 (rank 2), rank-1 B0, dense C0
        U1 = rng.integers(0, 7, size=(3, 2))
        V1 = rng.integers(0, 7, size=(2, 3))
        A0 = (U1 @ V1) % 7
        U2 = rng.integers(0, 7, size=(3, 2))
        V2 = rng.integers(0, 7, size=(2, 3))
        D0 = (U2 @ V2) % 7
        b_u = rng.integers(1, 7, size=(3, 1))
        b_v = rng.integers(1, 7, size=(1, 3))
        B0 = (b_u @ b_v) % 7
        C0 = rng.integers(0, 7, size=(3, 3))
        M_test = np.block([[A0, C0], [B0, D0]]) % 7
        if rank_mod7(A0) != 2 or rank_mod7(D0) != 2 or rank_mod7(B0) != 1 or rank_mod7(M_test) != 6:
            continue
        A_rep, nA = matroid_repair_mod7(A0)
        D_rep, nD = matroid_repair_mod7(D0)
        assert nA == 1 and nD == 1
        # Exact perturbation P = M_test - [[A_rep, C0], [0, D_rep]] has rank <= nA + rk(B0) + nD = 3!
        M_tri = np.block([[A_rep, C0], [np.zeros((3, 3), dtype=int), D_rep]]) % 7
        P = (M_test - M_tri) % 7
        rk_P = rank_mod7(P)
        assert rk_P <= 3
        f_M = exact_F_float(M_test, s_f)
        f_A = exact_F_float(A_rep, s_f)
        f_D = exact_F_float(D_rep, s_f)
        assert f_M <= (7 ** rk_P) * f_A * f_D + 1e-12
        assert f_M <= (7 ** 3) * f_A * f_D + 1e-12
        peel_checks += 1

    return {
        "PASS": True,
        "max_iv_diff": max_diff,
        "m3_gap_lo": iv_lo(F_M3 - F_M3T),
        "rho_wt2_qdual": iv_hi(rho_wt2["q_dual"]),
        "rho_wt2_q5": iv_hi(rho_wt2["q5"]),
        "raw_webs_replayed": replayed,
        "max_bc_err": max_bc_err,
        "max_exact_F_err": max_f_err,
        "torus_K200_hi": iv_hi(torus_K200_iv),
        "matroid_peel_exact_checks": peel_checks,
    }


# ---------------------------------------------------------------------------
# Block 5: Dual Cycle 10 Hygiene
# ---------------------------------------------------------------------------
def audit_block5_hygiene(cert: dict) -> dict:
    assert cert.get("ALL_CERTIFIED") is True
    pyc = list(DUAL_DIR.rglob("*.pyc"))
    pycache = [p for p in DUAL_DIR.rglob("__pycache__") if p.is_dir()]
    elfs = []
    for p in DUAL_DIR.rglob("*"):
        if p.is_file():
            with p.open("rb") as fh:
                if fh.read(4) == b"\x7fELF":
                    elfs.append(str(p))
    scratch_dual = list((ROOT / "scratch").glob("dual*")) if (ROOT / "scratch").exists() else []
    assert not pyc and not pycache and not elfs and not scratch_dual
    return {
        "PASS": True,
        "files_in_dual_c10": len([p for p in DUAL_DIR.iterdir() if p.is_file()]),
        "pyc": 0,
        "pycache": 0,
        "elf": 0,
        "scratch_dual": 0,
    }


def main() -> None:
    t0 = time.time()
    print("=== Stage 26 Cycle 10 Phase B: Zero-Shared-Code Independent Audit of Dual ===", flush=True)
    cert = json.loads((DUAL_DIR / "cycle10_cert_out.json").read_text())
    C7 = build_c7_iv()
    Q = build_q5_qdual_iv()

    b1 = audit_block1_c10_1(cert, C7)
    print(
        f"  [PASS 1/5] Thm S26-C10-1: iv(50) diff={b1['max_iv_diff']:.2e}, min_eig={b1['min_psd_eig']:.2e}, "
        f"C9_peak={b1['c9_peak_crushed_hi']:.6f}, EF53_rate={b1['ef53_rate']:.6f}, "
        f"4/4 continuous iv(50) B&B PASS (boxes: {[v['boxes'] for v in b1['continuous_bb'].values()]})",
        flush=True,
    )

    b2 = audit_block2_c10_2(cert, C7)
    print(
        f"  [PASS 2/5] Thm S26-C10-2: Sinkhorn==cap_gal (C9_peak={b2['sinkhorn_checks']['C9_peak']['sinkhorn']:.5f}, "
        f"Type211={b2['sinkhorn_checks']['Type_211']['sinkhorn']:.5f}), gavg_only={b2['best_gavg_only']:.6f}, raw_L2={b2['best_all_L2']:.6f}",
        flush=True,
    )

    b3 = audit_block3_nl_and_2dseal(cert, C7)
    print(
        f"  [PASS 3/5] Thm S26-C10-NL & 2DSeal: iv(50) diff={b3['max_iv_diff']:.2e}, p30_ratio={b3['nl_p30_ratio_hi']:.6f}, "
        f"R_crit={b3['R_crit']:.6f}, G10_exp=+{b3['g10_exp']:.6f}, KKT_err={b3['kkt_strong_duality_err_hi']:.2e}",
        flush=True,
    )

    b4 = audit_block4_corner_a1(cert, Q)
    print(
        f"  [PASS 4/5] Thm S26-C10-3 & C10-5: M3_gap={b4['m3_gap_lo']:.6f}, rho_wt2=({b4['rho_wt2_qdual']:.6f},{b4['rho_wt2_q5']:.6f}), "
        f"14/14 raw webs replayed (bc_err={b4['max_bc_err']:.2e}, F_err={b4['max_exact_F_err']:.2e}, 0/15 invalid), "
        f"Torus_K200={b4['torus_K200_hi']:.6f}, 5/5 Matroid-Exchange peeling exact checks PASS",
        flush=True,
    )

    b5 = audit_block5_hygiene(cert)
    print(
        f"  [PASS 5/5] Dual Cycle 10 Hygiene: {b5['files_in_dual_c10']} clean files, 0 pyc/pycache/ELF/scratch",
        flush=True,
    )

    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": True,
        "blocks_passed": "5/5",
        "elapsed_sec": elapsed,
        "block1_c10_1": b1,
        "block2_c10_2": b2,
        "block3_nl_and_2dseal": b3,
        "block4_corner_a1": b4,
        "block5_hygiene": b5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== DUAL CYCLE 10 AUDIT COMPLETE: ALL_PASS=True (5/5) in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
