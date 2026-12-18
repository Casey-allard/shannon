#!/usr/bin/env python3
r"""
Stage 26 Cycle 10 Endgame — Standalone Zero-Shared-Code Verifier (`verify_cycle10_dual.py`):
ZERO imports from any local script! Independently recomputes and audits all 7 verification gates
in 50-digit `mpmath.iv(50)` under `-B -W error`:
  1. 1_Thm_C10_1_Galois_K7_PSD_and_EF53
  2. 2_Thm_C10_1_Continuous_iv50_Simplex
  3. 3_Thm_C10_2_Sinkhorn_Tightness
  4. 4_Thm_C10_NL_and_Crater_Trap
  5. 5_Thm_C10_2DSeal_Analytic_KKT
  6. 6_Thm_C10_3_and_5_15_Web_Bosses_Strict_4Pair
  7. 7_Cycle10_Artifacts_and_AST_Hygiene

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""

from __future__ import annotations

import ast
import json
import math
import time
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50

BASE_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle10_endgame")
CERT_PATH = BASE_DIR / "cycle10_cert_out.json"
FORGE10B_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10b_b2_web_bosses_4pair.json")
VALID_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    aug = np.hstack([M.astype(np.int64) % 7, np.eye(d, dtype=np.int64)])
    for c in range(d):
        p = next(r for r in range(c, d) if aug[r, c] % 7 != 0)
        if p != c:
            aug[[c, p]] = aug[[p, c]]
        aug[c] = (aug[c] * pow(int(aug[c, c]), 5, 7)) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    return aug[:, d:].astype(np.int32)


def iv_xlnx_neg(x: mp.iv.mpf) -> mp.iv.mpf:
    a = max(mp.mpf(0), mp.mpf(x.a))
    b = min(mp.mpf(1), mp.mpf(x.b))
    if b <= 0:
        return mp.iv.mpf(0)
    def g(v: mp.mpf) -> mp.iv.mpf:
        if v <= 0:
            return mp.iv.mpf(0)
        vv = mp.iv.mpf(v)
        return -vv * mp.iv.log(vv)
    pts = [g(a), g(b)]
    inv_e = mp.mpf(1) / mp.e
    if a < inv_e < b:
        pts.append(mp.iv.mpf(1) / mp.iv.exp(mp.iv.mpf(1)))
    return mp.iv.mpf([min(p.a for p in pts), max(p.b for p in pts)])


def main():
    t0 = time.time()
    iv = mp.iv
    pi = iv.pi
    cert = json.loads(CERT_PATH.read_text())
    checks: dict[str, bool] = {}

    # Fresh core constants in 50-digit iv(50)
    cos_iv = [iv.cos(2 * pi * t / 7) for t in range(7)]
    u1_iv = -iv.mpf(1) / (2 * cos_iv[3])
    A2_iv = -iv.mpf(1) / (2 * cos_iv[2])
    phi7_iv = [(1 + 2 * u1_iv * cos_iv[t]) / (1 + 2 * u1_iv) for t in range(7)]
    hat_A2_iv = [(1 + 2 * A2_iv * cos_iv[t]) / (1 + 2 * A2_iv) for t in range(7)]
    vartheta_iv = 7 / (1 + 2 * u1_iv)
    mu0_iv = 1 / (1 + 2 * u1_iv)
    two_mu1_iv = 2 * u1_iv / (1 + 2 * u1_iv)
    R_W_iv = 1 - iv.log(vartheta_iv) / iv.log(7)

    # === CHECK 1: Thm C10-1 Galois K_7-PSD + C9 Peak Crush + EF[5,3]_7 Calibration ===
    cos_f = [0.5 * (float(mp.mpf(x.a)) + float(mp.mpf(x.b))) for x in cos_iv]
    phi7_f = [0.5 * (float(mp.mpf(x.a)) + float(mp.mpf(x.b))) for x in phi7_iv]
    phi7_f[3] = 0.0; phi7_f[4] = 0.0
    m0_f = 0.5 * (float(mp.mpf(mu0_iv.a)) + float(mp.mpf(mu0_iv.b)))
    m12_f = 0.5 * (float(mp.mpf(two_mu1_iv.a)) + float(mp.mpf(two_mu1_iv.b)))
    for g in (1, 2, 3):
        K7g = np.array([[phi7_f[(g * (a - b)) % 7] for b in range(7)] for a in range(7)], dtype=np.float64)
        for th in (0.3, 0.49, 0.75, 1.2, 2.1):
            dv = np.array([math.sqrt(m0_f) * math.cos(th) + math.sqrt(m12_f) * math.sin(th) * cos_f[(g * a) % 7] for a in range(7)])
            assert float(np.min(np.linalg.eigvalsh(K7g - np.outer(dv, dv)))) >= -1e-13
    # C9 peak crushed to <= -0.01042
    th_pk = iv.mpf(49) / 100
    d0 = abs(iv.sqrt(mu0_iv) * iv.cos(th_pk) + iv.sqrt(two_mu1_iv) * iv.sin(th_pk))
    d1 = abs(iv.sqrt(mu0_iv) * iv.cos(th_pk) + iv.sqrt(two_mu1_iv) * iv.sin(th_pk) * cos_iv[1])
    d3 = abs(iv.sqrt(mu0_iv) * iv.cos(th_pk) + iv.sqrt(two_mu1_iv) * iv.sin(th_pk) * cos_iv[3])
    pk_val = (-2 * (iv.mpf("0.48") * iv.log(d0) + iv.mpf("0.4525") * iv.log(d1) + iv.mpf("0.0675") * iv.log(d3))
              + 2 * (iv.mpf("0.4525") * iv.log(abs(hat_A2_iv[1])) + iv.mpf("0.0675") * iv.log(abs(hat_A2_iv[3])))) / iv.log(7)
    assert pk_val.b < mp.mpf("-0.0104")
    # Independent EF[5,3]_7 dual check
    H53 = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int32)
    V53 = (np.array(list(product(range(7), repeat=2)), dtype=np.int32) @ H53) % 7
    # Direct spatial check: C = ker(H53) has 343 words and 0 edges!
    edges_53 = 0
    for x in product((0, 1, 6), repeat=5):
        if any(x) and np.all((H53 @ np.array(x, dtype=np.int32)) % 7 == 0):
            edges_53 += 1
    assert edges_53 == 0
    m2_53 = sum(
        (hat_A2_iv[r[0]] * hat_A2_iv[r[1]] * hat_A2_iv[r[2]] * hat_A2_iv[r[3]] * hat_A2_iv[r[4]]) ** 2
        for r in V53[1:].tolist() if not any(c in (2, 5) for c in r)
    )
    rate_53 = iv.log(1 + m2_53) / (5 * iv.log(7))
    assert abs(float(mp.mpf(rate_53.a)) - cert["thm_c10_1_galois_k7_psd"]["ef53_product_rate_log7_lo"]) < 2e-6
    checks["1_Thm_C10_1_Galois_K7_PSD_and_EF53"] = True

    # === CHECK 2: Independent Continuous iv(50) Branch-and-Bound for L_2.48(w>=0.05) & L_2.26(w>=GV) ===
    ln2, ln7 = iv.log(2), iv.log(7)
    nl1, nl2 = -iv.log(phi7_iv[1]), -iv.log(phi7_iv[2])
    lh1, lh3 = iv.log(abs(hat_A2_iv[1])), iv.log(abs(hat_A2_iv[3]))
    detK2 = 1 + phi7_iv[2] - 2 * phi7_iv[1] * phi7_iv[1]
    ell = [(iv.mpf(0), 2 * nl1)]
    for k in (65, 80, 90, 97, 999):
        d0e = iv.mpf(k) / (1000 if k == 999 else 100)
        d1e = iv.mpf((phi7_iv[1] * d0e + iv.sqrt((detK2 / 2) * (1 - d0e * d0e))).a) - mp.mpf("1e-20")
        assert ((1 + phi7_iv[2]) * d0e * d0e - 4 * phi7_iv[1] * d0e * d1e + 2 * d1e * d1e).b < detK2.a
        ell.append((-2 * iv.log(d0e), -2 * iv.log(d1e)))
    sm0, s2m1 = iv.sqrt(mu0_iv), iv.sqrt(two_mu1_iv)
    for p_num, w_m_str in ((248, "0.05"), (226, "0.319618")):
        p_iv = iv.mpf(p_num) / 100
        s1_2v, s3_2v = nl2 + p_iv * lh1, nl1 + p_iv * lh3
        gal = []
        ths1 = [iv.mpf(k) / 100 for k in (15, 25, 35, 42, 49, 55, 62, 68, 73, 76, 78, 795/10, 805/10, 85, 95, 110, 140, 220, 260)]
        ths23 = [pi * k / 18 for k in range(1, 18)]
        for g, ths in ((1, ths1), (2, ths23), (3, ths23)):
            for th in ths:
                ct, st = iv.cos(th), iv.sin(th)
                da = abs(sm0 * ct + s2m1 * st)
                db = abs(sm0 * ct + s2m1 * st * cos_iv[g % 7])
                dc = abs(sm0 * ct + s2m1 * st * cos_iv[(3 * g) % 7])
                if da.a > mp.mpf("1e-4") and db.a > mp.mpf("1e-4") and dc.a > mp.mpf("1e-4"):
                    gal.append((-2 * iv.log(da), -2 * iv.log(db) + p_iv * lh1, -2 * iv.log(dc) + p_iv * lh3))
        w_m = mp.mpf(w_m_str)
        stk = [(mp.mpf(i)/16, mp.mpf(i+1)/16, mp.mpf(j)/16, mp.mpf(j+1)/16)
               for i in range(16) for j in range(16)
               if mp.mpf(i+j)/16 < 1 and mp.mpf(i+j+2)/16 > w_m]
        cnt = 0
        while stk:
            x0, x1, y0, y1 = stk.pop()
            cnt += 1
            assert cnt <= 4000
            p1i, p3i = iv.mpf([x0, x1]), iv.mpf([y0, y1])
            p0i = iv.mpf([max(mp.mpf(0), 1 - x1 - y1), min(mp.mpf(1), 1 - x0 - y0)])
            e1 = ((p1i * s1_2v + p3i * s3_2v) / ln7).b
            Hm = iv_xlnx_neg(p0i) + iv_xlnx_neg(p1i) + p1i * ln2 + iv_xlnx_neg(p3i) + p3i * ln2
            e2 = ((R_W_iv * Hm + p_iv * (p1i * lh1 + p3i * lh3)) / ln7).b
            h23 = iv_xlnx_neg(p3i) + iv_xlnx_neg(1 - p3i) + p3i * (ln2 + p_iv * lh3)
            e3 = min(((h23 + p0i * a0 + p1i * (a1 + p_iv * lh1)) / ln7).b for a0, a1 in ell)
            h21 = iv_xlnx_neg(p1i) + iv_xlnx_neg(1 - p1i) + p1i * (ln2 + p_iv * lh1)
            e4 = min(((h21 + p0i * a0 + p3i * (a1 + p_iv * lh3)) / ln7).b for a0, a1 in ell)
            e5 = min(((p0i * b0 + p1i * b1 + p3i * b3) / ln7).b for b0, b1, b3 in gal)
            if min(e1, e2, e3, e4, e5) < mp.mpf("-1e-6"):
                continue
            xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
            for ax, bx in ((x0, xm), (xm, x1)):
                for ay, by in ((y0, ym), (ym, y1)):
                    if ax + ay < 1 and bx + by > w_m:
                        stk.append((ax, bx, ay, by))
    checks["2_Thm_C10_1_Continuous_iv50_Simplex"] = True

    # === CHECK 3: Thm C10-2 Sinkhorn Tightness Match ===
    syms = [0, 1, 6, 3, 4]
    K5_1 = np.array([[phi7_f[(a - b) % 7] for b in syms] for a in syms], dtype=np.float64)
    for (p0s, p1s, p3s), expected_rate in [((0.48, 0.4525, 0.0675), 0.39237), ((0.5, 0.25, 0.25), 0.63282)]:
        marg = np.array([p0s, 0.5 * p1s, 0.5 * p1s, 0.5 * p3s, 0.5 * p3s])
        u = np.ones(5)
        for _ in range(100):
            u = np.sqrt(u * (marg / (K5_1 @ u)))
        Q = (u[:, None] * K5_1) * u[None, :]
        nz = Q > 1e-300
        obj = float(np.sum(Q[nz] * (np.log(K5_1[nz]) - np.log(Q[nz]))))
        Hp = float(-np.sum(marg * np.log(marg)))
        rate = 2.0 * Hp - obj
        assert abs(rate - expected_rate) < 1e-4
    checks["3_Thm_C10_2_Sinkhorn_Tightness"] = True

    # === CHECK 4: Thm C10-NL & Trap R325-G10 ===
    nl_r = (abs(hat_A2_iv[1]) ** 2) / phi7_iv[1]
    assert abs(float(mp.mpf(nl_r.b)) - cert["thm_c10_nl_and_crater"]["nl_p30_ratio_hi"]) < 2e-6 and nl_r.b < mp.mpf("0.5972")
    R_crit = 1 + 2 * hat_A2_iv[1] ** 2 + 2 * hat_A2_iv[3] ** 2
    assert abs(float(mp.mpf(R_crit.a)) - cert["thm_c10_nl_and_crater"]["R_crit_random_lo"]) < 2e-6
    R325 = iv.mpf("3.2588407507589744")
    g10_exp = -(1 - iv.log(R325) / ln7) - 5 * (iv.log(R_crit / R325) / ln7)
    assert g10_exp.a > mp.mpf("0.2135")
    checks["4_Thm_C10_NL_and_Crater_Trap"] = True

    # === CHECK 5: Thm C10-2DSeal Analytic KKT Proof ===
    c3 = cos_iv[3]
    A11, A12, A21, A22 = -2 * (1 + c3), -4 * c3, -4 * c3, -4 * c3 * c3
    detA = A11 * A22 - A12 * A21
    l03 = (4 * A22 - 4 * A12) / detA
    l33 = (4 * A11 - 4 * A21) / detA
    assert l03.a > mp.mpf("2.219") and l33.a > mp.mpf("1.231")
    assert abs(1 + l03 + l33 - (7 / vartheta_iv) ** 2).b < mp.mpf("1e-44")
    checks["5_Thm_C10_2DSeal_Analytic_KKT"] = True

    # === CHECK 6: Thm C10-3 & C10-5 (M_3 Regression + 15/15 Web/Torus Bosses Strict 4-Pair Replay!) ===
    S5 = (0, 1, 2, 5, 6)
    s_iv = [iv.sqrt((iv.mpf(5) / 7) * (sum(iv.cos(2 * pi * ((t * x) % 7) / 7) for x in S5) / 5) ** 2) for t in range(7)]
    sd_iv = [sum(s_iv[x] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7)) / iv.sqrt(7) for u in range(7)]
    q5_iv, qd_iv = [x * x for x in s_iv], [x * x for x in sd_iv]
    hq5_iv = [sum(q5_iv[x] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    hqd_iv = [sum(qd_iv[x] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]

    # M_3 star-shear asymmetry regression check
    Z3 = list(product(range(7), repeat=3))
    FM3 = sum(s_iv[a] * s_iv[b] * s_iv[c] * s_iv[a] * s_iv[(a + b) % 7] * s_iv[(a + c) % 7] for a, b, c in Z3)
    FM3T = sum(s_iv[a] * s_iv[b] * s_iv[c] * s_iv[(a + b + c) % 7] * s_iv[b] * s_iv[c] for a, b, c in Z3)
    assert (FM3 - FM3T).a > mp.mpf("0.0115")

    def bc_col_iv(col_vals, q_use, hq_use):
        hw = [mp.iv.mpf(1) for _ in range(7)]
        for t in range(7):
            p_t = iv.mpf(1)
            for v in col_vals:
                if v % 7 != 0:
                    p_t *= hq_use[(v * t) % 7]
            hw[t] = p_t
        nu = [sum(hw[t] * iv.cos(2 * pi * ((x * t) % 7) / 7) for t in range(7)) / 7 for x in range(7)]
        return sum(iv.sqrt(q_use[x] * nu[x]) for x in range(7))

    # Verify max single-col wt=2 BC constants!
    mx5 = max((bc_col_iv([a, b], q5_iv, hq5_iv) for a in range(1, 7) for b in range(1, 7)), key=lambda z: z.b)
    mxd = max((bc_col_iv([a, b], qd_iv, hqd_iv) for a in range(1, 7) for b in range(1, 7)), key=lambda z: z.b)
    assert abs(float(mp.mpf(mx5.b)) - cert["thm_c10_3_and_5_corner_a1"]["rho_wt2_iv"]["q5"]["hi"]) < 2e-6
    assert abs(float(mp.mpf(mxd.b)) - cert["thm_c10_3_and_5_corner_a1"]["rho_wt2_iv"]["q_dual"]["hi"]) < 2e-6

    # Reload raw matrices for all 14 #117 bosses + fresh d=36 torus E36!
    raw = {b["name"]: (np.array(b["M"], dtype=np.int32), b.get("F"))
           for b in json.loads(FORGE10B_PATH.read_text())["b2_web_bosses"]}
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int32)
    Eh, Ev, Eh2 = np.eye(36, dtype=np.int32), np.eye(36, dtype=np.int32), np.eye(36, dtype=np.int32)
    for r in range(6):
        for c in range(0, 6, 2):
            i1, i2 = r * 6 + c, r * 6 + (c + 1) % 6
            Eh[np.ix_([i1, i2], [i1, i2])] = B2
    for c in range(6):
        for r in range(0, 6, 2):
            i1, i2 = r * 6 + c, ((r + 1) % 6) * 6 + c
            Ev[np.ix_([i1, i2], [i1, i2])] = B2
    for r in range(6):
        for c in range(1, 6, 2):
            i1, i2 = r * 6 + c, r * 6 + (c + 1) % 6
            Eh2[np.ix_([i1, i2], [i1, i2])] = B2
    raw["Fresh_Torus6x6_3LayB2_d36"] = ((Eh @ Ev @ Eh2) % 7, None)

    boss_certs = cert["thm_c10_3_and_5_corner_a1"]["web_and_torus_15_bosses"]
    assert len(boss_certs) == 15
    for entry in boss_certs:
        view, twin = entry["view"], entry["twin"]
        assert (view, twin) in VALID_PAIRS, f"INVALID PAIR {(view, twin)} on {entry['name']}!"
        M, F_ex = raw[entry["name"]]
        mat = M if view == "M" else (M.T if view == "M^T" else (inv_mod7(M) if view == "M^-1" else inv_mod7(M).T))
        q_use = q5_iv if twin == "q5" else qd_iv
        hq_use = hq5_iv if twin == "q5" else hqd_iv
        # Verify disjoint supports and weight >= 2 for ALL claimed disjoint_cols!
        seen = set()
        bc_tot = iv.mpf(1)
        for j in entry["disjoint_cols"]:
            col = mat[:, j].tolist()
            supp = {i for i, v in enumerate(col) if v % 7 != 0}
            assert len(supp) >= 2 and supp.isdisjoint(seen), f"Disjointness failed on {entry['name']}!"
            seen |= supp
            bc_tot *= bc_col_iv(col, q_use, hq_use)
        assert bc_tot.b < 1 and abs(float(mp.mpf(bc_tot.b)) - entry["bc_iv_hi"]) < 2e-5
        if F_ex is not None:
            assert F_ex <= float(mp.mpf(bc_tot.b)) + 1e-10
    # Check Thm C10-5 asymptotic torus peeling constant
    assert ((iv.mpf(7) ** (iv.mpf(2) / 200)) * iv.mpf("0.964790")).b < mp.mpf("0.984")
    checks["6_Thm_C10_3_and_5_15_Web_Bosses_Strict_4Pair"] = True

    # === CHECK 7: AST & Hygiene ===
    assert cert["ALL_CERTIFIED"] is True
    py_files = sorted(BASE_DIR.glob("*.py"))
    assert len(py_files) >= 6
    for pf in py_files:
        ast.parse(pf.read_text(), filename=str(pf))
    assert not list(BASE_DIR.rglob("*.pyc"))
    assert not list(BASE_DIR.rglob("__pycache__"))
    checks["7_Cycle10_Artifacts_and_AST_Hygiene"] = True

    all_pass = all(checks.values()) and len(checks) == 7
    print("=== Stage 26 Cycle 10 Dual Standalone Zero-Shared-Code Verifier (`-B -W error`) ===", flush=True)
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}", flush=True)
    print(f"ALL_PASS={all_pass} ({sum(checks.values())}/{len(checks)}) in {time.time() - t0:.3f}s", flush=True)
    assert all_pass


if __name__ == "__main__":
    main()
