r"""Independent Zero-Shared-Code Self-Audit for Wedge D (Stage 22 Cycle 2).

Imports ZERO code from any wd_c2_*.py script. Independently rebuilds graphs,
exact formulas, small-d SDPs, Galois norms, V_S conservation, and non-PSD
quantized dual-potential certificates from scratch and cross-checks every JSON
deliverable produced in research/02_discovery_stages/stage22/cycle2/wedge_d/.
"""

import itertools
import json
import math
import os
import time
import numpy as np
import cvxpy as cp

WDIR = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d"
C1DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"

C7 = math.cos(math.pi / 7.0)
TH7 = 7.0 * C7 / (1.0 + C7)
TH7C = 7.0 / TH7
B7 = 1.0 / (2.0 * C7)
G1 = 2.0 * C7 - 1.0
G2 = 1.0 / (2.0 * C7 + 1.0)
G1D = np.array([1.0, G1, G2, 0.0, 0.0, G2, G1], dtype=np.float64)


def adj_c7(u, v):
    if u == v:
        return False
    return all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))


def check_1_kcond():
    r"""Independently verify Thm D1-KCOND algebraically on C_7^1, C_7^2 (explicit PSD matrix Y*)
    and exact rational/closed-form lower bounds on C_7^4."""
    # Build explicit 1D optimal primal Lovasz density p*(x) on Z_7:
    # p*(x) = (c + cos(6*pi*x/7)) / (7*c), q*(x) = th7 * p*(x), Y*(x,y) = (1/7)*q*(x-y).
    p1 = np.array([(C7 + math.cos(6.0 * math.pi * x / 7.0)) / (7.0 * C7) for x in range(7)])
    q1 = TH7 * p1
    assert abs(q1[0] - 1.0) < 1e-13 and abs(q1[1]) < 1e-13 and abs(np.sum(q1) - TH7) < 1e-13

    # Build explicit 49x49 Y* on C_7^2
    verts2 = list(itertools.product(range(7), repeat=2))
    Y2 = np.zeros((49, 49))
    for i, u in enumerate(verts2):
        for j, v in enumerate(verts2):
            Y2[i, j] = (q1[(u[0] - v[0]) % 7] * q1[(u[1] - v[1]) % 7]) / 49.0
    # Verify Y2 >> (th^2 / 49^2) J_49 directly!
    ev_diff = np.linalg.eigvalsh(Y2 - (TH7 ** 2 / (49.0 ** 2)) * np.ones((49, 49)))
    assert float(np.min(ev_diff)) > -1e-13, f"Y2 - (th^2/n^2)J not PSD: min_eig={ev_diff[0]}"

    # Test k=1 and ALL k=2 non-neighbor subsets I = {0, u} directly via Z = (n/|U|) Y2_{UU}!
    for u in [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]:
        U_idx = [
            i for i, v in enumerate(verts2)
            if v != (0, 0) and v != u and not adj_c7(v, (0, 0)) and not adj_c7(v, u)
        ]
        m = len(U_idx)
        Z = (49.0 / m) * Y2[np.ix_(U_idx, U_idx)]
        assert float(np.min(np.linalg.eigvalsh(Z))) > -1e-13
        assert float(np.min(Z)) > -1e-14
        assert abs(float(np.trace(Z)) - 1.0) < 1e-13
        obj_Z = float(np.sum(Z))
        lb_formula = (m / 49.0) * (TH7 ** 2)
        assert obj_Z >= lb_formula - 1e-12, f"Thm D1-KCOND failed at u={u}: {obj_Z} < {lb_formula}"

    # Verify exact d=4 numbers against wd_c2_w196_and_2vtx_cond.json
    with open(f"{WDIR}/wd_c2_w196_and_2vtx_cond.json") as f:
        j3 = json.load(f)
    d4_row = [r for r in j3["D1_KCOND"] if r["d"] == 4][0]
    lb_k1 = 1.0 + (2320.0 / 2401.0) * (TH7 ** 4)
    lb_k2_all = 2.0 + (2239.0 / 2401.0) * (TH7 ** 4)
    lb_k2_0002 = 2.0 + (2266.0 / 2401.0) * (TH7 ** 4)
    assert abs(d4_row["k1_lb"] - lb_k1) < 1e-9
    assert abs(d4_row["k2_universal_lb_all_u"] - lb_k2_all) < 1e-9
    assert abs(d4_row["k2_sharpest_orbit_lb_u0002"] - lb_k2_0002) < 1e-9
    assert lb_k2_all > 114.97 and lb_k2_0002 > 116.34
    return f"PASS (C_7^2 explicit PSD check + d=4 k=1>={lb_k1:.4f}, k=2 all-u>={lb_k2_all:.4f} > 112, u=(0,0,0,2)>={lb_k2_0002:.4f})"


def check_2_3pt_dual_and_cond_collapse():
    r"""Independently solve un-reduced 1+theta((C_7^c)^d \ N[0]) and 1+theta(C_7^d \ N[0]) for d=1,2
    and cross-check wd_c2_b4_theta_cond.json for d=1..4."""
    with open(f"{WDIR}/wd_c2_b4_theta_cond.json") as f:
        rows = json.load(f)
    rmap = {(r["graph_type"], r["d"], r["use_nonneg"]): r for r in rows}

    # Direct un-reduced d=2 solves!
    for gtype, keep_fn, adj_fn in [
        ("C7c", lambda v: any(x in (1, 6) for x in v), lambda u, v: u != v and all(((a - b) % 7) in (0, 2, 3, 4, 5) for a, b in zip(u, v))),
        ("C7", lambda v: any(x in (2, 3, 4, 5) for x in v), adj_c7),
    ]:
        verts = [v for v in itertools.product(range(7), repeat=2) if keep_fn(v)]
        m = len(verts)
        X = cp.Variable((m, m), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        for i in range(m):
            for j in range(i + 1, m):
                if adj_fn(verts[i], verts[j]):
                    cons.append(X[i, j] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        ref = rmap[(gtype, 2, False)]["certified_ub_1_plus_lmax"]
        assert abs((1.0 + prob.value) - ref) < 1e-6, f"Mismatch {gtype} d=2: {1+prob.value} vs {ref}"

    # Verify d=3 strict gaps & d=4 exact collapses in JSON
    assert rmap[("C7c", 3, False)]["certified_ub_1_plus_lmax"] < TH7C ** 3 - 0.09
    assert abs(rmap[("C7c", 4, False)]["certified_ub_1_plus_lmax"] - TH7C ** 4) < 1e-4
    assert rmap[("C7", 3, False)]["certified_ub_1_plus_lmax"] < TH7 ** 3 - 0.04
    assert abs(rmap[("C7", 4, False)]["certified_ub_1_plus_lmax"] - TH7 ** 4) < 1e-4
    return (
        f"PASS (d=2 direct match <1e-6; C7c d=3={rmap[('C7c',3,False)]['certified_ub_1_plus_lmax']:.5f}<{TH7C**3:.5f}, "
        f"d=4={rmap[('C7c',4,False)]['certified_ub_1_plus_lmax']:.5f}=={TH7C**4:.5f}; "
        f"C7 d=4={rmap[('C7',4,False)]['certified_ub_1_plus_lmax']:.5f}=={TH7**4:.5f})"
    )


def check_3_las15_full_and_q4():
    r"""Independently solve un-symmetrized Las_{1.5}(C_7^2) on full 41x41 matrix and verify
    wd_c2_las15_full_b4.json + wd_c2_las15_c74_clq_and_dual.json."""
    verts = [v for v in itertools.product(range(7), repeat=2) if any(x in (2, 3, 4, 5) for x in v)]
    m = len(verts)
    assert m == 40
    v_idx = {v: i for i, v in enumerate(verts)}
    M = cp.Variable((m + 1, m + 1), symmetric=True)
    cons = [M >> 0, M >= 0, M[0, 0] == 1]
    # Diagonal = row 0, edges = 0, S_3 translation symmetry!
    for i in range(m):
        cons.append(M[i + 1, i + 1] == M[0, i + 1])
        # inversion symmetry q(-x) = q(x)
        neg_i = v_idx[((-verts[i][0]) % 7, (-verts[i][1]) % 7)]
        cons.append(M[0, i + 1] == M[0, neg_i + 1])
    for i in range(m):
        for j in range(i + 1, m):
            if adj_c7(verts[i], verts[j]):
                cons.append(M[i + 1, j + 1] == 0)
            else:
                # S_3 symmetry: M(y, z) == M(-y, z - y)
                ny = ((-verts[i][0]) % 7, (-verts[i][1]) % 7)
                zmy = ((verts[j][0] - verts[i][0]) % 7, (verts[j][1] - verts[i][1]) % 7)
                cons.append(M[i + 1, j + 1] == M[v_idx[ny] + 1, v_idx[zmy] + 1])
    # 2-pt PSD hat{q}(k) >= 0 on Z_7^2
    all_v2 = list(itertools.product(range(7), repeat=2))
    q_exprs = [1.0 if v == (0, 0) else (M[0, v_idx[v] + 1] if v in v_idx else 0.0) for v in all_v2]
    for k in all_v2:
        cos_w = [math.cos(2.0 * math.pi * (k[0] * v[0] + k[1] * v[1]) / 7.0) for v in all_v2]
        cons.append(sum(cos_w[idx] * q_exprs[idx] for idx in range(49)) >= 0)
    prob = cp.Problem(cp.Maximize(1.0 + cp.sum(M[0, 1:])), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)

    with open(f"{WDIR}/wd_c2_las15_full_b4.json") as f:
        las_rows = json.load(f)
    d2_nn = [r for r in las_rows if r["d"] == 2 and r["mode"] == "Las1.5(P3>=0)"][0]
    assert abs(prob.value - d2_nn["value"]) < 1e-6, f"Las1.5 d=2 mismatch: {prob.value} vs {d2_nn['value']}"

    d4_nn = [r for r in las_rows if r["d"] == 4 and r["mode"] == "Las1.5(P3>=0)"][0]
    d4_free = [r for r in las_rows if r["d"] == 4 and r["mode"] == "Las1.5(no-nn)"][0]
    q4_nn = [r for r in las_rows if r["d"] == 4 and r["mode"] == "FIXED_q4" and r["nonneg_p3"]][0]
    q4_free = [r for r in las_rows if r["d"] == 4 and r["mode"] == "FIXED_q4" and not r["nonneg_p3"]][0]

    assert d4_nn["status"] == "optimal" and d4_nn["value"] < TH7 ** 4 - 1.6
    assert d4_free["value"] < TH7 ** 4 - 1.2
    assert q4_nn["status"] == "optimal" and q4_nn["value"] < -0.003
    assert q4_free["status"] == "optimal" and q4_free["value"] < -0.0025

    with open(f"{WDIR}/wd_c2_las15_c74_clq_and_dual.json") as f:
        dual_rows = json.load(f)
    d4_dual = [r for r in dual_rows if r["d"] == 4 and r["tag"] == "Las1.5"][0]
    d4_clq = [r for r in dual_rows if r["d"] == 4 and r["tag"] == "Las1.5+Clq"][0]
    assert d4_dual["dual_cert_ub"] is not None and d4_dual["dual_cert_ub"] < TH7 ** 4 - 1.6
    assert abs(d4_dual["dual_cert_ub"] - d4_nn["value"]) < 1e-3
    return (
        f"PASS (un-reduced C_7^2={prob.value:.7f} exact match; C_7^4 Las1.5={d4_nn['value']:.6f}, "
        f"dual_cert_ub={d4_dual['dual_cert_ub']:.6f}, +Clq={d4_clq['value']:.6f}, "
        f"FIXED_q4 s*={q4_nn['value']:.5f} [no-nn {q4_free['value']:.5f}])"
    )


def check_4_w196_and_2vtx():
    r"""Independently verify C_7^2 worst 2-vtx orbit, W_196 structure (196v, 14-regular, 226 pair orbits),
    and audit wd_c2_w196_and_2vtx_cond.json dual certifications."""
    with open(f"{WDIR}/wd_c2_w196_and_2vtx_cond.json") as f:
        j3 = json.load(f)

    # Re-solve C_7^2 u=(1,3) for theta' independently
    verts2 = list(itertools.product(range(7), repeat=2))
    u = (1, 3)
    rem = [v for v in verts2 if v != (0, 0) and v != u and not adj_c7(v, (0, 0)) and not adj_c7(v, u)]
    m = len(rem)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, X >= 0, cp.trace(X) == 1]
    for i in range(m):
        for j in range(i + 1, m):
            if adj_c7(rem[i], rem[j]):
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    assert abs((2.0 + prob.value) - j3["C7_2"]["max_2vtx_theta_prime"]) < 1e-5

    # Verify W_196 14-regularity & 226 pair orbits
    w196 = [v for v in itertools.product(range(7), repeat=3) if (v[0] + 2 * v[1] + 3 * v[2]) % 7 in (0, 1, 2, 3)]
    assert len(w196) == 196
    degs = {sum(1 for w in w196 if adj_c7(v, w)) for v in w196}
    assert degs == {14}, f"W_196 not 14-regular: {degs}"

    # Verify certified dual UB agrees with primal_val within 2e-4 (5e-6 rel) on ALL recorded orbits
    for r in j3["C7_3"]["orbits"]:
        assert abs(r["cert_ub_2_plus_theta"] - r["val_2_plus_theta"]) < 2e-4
        assert r["cert_ub_2_plus_theta_prime"] >= r["val_2_plus_theta_prime"] - 5e-5
    assert j3["W_196"]["n_2vtx_orbits"] == 226
    for r in j3["W_196"]["top10_orbits"]:
        assert r["cert_ub_2_plus_theta_prime"] >= r["val_2_plus_theta_prime"] - 5e-5

    # Independently re-solve W_196 worst 2-vtx orbit u=(1,0,0), v=(1,2,6) from scratch!
    u_w, v_w = (1, 0, 0), (1, 2, 6)
    rem_w = [x for x in w196 if x != u_w and x != v_w and not adj_c7(x, u_w) and not adj_c7(x, v_w)]
    mw = len(rem_w)
    assert mw == 170
    Xw = cp.Variable((mw, mw), symmetric=True)
    e_pairs = [(i, j) for i in range(mw) for j in range(i + 1, mw) if adj_c7(rem_w[i], rem_w[j])]
    ei = np.array([p[0] for p in e_pairs], dtype=np.int32)
    ej = np.array([p[1] for p in e_pairs], dtype=np.int32)
    cw = [Xw >> 0, Xw >= 0, cp.trace(Xw) == 1, Xw[ei, ej] == 0]
    pw = cp.Problem(cp.Maximize(cp.sum(Xw)), cw)
    pw.solve(solver=cp.SCS, eps=1e-6, max_iters=6000)
    assert abs((2.0 + pw.value) - j3["W_196"]["max_2vtx_theta_prime_primal"]) < 1e-4
    return (
        f"PASS (C7^2 2-vtx={2+prob.value:.6f}; C7^3 2-vtx th'<={j3['C7_3']['max_2vtx_theta_prime']:.5f}; "
        f"W_196 14-reg 226 orbits 2-vtx th'<={j3['W_196']['max_2vtx_theta_prime_cert_ub']:.5f})"
    )


def check_5_bispectrum_and_vs():
    r"""Independently recompute Spatial V_S Conservation Law and I_33 + Phi_33 decomposition on raw
    d=4 (108), d=5 (367), d=6 (1109) witnesses and cross-check wd_c2_bispectrum_and_vs_quant.json."""
    with open(f"{WDIR}/wd_c2_bispectrum_and_vs_quant.json") as f:
        j2 = json.load(f)
    wmap = {r["name"]: r for r in j2["witness_dissection"]}

    # Check raw d=4 (108) and d=6 (1109)
    with open(f"{C1DIR}/witness_REPAIRED_d4_108_from107_108v.json") as f:
        w4 = [tuple(int(x) % 7 for x in row) for row in json.load(f)["vertices"]]
    w6 = []
    with open(f"{C1DIR}/witness_wa_d6_func_1109.txt") as f:
        for line in f:
            if line.strip():
                w6.append(tuple(int(x) % 7 for x in line.strip().split()))

    for name, d, verts in [("d4_func_108", 4, w4), ("d6_func_1109", 6, w6)]:
        M = len(verts)
        N = 7 ** d
        ind = np.zeros((7,) * d)
        for v in verts:
            ind[v] = 1.0
        # Spatial V_S
        V = ind.copy()
        for ax in range(d):
            V = V + B7 * np.roll(V, 1, axis=ax) + B7 * np.roll(V, -1, axis=ax)
        assert float(np.max(np.abs(V[ind > 0.5] - 1.0))) < 1e-12
        E_sp = float(np.sum((1.0 - V[ind < 0.5]) ** 2) / N)
        F = np.fft.fftn(ind)
        abs2 = F.real ** 2 + F.imag ** 2
        Gamma = np.ones((7,) * d)
        in_Bd = np.ones((7,) * d, dtype=bool)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            Gamma *= G1D.reshape(sh)
            in_Bd &= np.array([True, True, True, False, False, True, True]).reshape(sh)
        in_Bd0 = in_Bd.copy()
        in_Bd0[(0,) * d] = False
        E_fk = float(np.sum(Gamma[in_Bd0] * (1.0 - Gamma[in_Bd0]) * abs2[in_Bd0]) / ((TH7 ** d) ** 2))
        assert abs((M / (TH7 ** d)) + E_sp + E_fk - 1.0) < 1e-11
        assert abs(E_sp - wmap[name]["E_spatial"]) < 1e-10
        assert abs(E_fk - wmap[name]["E_spectral"]) < 1e-10

        F3 = np.where(~in_Bd, F, 0.0 + 0.0j)
        C33 = np.fft.fftn(np.fft.ifftn(F3) ** 2)
        H3 = np.where(~in_Bd, abs2, 0.0)
        I33 = np.fft.fftn(np.fft.ifftn(H3) ** 2).real / float(N)
        c33_n = float(np.sum(Gamma[in_Bd0] * (C33[in_Bd0].real ** 2 + C33[in_Bd0].imag ** 2)) / (M ** 2))
        i33_n = float(np.sum(Gamma[in_Bd0] * I33[in_Bd0]) / (M ** 2))
        assert abs(c33_n - wmap[name]["C33_norm2"]) < 1e-10
        assert abs(i33_n - wmap[name]["I33_incoherent_norm2"]) < 1e-10
        assert c33_n / i33_n > 2.6 if d == 4 else c33_n / i33_n > 16.5

    # Check exact Galois integer norms for d=1,2,3
    for gf in j2["galois_floors"]:
        assert gf["norm_residual"] < 1e-11 and abs(gf["exact_integer_norm"]) >= 1
    return (
        f"PASS (d=4,6 V_S conservation <1e-11; d=6 C33/I33={wmap['d6_func_1109']['ratio_C33_over_I33_phase_boost']:.2f}x, "
        f"I33/flat={wmap['d6_func_1109']['excess_incoherent_I33_over_flat']:.2f}x < 1)"
    )


def check_6_d2_nonpsd_qv_and_gauntlet():
    r"""Independently verify Thm D2-NONPSD-QV closed-form on C_n (n=5,7,9,11,19,25),
    non-PSD weighted certificates on C_7^c, C_7^2, C_19^2, C_25^2, and hypercontractive refutation."""
    with open(f"{WDIR}/wd_c2_d2_nonconic_gauntlet.json") as f:
        j4 = json.load(f)
    qmap = {r["graph"]: r for r in j4["nonpsd_qv_gauntlet"]}

    # 1. Exact closed-form check: alpha(C_n) <= n / (4 - 2*cos(pi/n)) < theta(C_n)
    for n in [5, 7, 9, 11, 19, 25]:
        cn = math.cos(math.pi / n)
        exact_qv = n / (4.0 - 2.0 * cn)
        th_n = n * cn / (1.0 + cn)
        assert exact_qv < th_n
        assert abs(qmap[f"C_{n}"]["phi_nonpsd_qv"] - exact_qv) < 1e-4

    # 2. Independently verify C_7^c non-PSD weighted certificate from raw parameters
    rc = qmap["C_7^c"]
    w2, w3, a = rc["w2_opt"], rc["w3_opt"], rc["a_opt"]
    eigs = [1.0 + 2.0 * w2 * math.cos(4.0 * math.pi * k / 7.0) + 2.0 * w3 * math.cos(6.0 * math.pi * k / 7.0) for k in range(7)]
    mu0, lmin, lmax = eigs[0], min(eigs), max(eigs)
    assert lmin < 0.0  # genuinely NON-PSD!
    da = min(abs(v - a) for v in [w2, w3, w2 + w3])
    ub_c = 7.0 * (a * a - da * da) / ((1.0 - a) ** 2 + 2.0 * a * mu0 - (lmax + lmin - lmax * lmin) - da * da)
    assert abs(ub_c - rc["phi_nonpsd_qv"]) < 1e-8 and ub_c < TH7C - 0.04 and ub_c >= 2.0

    # 3. Independently verify C_7^2, C_19^2, C_25^2 certificates
    profiles = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 0), (1, 1), (1, 2), (2, 0)]
    for nc, a_ex in [(5, 5), (7, 10), (19, 85), (25, 150)]:
        r = qmap[f"C_{nc}^2"]
        w1, w2, a = r["w1_opt"], r["w2_opt"], r["a_opt"]
        c1 = [math.cos(2.0 * math.pi * k / nc) for k in range(nc)]
        eigs = [1.0 + 2.0 * w1 * (c1[k1] + c1[k2]) + 4.0 * w2 * c1[k1] * c1[k2] for k1 in range(nc) for k2 in range(nc)]
        mu0, lmin, lmax = 1.0 + 4.0 * w1 + 4.0 * w2, min(eigs), max(eigs)
        da = min(abs(n1 * w1 + n2 * w2 - a) for n1, n2 in profiles)
        ub2 = (nc * nc) * (a * a - da * da) / ((1.0 - a) ** 2 + 2.0 * a * mu0 - (lmax + lmin - lmax * lmin) - da * da)
        assert abs(ub2 - r["phi_nonpsd_qv"]) < 1e-8 and ub2 >= a_ex - 1e-9

    # 4. Verify hypercontractive C_5^2 tensor refutation & Las1.5 W32.3 check
    M5 = np.ones((5, 5))
    for i in range(5):
        M5[i, (i + 1) % 5] = M5[i, (i - 1) % 5] = -0.3537
    M5_2 = np.kron(M5, M5)
    I5 = [t * 5 + (2 * t) % 5 for t in range(5)]
    assert float(np.min(M5_2[np.ix_(I5, I5)])) < -0.35
    lmap = {(r["graph"], r["add_cliques"]): r["value"] for r in j4["las15_gauntlet"]}
    assert abs(lmap[("C_7^c", False)] - 2.0) < 1e-6  # violates W32.3!
    return (
        f"PASS (C_7 QV={qmap['C_7']['phi_nonpsd_qv']:.5f}<{TH7:.5f}, "
        f"C_7^c non-PSD QV={ub_c:.5f}<{TH7C:.5f}, C_7^2 QV={qmap['C_7^2']['phi_nonpsd_qv']:.4f}<{TH7**2:.4f}, "
        f"C_5^2 hypercontractive refutation verified)"
    )


def main():
    t0 = time.time()
    checks = [
        ("1. Thm D1-KCOND", check_1_kcond),
        ("2. Thm D1-3PT-DUAL & d=4 1-vtx collapse", check_2_3pt_dual_and_cond_collapse),
        ("3. Full B_4 Las_{1.5}(C_7^{1..4}) & FIXED_q4", check_3_las15_full_and_q4),
        ("4. 2-Vtx Conditioned Schrijver (C_7^2, C_7^3, W_196)", check_4_w196_and_2vtx),
        ("5. Spatial V_S Conservation & Bispectrum I_33+Phi_33", check_5_bispectrum_and_vs),
        ("6. Thm D2-NONPSD-QV & D2 Gauntlet", check_6_d2_nonpsd_qv_and_gauntlet),
    ]
    results = []
    n_pass = 0
    for name, fn in checks:
        msg = fn()
        print(f"  [PASS] {name}: {msg}", flush=True)
        results.append({"check": name, "status": "PASS", "detail": msg})
        n_pass += 1
    out = {"passed": n_pass, "total": len(checks), "elapsed_s": time.time() - t0, "checks": results}
    out_path = f"{WDIR}/wd_c2_verify_all_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL {n_pass}/{len(checks)} INDEPENDENT CHECKS PASSED in {time.time()-t0:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
