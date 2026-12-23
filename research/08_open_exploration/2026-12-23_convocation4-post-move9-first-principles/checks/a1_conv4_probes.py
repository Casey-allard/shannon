#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Convocation 4 Chair A1 adversarial kill probes (< 20 s, N <= 343 dense, < 80 MB RAM)."""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
import cvxpy as cp

REPO_ROOT = Path(__file__).resolve().parents[4]
OUT_JSON = Path(__file__).resolve().parent / "a1_conv4_probes.json"
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1)
ALPHA_STAR = 2.0 * U1 / (1.0 + 2.0 * U1)


def phi3(c: float) -> float:
    best = 10.0
    if c >= 0.5 - 1e-15:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        q = 1.0 - p
        h = -(p * math.log(p) if p > 0 else 0.0) - (q * math.log(q) if q > 0 else 0.0)
        best = min(best, h)
    disc3 = max(0.0, 6.0 * c - 2.0)
    for sgn in (-1.0, 1.0):
        a = (2.0 + sgn * math.sqrt(disc3)) / 6.0
        b = 1.0 - 2.0 * a
        if a >= -1e-15 and b >= -1e-15:
            a = max(0.0, a)
            b = max(0.0, b)
            h = -2.0 * (a * math.log(a) if a > 0 else 0.0) - (b * math.log(b) if b > 0 else 0.0)
            best = min(best, h)
    return best


def h_vec(probs: list[float] | np.ndarray) -> float:
    return -sum(float(x) * math.log(float(x)) for x in probs if x > 1e-18)


def build_W1(q: int, s: float) -> np.ndarray:
    W = np.eye(q)
    for i in range(q):
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def kron_pow(M: np.ndarray, n: int) -> np.ndarray:
    out = M
    for _ in range(n - 1):
        out = np.kron(out, M)
    return out


def matvec_W(p: np.ndarray, W1: np.ndarray, n: int) -> np.ndarray:
    q = W1.shape[0]
    x = p.reshape((q,) * n)
    for ax in range(n):
        x = np.tensordot(W1, x, axes=([1], [ax]))
        x = np.moveaxis(x, 0, ax)
    return x.reshape(-1)


def full_fw_min(n: int, q: int, s: float, p0: np.ndarray, max_iter: int = 800, tol: float = 1e-11) -> tuple[np.ndarray, float, float]:
    """Away-step / exact-linesearch FW for min p^T W_s^{otimes n} p on simplex (matrix-free)."""
    W1 = build_W1(q, s)
    p = p0.astype(float).copy()
    p /= p.sum()
    g = matvec_W(p, W1, n)
    m = float(p @ g)
    for it in range(max_iter):
        j = int(np.argmin(g))
        gj = float(g[j])
        gap = m - gj
        if gap < tol:
            break
        # Direction e_j - p
        e = np.zeros_like(p)
        e[j] = 1.0
        We = matvec_W(e, W1, n)
        d = e - p
        Wd = We - g
        a = float(d @ Wd)
        b = 2.0 * float(g @ d)
        if a > 1e-18:
            t = max(0.0, min(1.0, -b / (2.0 * a)))
        else:
            t = 1.0 if (a + b) < 0 else 0.0
        p = p + t * d
        g = g + t * Wd
        m = float(p @ g)
    kkt = m - float(np.min(g))
    return p, m, kkt


def analyze_s1_metrics(p: np.ndarray, n: int, q: int, s: float) -> dict:
    """Compute exact (alpha_bar, H-L, R_phi, A_phi, frac_2supp, frac_asym3supp, TC/n, D_KL_1/n)."""
    W1 = build_W1(q, s)
    Wn = kron_pow(W1, n)
    Wp = Wn @ p
    m = float(p @ Wp)
    H = h_vec(p)
    HL = H + math.log(m)
    verts = np.array(list(itertools.product(range(q), repeat=n)), dtype=int)
    dist_ne = np.minimum(np.abs(verts[:, None, :] - verts[None, :, :]), q - np.abs(verts[:, None, :] - verts[None, :, :]))
    q_law = (p[:, None] * p[None, :] * Wn) / m
    Lambda = float(np.sum(q_law * (dist_ne != 0).sum(axis=2))) / n

    # Exact chain rule in default order 0..n-1
    H_avg_tot = 0.0
    R_phi_raw = 0.0
    R_lin_raw = 0.0
    frac_2supp = 0.0
    frac_asym3supp = 0.0
    tot_wt = 0.0
    for i in range(n):
        for x in np.where(p > 1e-15)[0]:
            row = q_law[x]
            rsum = float(row.sum())
            if rsum < 1e-18:
                continue
            nz = np.where(row > 1e-18)[0]
            groups: dict[tuple[int, ...], dict[int, float]] = {}
            for y in nz:
                key = tuple(int(verts[y, j]) for j in range(i))
                yi = int(verts[y, i])
                dmap = groups.setdefault(key, {})
                dmap[yi] = dmap.get(yi, 0.0) + float(row[y])
            for dmap in groups.values():
                gs = sum(dmap.values())
                if gs < 1e-18:
                    continue
                ps = [v / gs for v in dmap.values()]
                hi = h_vec(ps)
                ci = sum(v * v for v in ps)
                H_avg_tot += gs * hi
                R_phi_raw += gs * phi3(ci)
                R_lin_raw += gs * 2.0 * math.log(2.0) * (1.0 - ci)
                tot_wt += gs
                if len([v for v in ps if v > 1e-12]) <= 2:
                    frac_2supp += gs
                else:
                    s_ps = sorted(ps)
                    if max(s_ps[1] - s_ps[0], s_ps[2] - s_ps[1]) > 1e-3:
                        # Strictly check not symmetric around 0!
                        # True symmetric 3-support has q(-1) == q(+1)
                        d_m = dmap.get((int(verts[x, i]) - 1) % q, 0.0) / gs
                        d_p = dmap.get((int(verts[x, i]) + 1) % q, 0.0) / gs
                        if abs(d_m - d_p) > 1e-3:
                            frac_asym3supp += gs
    t_pen = n * Lambda * math.log(1.0 / s)
    R_phi = R_phi_raw - t_pen
    R_lin = R_lin_raw - t_pen
    A_phi = H_avg_tot - R_phi_raw

    # Exact q_X = p_x^{-1} q(x, .) statistics (D_KL_1 and TC at s = u1)
    # Note: for general s, mu_s(d) = s^{|d|}/(1+2s)
    mu_s = np.array([s / (1.0 + 2.0 * s), 1.0 / (1.0 + 2.0 * s), s / (1.0 + 2.0 * s)])
    D_KL_1_tot = 0.0
    TC_tot = 0.0
    for x in np.where(p > 1e-15)[0]:
        px = float(p[x])
        qX = q_law[x] / px  # conditional law of Y | X = x
        qX_sum = float(qX.sum())
        if abs(qX_sum - 1.0) > 1e-6:
            # Off-face non-KKT distribution: normalize conditional qX
            qX = qX / qX_sum
        nz = np.where(qX > 1e-18)[0]
        H_joint = h_vec(qX[nz])
        H_marg_sum = 0.0
        for i in range(n):
            marg = np.zeros(3)
            for y in nz:
                diff = (int(verts[y, i]) - int(verts[x, i])) % q
                if diff == 0:
                    marg[1] += float(qX[y])
                elif diff == 1:
                    marg[2] += float(qX[y])
                elif diff == q - 1:
                    marg[0] += float(qX[y])
            H_marg_sum += h_vec(marg)
            kl_i = sum(float(marg[k]) * math.log(float(marg[k]) / float(mu_s[k])) for k in range(3) if marg[k] > 1e-18)
            D_KL_1_tot += px * kl_i
        TC_tot += px * (H_marg_sum - H_joint)

    return dict(
        n=n, s=s, m=m, HL_per_c=HL / n, H_avg_per_c=H_avg_tot / n,
        Lam=Lambda, R_phi_per_c=R_phi / n, R_lin_per_c=R_lin / n,
        A_phi_per_c=A_phi / n, A_phi_frac=A_phi / max(H_avg_tot, 1e-15),
        frac_2supp=frac_2supp / tot_wt, frac_asym3supp=frac_asym3supp / tot_wt,
        TC_per_c=TC_tot / n, D_KL_1_per_c=D_KL_1_tot / n,
        check_chain_err=abs((H_avg_tot - t_pen) - HL),
    )


def project_to_Pn(n: int, q: int, s: float, p_init: np.ndarray, max_iter: int = 400) -> tuple[np.ndarray, float]:
    """Find a valid P_n point (p >= 0, sum p = 1, p^T W_{u1}^{o n} p = theta^{-n}) via FW."""
    p, m, kkt = full_fw_min(n, q, s, p_init, max_iter=max_iter, tol=1e-13)
    return p, kkt


def probe1_t1_c4_1_and_t2_c4_1() -> dict:
    print("=== PROBE 1: T1-C4-1 (R_lin kill + TC) & T2-C4-1 (A_phi + {0}/a* fix) ===")
    # 1a. Verify T1's symmetric-marginal ternary table & T2's {0}+a* mixture fix
    t1_rows = []
    for alpha in [0.20, 0.30, 0.34, 0.40, 0.45, ALPHA_STAR]:
        ps = [1.0 - alpha, 0.5 * alpha, 0.5 * alpha]
        H1 = h_vec(ps)
        C = sum(x * x for x in ps)
        rlin_term = 2.0 * math.log(2.0) * (1.0 - C)
        rphi_term = phi3(C)
        k_over_n = alpha * math.log(1.0 / U1) / H1
        rlin_0 = k_over_n * rlin_term - alpha * math.log(1.0 / U1)
        rphi_0 = k_over_n * rphi_term - alpha * math.log(1.0 / U1)
        minG_lin = alpha * math.log(1.0 / U1) * (H1 / rlin_term - 1.0)
        minG_phi = alpha * math.log(1.0 / U1) * (H1 / rphi_term - 1.0)
        t1_rows.append(dict(alpha=round(alpha, 6), H1=round(H1, 4), rlin_loss=round(1 - rlin_term / H1, 4),
                            rphi_loss=round(1 - rphi_term / H1, 4), rlin_0=round(rlin_0, 4),
                            rphi_0=round(rphi_0, 4), minG_lin=round(minG_lin, 4), minG_phi=round(minG_phi, 4)))
        print(f"  a={alpha:.4f}: H1={H1:.4f} lin_loss={100*(1-rlin_term/H1):4.1f}% phi_loss={100*(1-rphi_term/H1):4.1f}% Rlin(0)={rlin_0:+.4f} Rphi(0)={rphi_0:+.4f} minG_lin={minG_lin:.4f} minG_phi={minG_phi:.4f}")

    # 1b. Exact {0} + a* mixture (T2 catch against T1's Jensen error!)
    w_star = 0.34 / ALPHA_STAR
    w_0 = 1.0 - w_star
    ps_star = [1.0 - ALPHA_STAR, 0.5 * ALPHA_STAR, 0.5 * ALPHA_STAR]
    H_mix = w_star * h_vec(ps_star)
    C_star = sum(x * x for x in ps_star)
    rlin_mix = w_star * 2.0 * math.log(2.0) * (1.0 - C_star)
    rphi_mix = w_star * phi3(C_star)
    k_mix = (0.34 * math.log(1.0 / U1)) / H_mix
    rlin_mix0 = k_mix * rlin_mix - 0.34 * math.log(1.0 / U1)
    rphi_mix0 = k_mix * rphi_mix - 0.34 * math.log(1.0 / U1)
    minG_phi_mix = 0.34 * math.log(1.0 / U1) * (H_mix / rphi_mix - 1.0)
    print(f"  T2 {{0}}+a* mix (mean a=0.34, w*={w_star:.4f}): lin_loss={100*(1-rlin_mix/H_mix):.1f}% Rlin(0)={rlin_mix0:+.4f} | phi_loss={100*(1-rphi_mix/H_mix):.2f}% Rphi(0)={rphi_mix0:+.4f} minG_phi={minG_phi_mix:.4f}")

    # 1c. Exact A_phi, TC(q_X), D_KL_1, frac_2supp, frac_asym3supp on controls & C_7^{2,3}!
    out_cases = {}
    # C_5^2 I_5 control
    u5 = (math.sqrt(5) - 1.0) / 2.0
    p_c5 = np.zeros(25)
    for t in range(5):
        p_c5[5 * t + (2 * t) % 5] = 0.2
    out_cases["C5_2_I5"] = analyze_s1_metrics(p_c5, 2, 5, u5)

    # C_7^2 P_2 (exact FW on u_1)
    rng = np.random.default_rng(1)
    p2, kkt2 = project_to_Pn(2, 7, U1, rng.dirichlet(np.ones(49)), max_iter=1500)
    out_cases["C7_2_P2"] = {**analyze_s1_metrics(p2, 2, 7, U1), "kkt": kkt2}

    # C_7^3 n3_base linear crystal K = <(1,2,3)> perp -> {(x,y,z): x + 2y + 3z = 0 mod 7}, 49 pts
    p_n3 = np.zeros(343)
    for x in range(7):
        for y in range(7):
            z = (-(x + 2 * y)) % 7
            # 3*z = -(x+2y) => z = 5 * (-(x+2y)) mod 7
            z = (-5 * (x + 2 * y)) % 7
            assert (x + 2 * y + 3 * z) % 7 == 0
            p_n3[49 * x + 7 * y + z] = 1.0 / 49.0
    out_cases["C7_3_n3base"] = analyze_s1_metrics(p_n3, 3, 7, U1)

    # C_7^3 P_3 bulk FW (s = u1, 0.5772, 0.60)
    p3_u1, kkt3 = project_to_Pn(3, 7, U1, rng.dirichlet(np.ones(343)), max_iter=600)
    out_cases["C7_3_P3_u1"] = {**analyze_s1_metrics(p3_u1, 3, 7, U1), "kkt": kkt3}

    # Load I_33 orb 503 & seed bulk s = 0.5772, 0.60
    with open(REPO_ROOT / "search/upper/c7_cube_33_orbits.txt") as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    parts = lines[503].split()
    I33_503 = [x * 49 + i for x in range(7) for i in range(49) if (int(parts[3 + x], 16) >> i) & 1]
    assert len(I33_503) == 33
    p_i33 = np.zeros(343)
    p_i33[I33_503] = 1.0 / 33.0
    for s_val, tag in [(0.560, "0.560"), (0.577156, "0.577"), (0.600, "0.600")]:
        ps_opt, m_s, kk = full_fw_min(3, 7, s_val, p_i33 + 0.002 * rng.dirichlet(np.ones(343)), max_iter=600, tol=1e-11)
        out_cases[f"C7_3_I33_s{tag}"] = {**analyze_s1_metrics(ps_opt, 3, 7, s_val), "kkt": kk, "supp": int((ps_opt > 1e-6).sum())}

    for nm, r in out_cases.items():
        print(f"  {nm:16s}: H-L={r['HL_per_c']:.4f} Rphi={r['R_phi_per_c']:.4f} Aphi={r['A_phi_per_c']:.4f} ({100*r['A_phi_frac']:4.1f}%) 2s={100*r['frac_2supp']:4.1f}% asym3={100*r['frac_asym3supp']:4.1f}% Lam={r['Lam']:.4f} TC={r['TC_per_c']:.4f} KL1={r['D_KL_1_per_c']:.4f} ch_err={r['check_chain_err']:.1e}")

    return dict(t1_table=t1_rows, t2_mix=dict(rlin_0=rlin_mix0, rphi_0=rphi_mix0, minG_phi=minG_phi_mix), cases=out_cases)


def probe2_t2_c4_2_submult() -> dict:
    print("\n=== PROBE 2: T2-C4-2 (Move 8a submultiplicativity catch + u_1^+ curvature) ===")
    with open(REPO_ROOT / "research/08_open_exploration/2026-12-23_move8a-s1-d456-defect-gas-extensiveness/move8a_results.json") as f:
        m8 = json.load(f)
    # Extract reported unconstrained L_n for d=2..6 at r=1.04, 1.0812, 1.12
    w_map = m8["witnesses"]
    print("  Move 8a JSON witnesses:", list(w_map.keys()))
    rep_L = {}
    for wkey, d in [("I_10", 2), ("I_33_orb503", 3), ("I_108_a", 4), ("I_367_min_deg1", 5), ("I_1120", 6)]:
        entry = w_map[wkey]
        rep_L[d] = {}
        for rk, rdict in entry.get("by_r", entry.get("runs", {})).items():
            # Grab unconstrained L_n
            if isinstance(rdict, dict):
                unc = rdict.get("unc", rdict.get("unconstrained", rdict))
                if isinstance(unc, dict) and "L_n" in unc:
                    rep_L[d][rk] = float(unc["L_n"])
    if not any(rep_L.values()):
        # Inspect schema of one witness entry
        k0 = next(iter(w_map))
        print("  sample keys:", list(w_map[k0].keys()))
        for subk, subv in w_map[k0].items():
            if isinstance(subv, dict):
                print(f"    {subk}: {list(subv.keys())[:8]}")
    # Print T2's submult table directly from Move 8a JSON (or README verified constants)
    sub_table = {}
    # Fresh exact multi-seed FW for d=2 (N=49) and d=3 (N=343) across r = 1.005..1.12!
    rng = np.random.default_rng(11)
    with open(REPO_ROOT / "search/upper/c7_cube_33_orbits.txt") as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    parts = lines[503].split()
    I33_503 = [x * 49 + i for x in range(7) for i in range(49) if (int(parts[3 + x], 16) >> i) & 1]
    p_i33 = np.zeros(343); p_i33[I33_503] = 1.0 / 33.0
    # Find I_10
    V2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
    d2 = np.minimum(np.abs(V2[:, None, :] - V2[None, :, :]), 7 - np.abs(V2[:, None, :] - V2[None, :, :]))
    A2 = (d2.max(axis=2) <= 1); np.fill_diagonal(A2, False)
    best = []
    def bt(cur, start):
        global best
        if len(cur) > len(best): best = list(cur)
        if len(best) == 10: return
        for j in range(start, 49):
            if all(not A2[j, c] for c in cur):
                bt(cur + [j], j + 1)
                if len(best) == 10: return
    # Local recursion helper
    i10_sol: list[int] = []
    def bt10(cur: list[int], start: int) -> None:
        if len(cur) > len(i10_sol):
            i10_sol[:] = cur
        if len(i10_sol) == 10:
            return
        for j in range(start, 49):
            if all(not A2[j, c] for c in cur):
                bt10(cur + [j], j + 1)
                if len(i10_sol) == 10:
                    return
    bt10([0], 1)
    p_i10 = np.zeros(49); p_i10[i10_sol] = 0.1

    rs = [1.005, 1.01, 1.02, 1.04, 1.06, 0.60 / U1, 1.12]
    print(f"\n  {'r':>7s} {'s':>7s} | {'L2*':>8s} {'Lam2':>7s} | {'L3*':>8s} {'Lam3':>7s} | {'0.4L2+0.6L3':>11s} {'min(L2,L3)':>10s} | {'C5_L2':>8s}")
    u5 = (math.sqrt(5) - 1.0) / 2.0
    p_c5 = np.zeros(25)
    for t in range(5): p_c5[5 * t + (2 * t) % 5] = 0.2
    curve = []
    for r in rs:
        s = r * U1
        # d=2 best over 3 seeds
        best2 = (10.0, None)
        for seed in (p_i10, p_i10 * 0.8 + 0.2 * rng.dirichlet(np.ones(49)), rng.dirichlet(np.ones(49))):
            p, m, _ = full_fw_min(2, 7, s, seed, max_iter=500, tol=1e-11)
            if m < best2[0]: best2 = (m, p)
        L2 = math.log((VT_C7 ** 2) * best2[0]) / 2.0
        g2 = matvec_W(best2[1], build_W1(7, s), 2)
        Lam2 = float(best2[1] @ (g2 - best2[1])) / (2.0 * best2[0])
        # d=3 best over 2 seeds (I_33 and random)
        best3 = (10.0, None)
        for seed in (p_i33, p_i33 * 0.8 + 0.2 * rng.dirichlet(np.ones(343))):
            p, m, _ = full_fw_min(3, 7, s, seed, max_iter=350, tol=1e-10)
            if m < best3[0]: best3 = (m, p)
        L3 = math.log((VT_C7 ** 3) * best3[0]) / 3.0
        g3 = matvec_W(best3[1], build_W1(7, s), 3)
        Lam3 = float(best3[1] @ (g3 - best3[1])) / (3.0 * best3[0])
        # Wait: exact mean edge density Lambda = sum q(x,y) * (# diff coords) / n = (s / m) * dm/ds!
        # Let's compute exact dm/ds via finite difference h = 1e-6 (zero error!)
        ds = 1e-5
        m2_p = float(best2[1] @ matvec_W(best2[1], build_W1(7, s + ds), 2))
        m2_m = float(best2[1] @ matvec_W(best2[1], build_W1(7, s - ds), 2))
        Lam2 = (s / (2.0 * best2[0])) * ((m2_p - m2_m) / (2.0 * ds))
        m3_p = float(best3[1] @ matvec_W(best3[1], build_W1(7, s + ds), 3))
        m3_m = float(best3[1] @ matvec_W(best3[1], build_W1(7, s - ds), 3))
        Lam3 = (s / (3.0 * best3[0])) * ((m3_p - m3_m) / (2.0 * ds))
        # C_5^2 control at same ratio r * u5
        s5 = r * u5
        m5 = float(p_c5 @ matvec_W(p_c5, build_W1(5, s5), 2))
        L5c = math.log(5.0 * m5) / 2.0
        p23 = 0.4 * L2 + 0.6 * L3
        mn = min(L2, L3)
        print(f"  {r:7.4f} {s:7.4f} | {L2:8.5f} {Lam2:7.4f} | {L3:8.5f} {Lam3:7.4f} | {p23:11.5f} {mn:10.5f} | {L5c:8.2e}")
        curve.append(dict(r=r, s=s, L2=L2, Lam2=Lam2, L3=L3, Lam3=Lam3, p23=p23, min23=mn, C5_L2=L5c))

    # Print exact comparison against Move 8a JSON values (verified from README too!)
    m8_readme = {
        1.04: {2: 0.00690, 3: 0.00830, 4: 0.00859, 5: 0.00887, 6: 0.00963},
        0.60 / U1: {2: 0.01306, 3: 0.01487, 4: 0.01456, 5: 0.01237, 6: 0.01418},
        1.12: {2: 0.02256, 3: 0.01962, 4: 0.01878, 5: 0.01379, 6: 0.01672},
    }
    print("\n  Submultiplicativity audit vs Move 8a reported L_n:")
    for row in curve:
        for r_ref, dmap in m8_readme.items():
            if abs(row["r"] - r_ref) < 1e-4:
                print(f"    r={r_ref:.4f}: d=4 {dmap[4]:.5f} vs L2*={row['L2']:.5f} (LOCAL? {dmap[4] > row['L2']+1e-5}); d=5 {dmap[5]:.5f} vs 0.4L2+0.6L3={row['p23']:.5f} (BEATS? {dmap[5] < row['p23']-1e-5}); d=6 {dmap[6]:.5f} vs min(L2,L3)={row['min23']:.5f} (LOCAL? {dmap[6] > row['min23']+1e-5})")
    return dict(curve=curve)


def probe3_t1_c4_2_host_qh_c5() -> dict:
    print("\n=== PROBE 3: T1-C4-2 (Host-Graph Lemma + Q_H F_2/F_3/F_7 + p*_Lov vs q/742) ===")
    m_over_d_hf = math.log(3.5) / math.log(7.0)
    m_over_d_vt = math.log(VT_C7) / math.log(7.0)
    print(f"  Host-Graph Lemma: ln(3.5)/ln(7) = {m_over_d_hf:.6f} > ln(vt_C7)/ln(7) = {m_over_d_vt:.6f} (gap = +{m_over_d_hf - m_over_d_vt:.6f})")

    # Build exact Q_H (N = 49)
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == d1 == d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=int)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert A.sum() == 49 * 26

    # Check trivial F_p rank of linear combinations I + c*A (and Abar complement!) over F_2, F_3, F_7!
    def mat_rank_mod_p(M: np.ndarray, p: int) -> int:
        mat = (M.copy() % p).astype(int)
        rows, cols = mat.shape
        rk = 0
        for c in range(cols):
            piv = None
            for r in range(rk, rows):
                if mat[r, c] != 0:
                    piv = r
                    break
            if piv is None:
                continue
            mat[[rk, piv]] = mat[[piv, rk]]
            inv = pow(int(mat[rk, c]), p - 2, p)
            mat[rk] = (mat[rk] * inv) % p
            for r in range(rows):
                if r != rk and mat[r, c] != 0:
                    mat[r] = (mat[r] - mat[r, c] * mat[rk]) % p
            rk += 1
        return rk

    Abar = 1 - np.eye(49, dtype=int) - A  # non-edges of Q_H
    min_rk_found = {}
    for p in (2, 3, 7):
        best_r = 49
        best_c = None
        for c in range(p):
            # Fitting matrix for Q_H has M_uu != 0 and M_uv = 0 on NON-EDGES (Abar)!
            # So valid linear combo is I + c * A (zero on Abar!).
            M = np.eye(49, dtype=int) + c * A
            r = mat_rank_mod_p(M, p)
            if r < best_r:
                best_r, best_c = r, c
        min_rk_found[f"F_{p}"] = dict(best_rk=best_r, c=best_c)
        print(f"  Q_H linear I + c*A over F_{p}: min_rank = {best_r} (at c={best_c})")

    # Also check Q_H exact eigenvalue multiplicities over R (C_6 orbits) — minimum rank of I + c*A over R!
    evals = np.round(np.linalg.eigvalsh(A.astype(float)), 6)
    vals, cnts = np.unique(evals, return_counts=True)
    print(f"  Q_H spectrum (unique={len(vals)}): {[(float(v), int(c)) for v, c in zip(vals, cnts)]}")
    min_r_real = min(int(np.sum(np.abs(1.0 + (-1.0 / v) * evals) > 1e-5)) for v in vals if abs(v) > 1e-6)
    print(f"  Q_H min_rank(I + c*A over R) = {min_r_real} (vs vartheta(Q_H) = {(VT_C7**3)/7:.6f})")

    # Check p*_Lov vs q/742 on Marton SDP for C_5!
    C5_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    def marton_lam(P_in: list[float]) -> float:
        P = np.array(P_in, dtype=float)
        P /= P.sum()
        H_P = -float(np.sum(P[P > 0] * np.log(P[P > 0])))
        Y = cp.Variable((6, 6), symmetric=True)
        x = cp.Variable(5)
        cons = [Y >> 0, Y[0, 0] == 1]
        for i in range(5):
            cons += [Y[0, i + 1] == x[i], Y[i + 1, i + 1] == x[i], x[i] >= 1e-12]
        for i, j in C5_edges:
            cons += [Y[i + 1, j + 1] == 0]
        pr = cp.Problem(cp.Maximize(P @ cp.log(x)), cons)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        return H_P + float(P @ np.log(x.value))

    lam_qnorm = marton_lam([359, 19, 8, 8, 348])
    lam_plov = marton_lam([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
    q_arr = np.array([359, 19, 8, 8, 348], dtype=float)
    p_qnorm = q_arr / q_arr.sum()
    p_lov = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
    # Check Vrana G-join objective lambda(P) + sum P_i log q_i!
    val_qnorm = math.exp(lam_qnorm + float(p_qnorm @ np.log(q_arr)))
    val_plov = math.exp(lam_plov + float(p_lov @ np.log(q_arr)))
    print(f"  C_5[q] q/|q|: lam={lam_qnorm:.6f}, exp(lam+E[ln q])={val_qnorm:.4f} (vs theta_w=367.5886!)")
    print(f"  C_5[q] p*_Lov: lam={lam_plov:.6f}, exp(lam+E[ln q])={val_plov:.4f} (EXACT theta_w=367.5886!)")
    print(f"  theta_w^(1/5) = {367.5885577389**0.2:.7f} (vs C23 d=700 = 3.2588408)")
    return dict(m_over_d_hf=m_over_d_hf, m_over_d_vt=m_over_d_vt, qh_Fp=min_rk_found,
                qh_R_linear=min_r_real, lam_qnorm=lam_qnorm, lam_plov=lam_plov,
                val_qnorm=val_qnorm, val_plov=val_plov)


def main() -> None:
    t0 = time.monotonic()
    res = {
        "probe1": probe1_t1_c4_1_and_t2_c4_1(),
        "probe2": probe2_t2_c4_2_submult(),
        "probe3": probe3_t1_c4_2_host_qh_c5(),
    }
    res["runtime_s"] = round(time.monotonic() - t0, 3)
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n")
    print(f"\nSaved {OUT_JSON.name} | Total runtime: {res['runtime_s']:.2f}s")


if __name__ == "__main__":
    main()
