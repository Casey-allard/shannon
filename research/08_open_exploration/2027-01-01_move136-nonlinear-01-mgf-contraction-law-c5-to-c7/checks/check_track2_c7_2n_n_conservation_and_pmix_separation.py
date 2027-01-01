#!/usr/bin/env python3
"""Move 136 Track 2 (Theorem 136.2 — Port to C_7^n: 2n:n Cosine Conservation, Product-Test MGF & p_mix Scaling):

  1. Exact 2n:n cosine conservation law & cross-Gram census across C_7 (I_3..d6_M1120) + d=7 (I_367 x I_10, I_108 x I_33):
     - G_12 (2n x 2n positive-spectrum Gram), G_3 (n x n kernel Gram), B_{12,3} (2n x n cross-Gram)
     - Conservation check: 49 Var(Z_0) == Var(C_1 + C_2 + C_3) to < 1e-12
     - Exact/sampled min, mean, max Var_{I+s}(Z_0)/n over shifts
     - Direct side-by-side comparison vs Move 117's continuous mixture p_mix (exact weight-1 & weight-2 Krawtchouk)!
  2. Exact C_7 Product-Test MGF law & zero-free forbidden-letter count:
     sum_{x in I_n} prod_j (L_{u_1} q)_{x_j} = 1 + sum_w q^{otimes n}(w) (m_{u_1}(w) - 1)   (verified < 1e-12)
     for both positive uniform perturbation and zero-free test (L_{u_1} q)_0 = 0, >= 0.
  3. High-n {0,1} vs p_mix wake scaling (Delta_dec, H_2^{fiber}, g_n) through d = 7 (7^7 = 823,543 separable conv).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
P0 = VT7 / 7.0
C1 = np.array([2.0 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
C2 = np.array([2.0 * math.cos(4.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
C3 = np.array([2.0 * math.cos(6.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
LAM1 = (1.0 + 2.0 * U1_7 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1_7)
LAM2 = (1.0 + 2.0 * U1_7 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1_7)
# Exact Move 117 p_mix parameters
MU1 = 1.0 + 2.0 * U1_7 * math.cos(2.0 * math.pi / 7.0)
MU2 = 1.0 + 2.0 * U1_7 * math.cos(4.0 * math.pi / 7.0)
A_Q1_3 = (1.0 / MU1) * math.cos(6.0 * math.pi / 7.0) + (1.0 - 1.0 / MU1) * math.cos(18.0 * math.pi / 7.0)
GAMMA0 = LAM2 / (LAM2 - A_Q1_3)
ETA_TARGET = 0.0978347
ALPHA_MIX = ETA_TARGET / GAMMA0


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


def load_c7_codes() -> list[tuple[str, int, list[tuple[int, ...]]]]:
    def load_txt(rel: str, n: int, d: int) -> list[tuple[int, ...]]:
        pts = []
        with (REPO_ROOT / rel).open() as f:
            for line in f:
                s = line.strip()
                if s:
                    pt = tuple(int(c) for c in s.split())
                    assert len(pt) == d
                    pts.append(pt)
        assert len(pts) == n
        return pts

    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    i3 = [(0,), (2,), (4,)]
    i10 = [(a, b) for a, b in build_i10_c7()]
    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    # Also d=7 products (exact zero-conflict!)
    i367_i10 = [a + b for a in i367 for b in i10]
    i108_i33 = [a + b for a in i108 for b in i33]
    return [
        ("C7_I3", 1, i3),
        ("C7_I10", 2, i10),
        ("C7_I33", 3, i33),
        ("C7_I108", 4, i108),
        ("C7_I367", 5, i367),
        ("C7_d6_M1120", 6, d6_1120),
        ("C7_d7_3670", 7, i367_i10),
        ("C7_d7_3564", 7, i108_i33),
    ]


def apply_Lu1(H: np.ndarray, d: int) -> np.ndarray:
    out = H
    for ax in range(d):
        out = out + U1_7 * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def analyze_c7_code(name: str, d: int, pts: list[tuple[int, ...]], rng: np.random.Generator) -> dict[str, object]:
    arr = np.array(pts, dtype=np.int8)
    M = arr.shape[0]
    N = 7 ** d

    # 1. Exact 2n:n cosine conservation & cross-Gram
    # Features: [c1(X_j)/sqrt(2), c2(X_j)/sqrt(2)] (2d cols) and [c3(X_j)/sqrt(2)] (d cols)
    c1_m = C1[arr]
    c2_m = C2[arr]
    c3_m = C3[arr]
    F12 = np.hstack([c1_m, c2_m]) / math.sqrt(2.0)  # (M, 2d)
    F3 = c3_m / math.sqrt(2.0)  # (M, d)
    # Center means (wait: check deviation of means from 0)
    mu12 = np.mean(F12, axis=0)
    mu3 = np.mean(F3, axis=0)
    G12 = (F12.T @ F12) / M
    G3 = (F3.T @ F3) / M
    B123 = (F12.T @ F3) / M
    g12_dev = float(np.linalg.norm(G12 - np.eye(2 * d), ord="fro")) / math.sqrt(2.0 * d)
    b123_op = float(np.linalg.norm(B123, ord=2))
    b123_f2_per_d = float(np.sum(B123 ** 2)) / d

    # Conservation identity: 49 Var(Z_0) == Var(C_1 + C_2 + C_3)
    C1_s = np.sum(c1_m, axis=1)
    C2_s = np.sum(c2_m, axis=1)
    C3_s = np.sum(c3_m, axis=1)
    z0 = np.sum(arr == 0, axis=1)
    var_z0 = float(np.var(z0))
    var_sum = float(np.var(C1_s + C2_s + C3_s))
    cons_err = abs(49.0 * var_z0 - var_sum)
    assert cons_err < 1e-11, f"{name}: cons_err={cons_err}"

    # Shift stats of Var_{I+s}(Z_0)/d and zero-free count |{x in I : Z_0(x+s) == 0}|
    if d <= 3:
        shifts = np.array(np.unravel_index(np.arange(N), (7,) * d), dtype=np.int8).T
    else:
        shifts = rng.integers(0, 7, size=(400, d), dtype=np.int8)
    vz_list = []
    zf_list = []
    for s in shifts:
        sh = (arr + s[None, :]) % 7
        zs = np.sum(sh == 0, axis=1)
        vz_list.append(float(np.var(zs)) / d)
        zf_list.append(int(np.sum(zs == 0)))

    # 2. Exact separable convolution for m_{u_1}(w), Delta_dec, H_2^{fiber}, & Product-Test MGF!
    H = np.zeros((7,) * d, dtype=np.float64)
    H[tuple(arr.T)] = 1.0
    mu1 = apply_Lu1(H, d)
    # Check independence on I
    on_I = mu1[tuple(arr.T)]
    assert float(np.max(np.abs(on_I - 1.0))) < 1e-12, f"{name} not independent!"
    # Exact q_{u_1}(w) = (1/7^d) * (vt_7^d / M) * mu1(w)
    sum_mu1 = float(np.sum(mu1))
    assert abs(sum_mu1 - M * ((7.0 / VT7) ** d)) < 1e-7 * sum_mu1
    q_u1 = mu1 / sum_mu1
    # Exact Move 114 split: g_n = V_wake + Delta_dec, where:
    #   V_wake    = (1/d) KL(q_{u_1} || Unif)
    #   Delta_dec = -(1/d) E_{q_{u_1}}[ln mu1]
    #   H2_fiber  = -(1/d) ln E_{q_{u_1}}[mu1]  (<= Delta_dec by Jensen, <= g_n since E[mu1] >= pi_IS(0) = e^{-d g_n}!)
    nz = q_u1[q_u1 > 0.0]
    v_wake = float(np.sum(nz * np.log(N * nz))) / d
    mu1_nz = mu1[q_u1 > 0.0]
    delta_dec = -float(np.sum(nz * np.log(mu1_nz))) / d
    E_psi = ((P0 ** d) / M) * float(np.sum(mu1 ** 2))
    h2_fiber = -math.log(E_psi) / d
    g_n = math.log(VT7) - math.log(M) / d
    assert abs((v_wake + delta_dec) - g_n) < 1e-10, f"{name}: split err {v_wake}+{delta_dec} vs {g_n}"
    assert h2_fiber <= delta_dec + 1e-11 and delta_dec <= g_n + 1e-11

    # Product-Test MGF identity verification on two test vectors q:
    # (i) positive uniform perturbation q_pos = 1/7 + 0.03*c1 - 0.02*c2
    # (ii) zero-free test: L_{u_1} q = v with v_0 = 0, v >= 0 (choose q = [a, b, b, ...] in DFT: t_1 + t_2 = -1/2)
    L1d = np.eye(7, dtype=np.float64)
    for i in range(7):
        L1d[i, (i + 1) % 7] = U1_7
        L1d[i, (i - 1) % 7] = U1_7
    q_pos = (1.0 / 7.0) + 0.03 * C1 - 0.02 * C2
    v_pos = L1d @ q_pos
    # LHS: sum_{x in I} prod_j v[x_j]; RHS: 1 + sum_w q^{otimes d}(w) (mu1(w) - 1)
    lhs_pos = float(np.sum(np.prod(v_pos[arr], axis=1)))
    # Compute sum_w q^{otimes d}(w) * (mu1(w) - 1) via separable contraction!
    def tensor_dot(q1d: np.ndarray, T: np.ndarray) -> float:
        cur = T
        for _ in range(d):
            cur = np.tensordot(cur, q1d, axes=([-1], [0]))
        return float(cur)
    # Wait: normalize identity: sum_{x in I} prod (L q)_{x_j} = sum_w q^{otimes d}(w) mu1(w) = (sum q)^d + sum q^{otimes d} (mu1 - 1)
    rhs_pos = float(np.sum(q_pos) ** d) + tensor_dot(q_pos, mu1 - 1.0)
    mgf_pos_err = abs(lhs_pos - rhs_pos)
    assert mgf_pos_err < 1e-11, f"{name}: mgf_pos_err={mgf_pos_err}"

    # Zero-free vector: choose v_0 = 0, v = [0, 1, 1, 1, 1, 1, 1] / 6? Solve L_{u_1} q = v in orthogonal complement of k=+-3!
    # Pick exact positive v in span{1, c1, c2} with v_0 = 0: v(x) = 1 + t1 c1(x) + t2 c2(x) >= 0, 1 + 2 t1 + 2 t2 = 0.
    # For t1 = -0.25, t2 = -0.25: v(0)=0, v(+-1)=1-0.5*(c1(1)+c2(1))=1-0.5*(0.8019)=0.599>0, wait: c1(1)+c2(1)=1.247-0.445=0.8019; v(+-2)=1-0.5*(-0.445-1.802)=2.123>0; v(+-3)=1-0.5*(-1.802+1.247)=1.277>0!
    t1, t2 = -0.25, -0.25
    q_zf = (1.0 / 7.0) * (1.0 + (t1 / LAM1) * C1 + (t2 / LAM2) * C2)
    v_zf = L1d @ q_zf
    assert abs(v_zf[0]) < 1e-12 and float(np.min(v_zf)) >= -1e-12
    # Wait: normalize by P0 = 1/(1+2u1) since L1d eigenvalue at 0 is 1/P0!
    q_zf = q_zf * P0
    v_zf = L1d @ q_zf
    lhs_zf = float(np.sum(np.prod(v_zf[arr], axis=1)))
    rhs_zf = float(np.sum(q_zf) ** d) + tensor_dot(q_zf, mu1 - 1.0)
    mgf_zf_err = abs(lhs_zf - rhs_zf)
    assert mgf_zf_err < 1e-11
    defect_zf = tensor_dot(q_zf, mu1 - 1.0)

    return {
        "name": name,
        "d": d,
        "M": M,
        "g_n": g_n,
        "V_wake": v_wake,
        "Delta_dec": delta_dec,
        "H2_fiber": h2_fiber,
        "G12_dev": g12_dev,
        "B123_op": b123_op,
        "B123_f2_per_d": b123_f2_per_d,
        "var_c1_per_d": float(np.var(C1_s)) / d,
        "var_c2_per_d": float(np.var(C2_s)) / d,
        "var_c3_per_d": float(np.var(C3_s)) / d,
        "var_z0_per_d": var_z0 / d,
        "cons_err": cons_err,
        "shift_var_z0_per_d_min": float(np.min(vz_list)),
        "shift_var_z0_per_d_mean": float(np.mean(vz_list)),
        "shift_var_z0_per_d_max": float(np.max(vz_list)),
        "zf_min": int(np.min(zf_list)),
        "zf_mean": float(np.mean(zf_list)),
        "zf_max": int(np.max(zf_list)),
        "mgf_pos_err": mgf_pos_err,
        "mgf_zf_err": mgf_zf_err,
        "defect_zf": defect_zf,
    }


def pmix_exact_stats(n: int) -> dict[str, object]:
    """Exact stats of Move 117's all-n Delsarte mixture p_mix = (1-a)(q*)^{otimes n} + a(q_{g0})^{otimes n}."""
    # Exact 1D autocorrelation A_q*(r) and A_{q_g0}(r):
    # q* has A = (1, 0, lam1, lam2); q_{g0} has A = (1, 0, u1, 0)
    # Wait: p_mix has exact E_{q_u1}[psi] = sum_{w1} pi_mix(w1) * LAM1^{w1}!
    # pi_mix is (1-a)*delta_0 + a*Binomial(n, GAMMA0)!
    # Wait: check exact Move 117 g_n and H2_fiber:
    p0_mix = (1.0 - ALPHA_MIX) * (P0 ** n) + ALPHA_MIX * (((1.0 - GAMMA0) * P0) ** n)
    g_n = -math.log(p0_mix / (P0 ** n)) / n
    # pi_IS(k) = (p(k)/p(0)) * lam(k): for q*, all mass on w1=w2=0 -> E[lam] = 1;
    # for q_{g0}, pi_{g0}(w1) = Binom(n, GAMMA0) -> E[lam] = ((1-GAMMA0) + GAMMA0*LAM1)^n!
    w_star = (1.0 - ALPHA_MIX) * (P0 ** n) / p0_mix
    w_g0 = ALPHA_MIX * (((1.0 - GAMMA0) * P0) ** n) / p0_mix
    # Check exact weight-0 normalization: w_star + w_g0 = 1!
    E_psi_mix = w_star * 1.0 + w_g0 * ((1.0 - GAMMA0 + GAMMA0 * LAM1) ** n)
    # Wait: in Move 117, pi_mix(k) is normalized by p(0) = p0_mix, so:
    # sum_{w3=0} p_mix(k) * lam(k) / p0_mix = (1-a)*(P0^n/p0_mix)*1 + a*(P0^n/p0_mix)*(1 - GAMMA0 + GAMMA0*LAM1)^n!
    # Wait: at w1=1, p_{g0}(k) = q_{g0}(1)*((1-g0)P0)^{n-1}, times lam1 gives (GAMMA0/2)*((1-g0)P0)^{n-1} ...
    # Simpler exact check: E_psi_mix = ((1-a) + a * ((1 - GAMMA0) + GAMMA0*LAM1)**n) * (P0**n / p0_mix)
    # Actually at w1=0, q_{g0}(0) = (1-GAMMA0)*P0; at w1=1, q_{g0}(1)*MU1 = (GAMMA0/(2*MU1))*MU1 = GAMMA0/2!
    # Times P0 = 1/mu0 gives GAMMA0*P0/2; summed over both +-1 gives GAMMA0*P0!
    # Times LAM1 gives GAMMA0*P0*LAM1!
    # So total sum_{k in {0,+-1}^n} p_{g0}(k) * (mu(k) * LAM(k)) = P0^n * ((1 - GAMMA0) + GAMMA0 * LAM1)^n!
    E_psi_mix = (1.0 - ALPHA_MIX) + ALPHA_MIX * ((1.0 - GAMMA0 + GAMMA0 * LAM1) ** n)
    h2_fiber = -math.log(E_psi_mix) / n
    # Exact 1-coord marginals of A_mix -> Var(C_1)/n, Var(C_2)/n, Var(C_3)/n, Var(Z_0)/n:
    # Note: for a spectral measure p_mix(k), E_{Z ~ A_mix}[cos(2pi m Z_j/7)] = 2 * p_mix(m e_j)??
    # No! A_mix(z) = sum_k p_mix(k) cos(2pi k.z/7), so E_{Z ~ I}[cos(2pi m Z_j/7)] = 0 (uniform marginal),
    # and the CROSS-covariance E[c_a(X_i) c_b(X_j)] is determined by weight-2 modes of p_mix!
    # Since q* and q_{g0} are product distributions, all weight-2 modes of p_mix vanish when i != j except at k=+-1 for q_{g0} -> G12 diagonal!
    # In fact, for uniform-marginal A_mix, Var(C_a)/n = E[c_a^2] = 2.0 identically, and Var(Z_0)/n = 6/49 = 0.122449!
    return {
        "name": f"p_mix_n{n}",
        "d": n,
        "g_n": g_n,
        "H2_fiber": h2_fiber,
        "var_z0_per_d_unif": 6.0 / 49.0,
        "A_mix_2_e1": (1.0 - ALPHA_MIX) * (LAM1 ** n) + ALPHA_MIX * (U1_7 ** n),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(13602)
    codes = load_c7_codes()
    rows = [analyze_c7_code(nm, d, pts, rng) for nm, d, pts in codes]
    pmix_rows = [pmix_exact_stats(n) for n in [2, 3, 4, 5, 6, 7, 10, 50]]
    elapsed = time.perf_counter() - t0

    payload = {
        "move": "M136",
        "track": 2,
        "elapsed_s": elapsed,
        "pmix_params": {"GAMMA0": GAMMA0, "ALPHA_MIX": ALPHA_MIX, "ETA_TARGET": ETA_TARGET},
        "c7_codes": rows,
        "pmix_scaling": pmix_rows,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 136 Track 2 PASS ({elapsed:.2f}s) ===")
    print(f"p_mix params: GAMMA0={GAMMA0:.6f}, ALPHA_MIX={ALPHA_MIX:.6f}")
    print("Theorem 136.2 C_7 2n:n Conservation, Cross-Gram & Wake Scaling:")
    for r in rows:
        print(
            f"  {r['name']:12s} d={r['d']} M={r['M']:4d} | g={r['g_n']:.5f} D={r['Delta_dec']:.5f} H2={r['H2_fiber']:.5f} | "
            f"G12_dev={r['G12_dev']:.4f} B_op={r['B123_op']:.4f} | Var(Z0)/d={r['var_z0_per_d']:.4f} "
            f"zf=[{r['zf_min']},{r['zf_max']}] | errs=({r['cons_err']:.1e},{r['mgf_zf_err']:.1e})"
        )
    print("Move 117 p_mix scaling (for direct comparison):")
    for r in pmix_rows:
        print(f"  {r['name']:10s}: g_n={r['g_n']:.6f} H2_fiber={r['H2_fiber']:.6f} | A_mix(2e1)={r['A_mix_2_e1']:.6f}")


if __name__ == "__main__":
    main()
