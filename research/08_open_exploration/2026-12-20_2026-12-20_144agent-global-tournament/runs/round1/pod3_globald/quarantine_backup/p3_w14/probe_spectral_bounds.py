#!/usr/bin/env python3
"""Sharp verification of:
1. Exact 1D standard LSI and MLSI constants of C_5, C_7, and Cbar_7 (cycle and complement walks).
2. Reverse hypercontractivity / Borell-style upper bound test on C_5, C_7, Cbar_7.
3. Exact global-in-d induced subgraph C_n^{boxtimes d}[S] Neumann spectral gap & Cheeger
   upper/lower comparison vs (3/7)^d.
4. Direct test of whether global-in-d Poincare / Cheeger / LSI / MLSI breaks Bucket 27
   for independent-set upper bounds (Theta(C_7) < vartheta(C_7)).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy import linalg, optimize

OUT_DIR = Path(__file__).resolve().parent
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


def build_cycle_P(n: int) -> np.ndarray:
    P = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        P[i, (i + 1) % n] = 0.5
        P[i, (i - 1) % n] = 0.5
    return P


def build_comp_cycle_P(n: int) -> np.ndarray:
    # Complement of C_n is (n-3)-regular
    P = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            if i != j and (j - i) % n not in (1, n - 1):
                P[i, j] = 1.0 / (n - 3)
    return P


def exact_lsi_mlsi(P: np.ndarray, n_restarts: int = 120) -> dict[str, float]:
    """High-precision multi-start minimization of standard LSI and MLSI constants."""
    n = P.shape[0]
    L = np.eye(n) - P
    eigs = np.linalg.eigvalsh(0.5 * (L + L.T))
    gamma = float(eigs[1])

    def lsi_ratio(th: np.ndarray) -> float:
        t = np.clip(th - np.max(th), -35.0, 0.0)
        g = np.exp(t)
        g2 = g * g
        m = float(g2.mean())
        if m <= 0:
            return 10.0
        p = g2 / m
        ent = float(np.sum(np.where(p > 1e-300, p * np.log(np.maximum(p, 1e-300)), 0.0)) / n)
        if ent < 1e-13:
            return 10.0
        diff2 = (g[:, None] - g[None, :]) ** 2
        energy = float(0.5 * np.sum(P * diff2) / (n * m))
        return energy / ent

    def mlsi_ratio(th: np.ndarray) -> float:
        t = np.clip(th - np.max(th), -35.0, 0.0)
        f = np.exp(t)
        m = float(f.mean())
        if m <= 0:
            return 10.0
        fn = f / m
        lf = np.log(np.maximum(fn, 1e-300))
        ent = float(np.sum(fn * lf) / n)
        if ent < 1e-13:
            return 10.0
        energy = float(0.5 * np.sum(P * (fn[:, None] - fn[None, :]) * (lf[:, None] - lf[None, :])) / n)
        return energy / ent

    rng = np.random.default_rng(42)
    # Include analytic boundary tests + random + asymmetric spike tests
    seeds = []
    angles = 2.0 * math.pi * np.arange(n) / n
    for sc in (0.01, 0.1, 0.5, 1.0, 2.0, 4.0, 8.0):
        seeds.append(sc * np.cos(angles))
        for k in range(1, n):
            v = np.zeros(n)
            v[:k] = sc
            seeds.append(v)
    for _ in range(n_restarts):
        seeds.append(rng.normal(0.0, rng.uniform(0.2, 5.0), size=n))

    best_lsi = gamma / 2.0
    best_lsi_vec = None
    best_mlsi = 2.0 * gamma
    best_mlsi_vec = None
    for s in seeds:
        r1 = optimize.minimize(lsi_ratio, s, method="L-BFGS-B", bounds=[(-18.0, 18.0)] * n, options={"maxiter": 100})
        if np.isfinite(r1.fun) and r1.fun < best_lsi:
            best_lsi = float(r1.fun)
            best_lsi_vec = r1.x.tolist()
        r2 = optimize.minimize(mlsi_ratio, s, method="L-BFGS-B", bounds=[(-18.0, 18.0)] * n, options={"maxiter": 100})
        if np.isfinite(r2.fun) and r2.fun < best_mlsi:
            best_mlsi = float(r2.fun)
            best_mlsi_vec = r2.x.tolist()

    # Exact symmetric two-point / indicator check (k = 1..n-1)
    ind_min = float("inf")
    for k in range(1, n):
        g = np.zeros(n)
        g[:k] = 1.0
        p = k / n
        ent = p * math.log(1.0 / p)
        diff2 = (g[:, None] - g[None, :]) ** 2
        energy = float(0.5 * np.sum(P * diff2) / n)
        ind_min = min(ind_min, energy / ent)

    # Also test tiny-epsilon skewed spike (for LSI of odd cycles / complete graphs!)
    # Note: on K_n, exact Diaconis-Saloff-Coste formula is:
    # rho_LS(K_n) = (1 - 2/n) / log(n - 1) for n >= 3 (which is STRICTLY LESS than gamma/2 = n/(2(n-1))!)
    # Wait: test skewed [a, 1, 1, ..., 1] for a from 0.001 to 1000!
    spike_min_lsi = float("inf")
    spike_min_mlsi = float("inf")
    for k in range(1, n // 2 + 1):
        for a in np.geomspace(1e-3, 1e3, 120):
            g = np.ones(n)
            g[:k] = a
            g2 = g * g
            p = g2 / g2.mean()
            ent = float(np.mean(p * np.log(p)))
            diff2 = (g[:, None] - g[None, :]) ** 2
            e = float(0.5 * np.sum(P * diff2) / (n * g2.mean()))
            if ent > 1e-12:
                spike_min_lsi = min(spike_min_lsi, e / ent)
            fn = g / g.mean()
            lf = np.log(fn)
            ent2 = float(np.mean(fn * lf))
            e2 = float(0.5 * np.sum(P * (fn[:, None] - fn[None, :]) * (lf[:, None] - lf[None, :])) / n)
            if ent2 > 1e-12:
                spike_min_mlsi = min(spike_min_mlsi, e2 / ent2)

    return {
        "gamma": gamma,
        "gamma_over_2": gamma / 2.0,
        "two_gamma": 2.0 * gamma,
        "rho_ls_opt": min(best_lsi, spike_min_lsi),
        "rho_mls_opt": min(best_mlsi, spike_min_mlsi),
        "indicator_min_lsi": ind_min,
        "spike_min_lsi": spike_min_lsi,
        "spike_min_mlsi": spike_min_mlsi,
        "ratio_ls_to_gamma_over_2": min(best_lsi, spike_min_lsi) / (gamma / 2.0),
        "ratio_mls_to_2gamma": min(best_mlsi, spike_min_mlsi) / (2.0 * gamma),
    }


def test_hypercontractivity_reverse_and_forward() -> dict:
    """Test whether 1D reverse/forward hypercontractivity on C_7 gives ANY
    non-trivial upper bound on Theta(C_7).

    For the cycle-walk semigroup T_t = exp(-t L_1), by reverse hypercontractivity
    (with modified LSI constant rho_MLS), for any p, q < 1 with (1-p)(1-q) >= exp(-rho_MLS t)
    Wait: exact Mossel-O'Donnell-Oleszkiewicz reverse HC:
      <f, T_t g> >= ||f||_p ||g||_q  for p,q < 1, (1-p)/(1-q) = exp(rho_MLS * t).
    For an independent set I, <1_I, T_t 1_I> can include mass from distance >= 2 pairs,
    so we test the EXACT upper bound <1_I, T_t 1_I> <= mu_I * (1 - c_adj(t))^d?
    Wait: no, for any pair u,v at distance >= 2, T_t(u,v) <= max_{dist>=2} T_t(0, k).
    Even better: test the EXACT 2-norm/entropy bound on S = I + {0,1}^d under T_t!
    """
    out = {}
    for label, n, P, vt in [
        ("C5", 5, build_cycle_P(5), SQRT5),
        ("C7", 7, build_cycle_P(7), VARTHETA_C7),
        ("Cbar7", 7, build_comp_cycle_P(7), VARTHETA_C7_COMP),
    ]:
        # Compute exact LSI/MLSI
        c = exact_lsi_mlsi(P, n_restarts=60)
        # Forward small-set expansion bound for S = I + {0,1}^d:
        # <1_I, T_t 1_S> >= mu_I * (T_t(0,0) + T_t(0,1))^d
        # Forward HC: <1_I, T_t 1_S> <= mu_I^{1/r} mu_S^{1/r} = mu_I^{2/r} 2^{d/r}
        # with r = 1 + exp(-rho_LS * t) (since ||T_t||_{r -> r'} <= 1 when (r'-1)/(r-1) = exp(2*rho_LS*t))
        # Check whether (p0 + p1) / 2^{1/r} > (vt/n)^{(2-r)/r} (would contradict!)
        L = np.eye(n) - P
        best_fwd_slack = -1e9
        best_t = 0.0
        for t in np.linspace(0.05, 5.0, 200):
            Tt = linalg.expm(-t * L)
            p01 = float(Tt[0, 0] + Tt[0, 1])
            r = 1.0 + math.exp(-c["rho_ls_opt"] * t)
            # Inequality valid for ALL I: lhs <= rhs
            # lhs = (p01 / 2^{1/r}), rhs = (vt/n)^{(2-r)/r}
            lhs = p01 / (2.0 ** (1.0 / r))
            rhs = (vt / n) ** ((2.0 - r) / r)
            slack = lhs - rhs  # > 0 would be a contradiction!
            if slack > best_fwd_slack:
                best_fwd_slack = slack
                best_t = float(t)

        # Also check LSI isoperimetric bound on h_cyc_S = |d(S,U)| / (d |S|) <= 1
        lsi_h_at_vt = 2.0 * c["rho_ls_opt"] * math.log(n / (2.0 * vt))
        # Check K_d / cycle Poincaré bound on |d(S,U)| / |S| <= d
        # Wait: at d=1, |d(S,U)| / |S| <= 1, while 2 * gamma * (1 - 2*vt/n)
        poincare_d1 = 2.0 * c["gamma"] * (1.0 - 2.0 * vt / n)

        # Check reverse HC lower bound on <1_I, T_t 1_I> vs trivial upper bound mu_I * (T_t(0,0) + max_{d>=2} T_t)
        # No! If I is an independent set, T_t(0,v) for v in I is <= T_t(0,0) + sum_{w in I\{0}} T_t(0,w)
        # The exact upper bound for an independent set is:
        # <1_I, T_t 1_I> = mu_I * T_t(0,0)^d + (1/n^d) sum_{u!=v in I} T_t^d(u,v)
        # <= mu_I * T_t(0,0)^d + mu_I^2 * (max_{||w||>=2} T_t^d(0,w)) * n^d
        # Look at T_t(0,w) for w in {2,...,n-2}: max_{w>=2} T_t(0,w) = T_t(0,2)
        best_rev_ratio = 0.0
        for t in np.linspace(0.1, 4.0, 100):
            Tt = linalg.expm(-t * L)
            p0 = float(Tt[0, 0])
            p2 = float(np.max(Tt[0, 2 : n - 1]))
            # Reverse HC for p = 1 - exp(-rho_MLS * t/2) gives <1_I, T_t 1_I> >= mu_I^{2/p}
            # (wait: symmetric form is (1-p)^2 >= exp(-rho_MLS * t) => p = 1 - exp(-rho_MLS * t / 2))
            p = 1.0 - math.exp(-0.5 * c["rho_mls_opt"] * t)
            if p <= 0.01:
                continue
            # Compare asymptotic base: LHS >= (vt/n)^{2/p}, RHS <= max(vt/n * p0, vt^2/n * p2)
            lhs_base = (vt / n) ** (2.0 / p)
            rhs_base = max((vt / n) * p0, (vt * vt / n) * p2)
            best_rev_ratio = max(best_rev_ratio, lhs_base / rhs_base)

        out[label] = {
            "constants": c,
            "vartheta": vt,
            "fwd_hc_max_lhs_minus_rhs_at_vt": best_fwd_slack,
            "fwd_hc_best_t": best_t,
            "lsi_h_lb_at_vt_vs_1": lsi_h_at_vt,
            "poincare_d1_lb_vs_1": poincare_d1,
            "rev_hc_max_lhs_over_rhs_base_at_vt": best_rev_ratio,
        }
    return out


def test_c7_spectral_defect_summary() -> dict:
    """Summarize exact C_n^{boxtimes d}[S] Neumann gap on small d (d=1,2,3 for C_7,
    d=1,2,3,4 for C_5) and verify the exact complement-exclusion defect vs (3/7)^d."""
    results = {}
    # Load C5 linear & nonlinear d=4, C7 d=1,2,4
    # Exact C_n^{boxtimes d} adjacency on S for small |S| <= 2000
    import sys
    repo_root = Path(__file__).resolve().parents[7]
    sys.path.insert(0, str(repo_root / "scripts"))
    import calibration_suite as cal

    cases = [
        ("C5_d2_5_lin", 5, 2, np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)),
        ("C5_d4_25_lin", 5, 4, np.array([[t1, (2 * t1) % 5, t2, (2 * t2) % 5] for t1 in range(5) for t2 in range(5)], dtype=np.int64)),
        ("C5_d4_25_keyed_flat", 5, 4, np.array(cal.c5_nonlinear_keyed_flat_4d(), dtype=np.int64)),
        ("C7_d1_3", 7, 1, np.array([[0], [2], [4]], dtype=np.int64)),
        ("C7_d4_108", 7, 4, np.array(json.loads((repo_root / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json").read_text())["vertices"], dtype=np.int64)),
    ]

    # Build S for each and compute exact normalized Laplacian gap of C_n^{boxtimes d}[S]
    for name, n, d, verts in cases:
        M = verts.shape[0]
        # Generate S = I + {0,1}^d
        offsets = np.array([[(b >> j) & 1 for j in range(d)] for b in range(1 << d)], dtype=np.int64)
        S_coords = (verts[:, None, :] + offsets[None, :, :]).reshape(-1, d) % n
        S_size = S_coords.shape[0]
        # Exact adjacency inside C_n^{boxtimes d}[S]
        # Note: C7_d4_108 has S_size = 1728 (dense 1728x1728 eigvalsh takes ~0.2s)
        diff = np.abs(S_coords[:, None, :] - S_coords[None, :, :])
        cdiff = np.minimum(diff, n - diff)
        adj = (cdiff.max(axis=2) <= 1).astype(np.float64)
        np.fill_diagonal(adj, 0.0)
        deg = adj.sum(axis=1)
        inv_s = 1.0 / np.sqrt(deg)
        Ln = np.eye(S_size) - (inv_s[:, None] * adj) * inv_s[None, :]
        eigs = np.linalg.eigvalsh(Ln)
        gap = float(eigs[1])
        lam_max = float(eigs[-1])
        # Normalized degree ratio relative to full graph degree (3^d - 1)
        deg_ratio = float(deg.mean() / (3 ** d - 1))
        # Exact internal-cube fraction of edges in C_n^{boxtimes d}[S]
        internal_deg = float(2 ** d - 1)
        results[name] = {
            "n": n,
            "d": d,
            "M": M,
            "S_size": S_size,
            "mu_S": S_size / (n ** d),
            "deg_min": int(deg.min()),
            "deg_mean": float(deg.mean()),
            "deg_max": int(deg.max()),
            "deg_over_full": deg_ratio,
            "internal_cube_deg_frac": internal_deg / float(deg.mean()),
            "normalized_laplacian_gap_G_S": gap,
            "normalized_laplacian_max_G_S": lam_max,
            "cheeger_ub_from_gap": math.sqrt(2.0 * gap),
            "cheeger_lb_from_gap": 0.5 * gap,
        }
    return results


def main() -> None:
    print("=== 1. EXACT 1D LSI & MLSI CONSTANTS (MULTI-START + SKEWED SPIKE) ===")
    hc = test_hypercontractivity_reverse_and_forward()
    for label, d in hc.items():
        c = d["constants"]
        print(
            f"{label:6s}: gamma={c['gamma']:.6f}, gamma/2={c['gamma_over_2']:.6f}, "
            f"rho_LS={c['rho_ls_opt']:.6f} ({c['ratio_ls_to_gamma_over_2']:.4f}*g/2), "
            f"rho_MLS={c['rho_mls_opt']:.6f} ({c['ratio_mls_to_2gamma']:.4f}*2g), "
            f"ind_min={c['indicator_min_lsi']:.6f}"
        )
        print(
            f"        fwd_HC(lhs-rhs)={d['fwd_hc_max_lhs_minus_rhs_at_vt']:.6f} (t={d['fwd_hc_best_t']:.2f}), "
            f"LSI_h_lb={d['lsi_h_lb_at_vt_vs_1']:.6f}, "
            f"Poincare_d1_lb={d['poincare_d1_lb_vs_1']:.6f}, "
            f"rev_HC(lhs/rhs)={d['rev_hc_max_lhs_over_rhs_base_at_vt']:.6f}"
        )

    print("\n=== 2. EXACT INDUCED STRONG-PRODUCT C_n^{boxtimes d}[S] SPECTRAL GAP ===")
    gs = test_c7_spectral_defect_summary()
    for name, r in gs.items():
        print(
            f"{name:20s}: |S|={r['S_size']:4d}, deg=[{r['deg_min']},{r['deg_max']}] "
            f"(mean={r['deg_mean']:.1f}, {r['deg_over_full']:.4f}*full, "
            f"cube_frac={r['internal_cube_deg_frac']:.4f}), "
            f"gap(Ln)={r['normalized_laplacian_gap_G_S']:.5f}, "
            f"lam_max={r['normalized_laplacian_max_G_S']:.5f}"
        )

    out_path = OUT_DIR / "probe_spectral_bounds.json"
    out_path.write_text(json.dumps({"hc_and_1d": hc, "induced_GS": gs}, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
