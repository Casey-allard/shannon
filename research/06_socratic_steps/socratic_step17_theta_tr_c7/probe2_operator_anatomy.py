"""Step 17 Probe 2: Exact Operator-Algebra Anatomy of (P1)-(P5) on C_7^{box n}:
1. Test the exact universal projection-sum inequality tau((S-I)_+^2) <= C * tau(S^2 - S)
   for S = sum_{j=1}^M Q_j across random/adversarial projections!
2. Compute the exact spectrum, entropy, and contraction of the canonical CPTP channel
   E_0(X) = e^{-eps*n} sum_{xi in Core_7^n} w(xi) Q(xi) X Q(xi) on actual C_7^1, C_7^2, C_7^3
   codes vs Gate G1 C_5^2 & C_5^4 keyed-flat vs non-commuting M_9(C) umbrellas!
3. Test exact k-th operator moment / Stieltjes / free-probability realizability of
   the Lovasz 2-point correlation c_Lov^{otimes n}(delta) = beta_0^{wt_3(delta)} 1_{{0,+-3}^n}
   on C_7^{box n} (n = 1, 2, 3, 4): WHERE is the exact minimal non-realizability degree k(n)?!
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step17_theta_tr_c7")


def test_projection_sum_inequality() -> dict:
    """Test sup tau((S-I)_+^2) / tau(S^2 - S) over sums S = sum_{j=1}^M Q_j of orthogonal projections."""
    print("=== [Part 1] Testing Universal Projection-Sum Inequality: tau((S-I)_+^2) / tau(S^2 - S) ===")
    rng = np.random.default_rng(1701)
    max_ratio = 0.0
    worst_cfg = None

    for D in (2, 3, 4, 6, 8):
        for M in (2, 3, 4, 6, 10):
            for r in (1, 2):
                if r >= D:
                    continue
                for trial in range(40):
                    # Mix of random, near-orthogonal, and near-collinear projections
                    S = np.zeros((D, D), dtype=np.float64)
                    base = rng.standard_normal((D, r))
                    scale = 10.0 ** rng.uniform(-2.5, 0.5)
                    for j in range(M):
                        if trial % 3 == 0:
                            A = rng.standard_normal((D, r))
                        elif trial % 3 == 1:
                            # Near-orthogonal frame + small tilt
                            A = np.zeros((D, r))
                            for c in range(r):
                                A[(j * r + c) % D, c] = 1.0
                            A += scale * rng.standard_normal((D, r))
                        else:
                            A = base + scale * rng.standard_normal((D, r))
                        U, _ = np.linalg.qr(A)
                        S += U @ U.T
                    ev = np.linalg.eigvalsh(S)
                    num = float(np.sum(np.maximum(ev - 1.0, 0.0) ** 2))
                    den = float(np.sum(ev * ev - ev))
                    if den > 1e-12:
                        rat = num / den
                        if rat > max_ratio:
                            max_ratio = rat
                            worst_cfg = {"D": D, "M": M, "r": r, "ratio": rat, "ev": [round(float(x), 5) for x in ev]}

    # Also explicitly optimize to MAXIMIZE ratio for D=3,4, M=3,4,5,6, r=1 via Nelder-Mead / L-BFGS!
    opt_max = max_ratio
    opt_cfg = worst_cfg
    for D, M in [(3, 3), (3, 4), (4, 4), (4, 5), (5, 5), (6, 6)]:
        def neg_ratio(params):
            V = params.reshape(M, D)
            V = V / (np.linalg.norm(V, axis=1, keepdims=True) + 1e-12)
            S = V.T @ V
            ev = np.linalg.eigvalsh(S)
            den = float(np.sum(ev * ev - ev))
            if den < 1e-10:
                return 0.0
            return -float(np.sum(np.maximum(ev - 1.0, 0.0) ** 2)) / den

        for s in range(12):
            x0 = rng.standard_normal(M * D)
            res = minimize(neg_ratio, x0, method="BFGS", options={"maxiter": 200})
            val = -float(res.fun)
            if val > opt_max:
                opt_max = val
                V = res.x.reshape(M, D)
                V = V / np.linalg.norm(V, axis=1, keepdims=True)
                ev = np.linalg.eigvalsh(V.T @ V)
                opt_cfg = {"D": D, "M": M, "r": 1, "ratio": val, "ev": [round(float(x), 5) for x in ev]}

    print(f"  Random scan max ratio = {max_ratio:.6f}")
    print(f"  BFGS adversarial max  = {opt_max:.6f} at {opt_cfg}")
    # Also check ratio tau((S-I)_+) / sqrt(tau(S) * tau(S^2-S))!
    return {"random_max": max_ratio, "bfgs_max": opt_max, "worst_cfg": opt_cfg}


def test_lovasz_shell_projection_obstruction() -> dict:
    """Analyze the exact operator obstruction of c_Lov^{otimes n} on C_7^{box n}:
    At eps = 0, {Q(delta) : delta in {+-3}^n} are PAIRWISE ORTHOGONAL, so S_{[n]} = sum Q(delta) <= I!
    Wait: what about MORE GENERAL subsets T of {0, +-3}^n?
    Check exact independence/clique structure of the graph H_n = (C_7^c)^{box n} on Z_7^n!
    """
    print("\n=== [Part 2] Exact Clique/Projection-Packing Obstruction of c_Lov^{otimes n} on H_n = (C_7^c)^{box n} ===")
    c3 = math.cos(6.0 * math.pi / 7.0)
    beta0 = -1.0 / (2.0 * c3)
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    thbar7 = 7.0 / th7
    u1 = (math.cos(2.0 * math.pi / 7.0) - c3) / (1.0 - c3)
    u2 = (math.cos(4.0 * math.pi / 7.0) - c3) / (1.0 - c3)

    # On H_n = (C_7^c)^{box n}, two vertices delta, delta' are ADJACENT (meaning Q(delta) Q(delta') = 0 at eps=0!)
    # iff delta - delta' in Core_7^n \ {0} = {-2,-1,0,1,2}^n \ {0}.
    # Any CLIQUE K in H_n gives sum_{delta in K} Q(delta) <= I at eps=0, hence sum_{delta in K} c_Lov(delta) <= 1!
    # Wait: what is the MAXIMUM of sum_{delta in K} c_Lov^{otimes n}(delta) over ALL cliques K of H_n \ {0}?!
    # Check n=1: H_1 = C_7^c (edges +-1, +-2 in Z_7).
    # Cliques in H_1 \ {0} = {1,2,3,4,5,6}: max clique of H_1 containing {3, 4} is {3, 4}?
    # Wait: 4 - 3 = 1 in Core -> {3, 4} IS a clique! Can we add 2 or 5? 5 - 3 = 2 in Core, 5 - 4 = 1 in Core -> {3, 4, 5} IS a 3-clique!
    # Check c_Lov on {3, 4, 5}: c(3)=beta0, c(4)=beta0, c(5)=0 -> sum = 2*beta0 = 1.109916!
    # What about n=1 with NON-ZERO c(delta) at eps > 0?
    # Wait: for ANY n, if K = {+-3}^n, K is a CLIQUE in H_n of size 2^n, with c_Lov sum = (2*beta0)^n = 1.109916^n!
    # Can ANY clique K of H_n have LARGER sum_{delta in K} c_Lov^{otimes n}(delta) than (2*beta0)^n?!
    # Check: if delta in K has delta_j = 0, then NO delta' in K can have delta'_j = +-3 (since 0 - (+-3) = -+3 NOT in Core)!
    # Therefore EVERY vertex in a clique K of H_n with support inside {0, +-3}^n MUST HAVE THE EXACT SAME SUPPORT S subseteq [n]!!
    # So the MAXIMUM clique sum in {0, +-3}^n is EXACTLY (2*beta0)^n = 1.109916^n (attained at S = [n])!
    #
    # NOW CHECK SOMETHING COMPLETELY NEW!!
    # What about the NON-COMMUTATIVE VARIANCE / FOURTH-MOMENT / SPECTRAL OBSTRUCTION of the CPTP channel E_0?!
    # Recall at ANY eps >= 0:
    #   T_0 := sum_{xi in Core_7^n} w(xi) Q(xi) = e^{eps*n} I
    #   S_n := sum_{delta in {+-3}^n} Q(delta)
    #   AND for ANY choice of real weights a(xi) on Z_7^n, define the Hermitian operator
    #   A = sum_xi a(xi) Q(xi).
    #   Wait: what is the MAXIMUM ratio  (Lovasz 2-pt bound on tau(Q(0) A)) / (true projection bound on tau(Q(0) A))?!
    # Let's check exact values for n=1,2,3,4 of:
    #   - Lovasz sum on {+-3}^n: (2 beta0)^n
    #   - Exact GV-code overlap rate vs (2 beta0)^n
    #   - Exact 1-copy spectral constants:
    res = {
        "th7": th7,
        "thbar7": thbar7,
        "beta0": beta0,
        "two_beta0": 2.0 * beta0,
        "u1": u1,
        "u2": u2,
        "two_u1": 2.0 * u1,
        "H_mu1_nats": -(
            (1.0 / th7) * math.log(1.0 / th7)
            + 2.0 * (u1 / th7) * math.log(u1 / th7)
            + 2.0 * (u2 / th7) * math.log(u2 / th7)
        ),
        "exp_H_mu1": math.exp(
            -(
                (1.0 / th7) * math.log(1.0 / th7)
                + 2.0 * (u1 / th7) * math.log(u1 / th7)
                + 2.0 * (u2 / th7) * math.log(u2 / th7)
            )
        ),
        "renyi2_eff_support": (th7 ** 2) / (1.0 + 2.0 * u1 ** 2 + 2.0 * u2 ** 2),
        "w_star_w_at_0": 1.0 + 2.0 * u1 ** 2 + 2.0 * u2 ** 2,
        "w_star_w_at_3": u2 ** 2 + 2.0 * u1 * u2,
    }
    print(f"  th7={th7:.6f}, 2*beta0={2*beta0:.6f}, 2*u1={2*u1:.6f}")
    print(f"  mu_1 Shannon eff-support = {res['exp_H_mu1']:.6f}, Renyi-2 eff-support = {res['renyi2_eff_support']:.6f}")
    print(f"  (w*w)(0)={res['w_star_w_at_0']:.6f}, (w*w)(3)={res['w_star_w_at_3']:.6f}, check sum={(res['w_star_w_at_0'] + 2*beta0*res['w_star_w_at_3']):.6f} == th7")
    return res


def test_cptp_channel_anatomy() -> dict:
    """Compute exact spectrum of the canonical self-adjoint CPTP channel
    E_0(X) = e^{-eps n} sum_{xi in Core_q^n} w(xi) Q(xi) X Q(xi)
    on classical C_5^2 (Gate G1), C_7^1 (I_3), C_7^2 (I_10), and non-commuting M_3(C) / M_9(C)!
    Wait: for classical IS I of size lambda in Z_q^n, Q(xi) in M_lambda(C) is:
    Recall Theorem 11.1 construction for classical IS I = {x_0, ..., x_{lam-1}}:
      U_x = e_k if x = x_k in I else 0 -> lifted to translation-covariant M_{a,b} = (1/lam) sum_x ...
      Equivalently, in M_lambda(C) directly:
      For each xi in Z_q^n, let v_xi = (1/sqrt(lam)) [omega^{xi . x_0}, ..., omega^{xi . x_{lam-1}}]^T in C^lam!
      CHECK:
        - ||v_xi||^2 = 1, so Q(xi) = v_xi v_xi^* is a RANK-1 ORTHOGONAL PROJECTION in M_lambda(C)!
        - (1/q^n) sum_xi Q(xi)_{a,b} = (1/lam) delta_{x_a, x_b} = (1/lam) I_lam!  (P2 EXACT!)
        - sum_xi chi_xi(s) Q(xi)_{a,b} = (q^n/lam) delta_{x_a - x_b, -s} = 0 for all s in E(G) since I is edge-free! (P3 EXACT!)
    OH!! HOW CLEAN IS THAT?! Every classical IS I of size lam gives an EXACT rank-1 family Q(xi) = v_xi v_xi^* in M_lam(C)!!
    """
    print("\n=== [Part 3] Exact CPTP Channel E_0(X) = e^{-eps n} sum w(xi) Q(xi) X Q(xi) Spectrum ===")
    out = {}

    def analyze_classical_code(name: str, q: int, d: int, code: list[tuple[int, ...]]):
        c = [math.cos(2.0 * math.pi * k / q) for k in range(q)]
        cmin = min(c)
        th = -q * cmin / (1.0 - cmin)
        w1 = np.array([(c[k] - cmin) / (1.0 - cmin) for k in range(q)], dtype=np.float64)
        lam = len(code)
        exp_eps = (th ** d) / lam
        pts = np.array(code, dtype=np.int64)  # (lam, d)

        # Build all xi in Core_q^d and their rank-1 projections Q(xi) = v_xi v_xi^*
        # Channel E_0(X) = exp_eps^{-1} sum_{xi in Core} w(xi) (v_xi^* X v_xi) v_xi v_xi^*!
        # Wait: since Q(xi) = |v_xi><v_xi| is rank 1, E_0 maps X -> sum_xi p_xi <v_xi|X|v_xi> |v_xi><v_xi|
        # which is an ENTANGLEMENT-BREAKING measure-and-prepare channel!
        # Its eigenvalues on M_lam(C) (dim lam^2) are the eigenvalues of the (|Core| x |Core|) Gram-squared matrix?
        # Even simpler: build the exact (lam^2 x lam^2) superoperator matrix of E_0 when lam <= 33!
        core_coords = [k for k in range(q) if w1[k] > 1e-12]
        xis = np.array(np.meshgrid(*([core_coords] * d), indexing="ij")).reshape(d, -1).T  # (M, d)
        ws = np.prod(w1[xis], axis=1)  # (M,)
        # Verify sum(ws) = th^d
        assert abs(np.sum(ws) - th ** d) < 1e-10
        # Phases V[m, a] = exp(2pi i (xis[m] . pts[a]) / q) / sqrt(lam)
        phases = (xis @ pts.T) % q
        V = np.exp(2j * np.pi * phases / q) / math.sqrt(lam)  # (M, lam)
        # Verify (P5): sum_m ws[m] V[m, a] conj(V[m, b]) == exp_eps * delta_{ab}
        T0 = (V.T * ws[None, :]) @ V.conj()
        p5_err = float(np.max(np.abs(T0 - exp_eps * np.eye(lam))))
        assert p5_err < 1e-11, f"{name}: p5_err={p5_err}"

        # Superoperator of E_0 on vec(X): sum_m (ws[m]/exp_eps) (v_m (x) v_m^*) (v_m (x) v_m^*)^*
        # = W_mat @ W_mat^* where W_mat has columns sqrt(ws[m]/exp_eps) * (v_m (x) conj(v_m))!
        # Its nonzero eigenvalues are IDENTICAL to the eigenvalues of W_mat^* W_mat (M x M) or W_mat W_mat^* (lam^2 x lam^2)!
        if lam <= 15:
            # Build lam^2 x lam^2 exact channel matrix
            W_cols = np.einsum("ma,mb->mab", V, V.conj()).reshape(len(xis), lam * lam)  # (M, lam^2)
            E_mat = (W_cols.T * (ws / exp_eps)[None, :]) @ W_cols.conj()  # (lam^2, lam^2)
            ev = np.sort(np.linalg.eigvalsh(E_mat))[::-1]
            # Check top eigenvalue == 1 (identity I is always fixed!)
            assert abs(ev[0] - 1.0) < 1e-11
            # Also check overlap <Q(0), E_0(Q(0))> / (1/lam) = lam * sum_m (ws[m]/exp_eps) |<v_0, v_m>|^4!
            v0 = np.ones(lam, dtype=np.complex128) / math.sqrt(lam)
            ov = np.abs(V @ v0.conj()) ** 2  # |<v_0, v_m>|^2
            q0_ret = float(np.sum((ws / exp_eps) * (ov ** 2)))  # = tau(Q(0) E_0(Q(0))) / tau(Q(0))
            rec = {
                "lam": lam,
                "exp_eps": exp_eps,
                "p5_err": p5_err,
                "top5_eigs": [round(float(x), 6) for x in ev[:6]],
                "spectral_gap": float(1.0 - ev[1]),
                "tr_E0": float(np.sum(ev)),
                "q0_retention": q0_ret,
                "q0_ret_lb_exp_neg_eps": 1.0 / exp_eps,
                "mult_eig_1": int(np.sum(ev > 1.0 - 1e-8)),
            }
        else:
            v0 = np.ones(lam, dtype=np.complex128) / math.sqrt(lam)
            ov = np.abs(V @ v0.conj()) ** 2
            q0_ret = float(np.sum((ws / exp_eps) * (ov ** 2)))
            rec = {
                "lam": lam,
                "exp_eps": exp_eps,
                "p5_err": p5_err,
                "q0_retention": q0_ret,
                "q0_ret_lb_exp_neg_eps": 1.0 / exp_eps,
            }
        out[name] = rec
        print(f"  {name}: lam={lam}, e^(eps n)={exp_eps:.5f}, p5_err={p5_err:.1e}, q0_ret={rec['q0_retention']:.5f} (lb={rec['q0_ret_lb_exp_neg_eps']:.5f}), top_eigs={rec.get('top5_eigs', 'N/A')}")

    # Gate G1: C_5^2 (5v)
    c5_2 = [(a, (2 * a) % 5) for a in range(5)]
    analyze_classical_code("Gate G1 C_5^2 (5v)", 5, 2, c5_2)

    # Gate G1: Nonlinear keyed-flat C_5^4 (25v)
    s_key = [0, 0, 1, 0, 2]
    kf_c5_4 = [(a, (2 * a) % 5, b, (2 * b + s_key[a]) % 5) for a in range(5) for b in range(5)]
    analyze_classical_code("Gate G1 Keyed-Flat C_5^4 (25v)", 5, 4, kf_c5_4)

    # C_7^1 (3v)
    analyze_classical_code("C_7^1 (3v)", 7, 1, [(0,), (2,), (4,)])

    # C_7^2 (10v) via quick CP-SAT
    from ortools.sat.python import cp_model
    m = cp_model.CpModel()
    xv = {(a, b): m.NewBoolVar(f"x_{a}_{b}") for a in range(7) for b in range(7)}
    for a in range(7):
        for b in range(7):
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    if (da, db) > (0, 0):
                        m.Add(xv[(a, b)] + xv[((a + da) % 7, (b + db) % 7)] <= 1)
    m.Maximize(sum(xv.values()))
    sol = cp_model.CpSolver()
    assert sol.Solve(m) == cp_model.OPTIMAL
    c7_2 = [pt for pt, var in xv.items() if sol.Value(var) == 1]
    assert len(c7_2) == 10
    analyze_classical_code("C_7^2 I_10 (10v)", 7, 2, c7_2)

    return out


def main() -> None:
    r1 = test_projection_sum_inequality()
    r2 = test_lovasz_shell_projection_obstruction()
    r3 = test_cptp_channel_anatomy()
    out_path = OUT_DIR / "probe2_operator_anatomy_out.json"
    out_path.write_text(json.dumps({"part1_proj_sum": r1, "part2_lovasz_shell": r2, "part3_cptp": r3}, indent=2))
    print(f"\nSaved operator anatomy results to {out_path}")


if __name__ == "__main__":
    main()
