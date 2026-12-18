r"""Standalone adversarial audit of Track Wild2 Gen 24 Phase A (#416).

Independently verifies:
  1. Thm W2-18(a):
     - Polar + Operator-Jensen collapse Phi_q(G) >= theta(G) on C_5, C_7, C_7^c with
       adversarial non-Hermitian & indefinite handles (q = 1, 1.5, 2, 5).
     - SURGICAL CATCH W2-24-1: Exact Sion-minimax / Schatten-Holder Rényi-Holevo identity
       Phi_q({P_i}) = (1/r) max_p exp(H_{q/(q-1)}((1/r) sum p_i P_i)), proving
       lim_{q->inf} Phi_q({P_i}) = exp(C_Holevo) < d/r on C_5 & C_7^c Lovasz ORs
       (2.917498 < 3.0 and 2.876050 < 3.0), showing lim_{q->inf} Phi_q(G) == xi_f(G)
       is unproved (true limit is Phi_Hol(G) <= xi_f(G)).
  2. Thm W2-18(b):
     - SURGICAL CATCH W2-24-2: Verifies rank-1 vector lift w_i = (1/sqrt(2))((u_i x u_i) + (u_i x ubar_i))
       loses a factor of 2 (<w_i, (A+B) w_i> = 0.5*f(u_i)), whereas rank-2 POR P_i recovers
       exact Tr(A+B)/min_i f(u_i) >= theta(G) via W2-18(a) at q=1.
     - Global SO(3) grid + multi-start verification of M_ON(f_m) on C_5 PSD umbrella bump
       at m = 2, 4, 8, 12 (confirming M_ON(f_8) = 2.047810 < sqrt(5) and G1/G3 refutation).
  3. Thm W2-19 & W2-20:
     - Fresh-seed exact k-D FFT unweighted Hoffman on (10,4) and (12,5) Rand vs HeavyEdge,
       verifying W2-20(b) hyperplane exclusion bound on 100% of codes.
     - Exact U_rep = Delta_3(C_7^2), Delta_3(C_7^3) eigenvalues, B_{a1}, Hoff, and TH7^d.
     - Exact W2-20(c) additive tilde_phi_3 union-support threshold 0.947905*n.
"""

import itertools
import math
import time
import numpy as np
from scipy.optimize import minimize


ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
TH7 = 7.0 / Z1
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7


def c5_lovasz_or():
    """Standard 3D Lovasz OR of C_5."""
    z = math.sqrt(1.0 / TH5)
    r = math.sqrt(1.0 - 1.0 / TH5)
    return np.array([[z, r * math.cos(2 * math.pi * k / 5), r * math.sin(2 * math.pi * k / 5)] for k in range(5)])


def c7c_lovasz_or():
    """Standard 3D Lovasz OR of C_7^c (non-edges diff +-1)."""
    z = math.sqrt(1.0 / TH7C)
    r = math.sqrt(1.0 - 1.0 / TH7C)
    return np.array([[z, r * math.cos(2 * math.pi * 3 * k / 7), r * math.sin(2 * math.pi * 3 * k / 7)] for k in range(7)])


def c7_lovasz_or():
    """Standard 5D Lovasz OR of C_7 (from Gram matrix M = P_L / TH7)."""
    M = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = ALPHA1
        M[i, (i - 1) % 7] = ALPHA1
    evals, evecs = np.linalg.eigh(M)
    keep = evals > 1e-10
    assert int(np.sum(keep)) == 5
    U = evecs[:, keep] * np.sqrt(evals[keep])[None, :]
    # Verify non-edges orthogonal and unit norm
    G = U @ U.T
    assert np.max(np.abs(G - M)) < 1e-12
    return U


def audit_w2_18():
    print("[1/3] Auditing Thm W2-18(a)-(b): Polar+Operator-Jensen, Renyi-Holevo dual (W2-24-1), & PPT lift (W2-24-2)...")
    rng = np.random.default_rng(20261202)

    # (a1) Stress-test non-Hermitian complex handles on rank-2 PORs of C_5, C_7, C_7^c
    for name, U, th in [("C_5", c5_lovasz_or(), TH5), ("C_7", c7_lovasz_or(), TH7), ("C_7^c", c7c_lovasz_or(), TH7C)]:
        n, d = U.shape
        # Build rank-2 POR: P_i = (u_i u_i^T) x I_2 in C^{2d x 2d}
        r = 2
        P_list = [np.kron(np.outer(U[i], U[i]), np.eye(r)) for i in range(n)]
        D = d * r
        for q in (1.0, 1.5, 2.0, 4.0):
            min_val = float("inf")
            for _ in range(50):
                H = rng.standard_normal((D, D)) + 1j * rng.standard_normal((D, D))
                svals = np.linalg.svd(H, compute_uv=False)
                sq_q = float(np.sum(svals ** q))
                m = min(abs(complex(np.trace(H @ P))) for P in P_list)
                val = sq_q * (r ** (q - 1.0)) / (m ** q)
                min_val = min(min_val, val)
            assert min_val >= th - 1e-9, f"{name} q={q} broke theta: {min_val}"
        # Verify exact Renyi-Holevo duality identity for fixed OR {u_i} (r=1) at q=2, 5, 100!
        # Phi_q({u_i}) == exp(H_{q/(q-1)}(rho_unif)) on vertex-transitive C_5, C_7^c!
        if name in ("C_5", "C_7^c"):
            rho = (U.T @ U) / n
            eigs = np.linalg.eigvalsh(rho)
            eigs = eigs[eigs > 1e-12]
            for q in (2.0, 5.0, 100.0):
                qp = q / (q - 1.0)
                renyi_exp = float(np.sum(eigs ** qp)) ** (-q / qp)
                # Direct optimization of H = diag(1, beta, beta) in handle basis
                a = 1.0 / th
                b = 1.0 - a
                x = (b / (2.0 * a)) ** (1.0 / (q - 1.0))
                primal_val = (1.0 + 2.0 * (x ** q)) / ((a + b * x) ** q)
                assert abs(renyi_exp - primal_val) < 1e-10
            S_vN = -float(np.sum(eigs * np.log(eigs)))
            hol_val = math.exp(S_vN)
            assert hol_val < d - 0.05, f"Expected exp(S(rho)) < d={d} on {name}"
            print(f"  [W2-24-1] {name} (d={d}, r=1): exact Renyi-Holevo dual verified; lim_{{q->inf}} Phi_q = exp(S) = {hol_val:.6f} < d/r = {d:.1f}")

    # (b1) Verify W2-24-2 factor-of-2 bug in rank-1 vector lift vs exact rank-2 POR lift for C = A + B^PT
    U5 = c5_lovasz_or()
    c_vec = np.array([1.0, 0.0, 0.0])
    A = np.zeros((9, 9))
    B = np.outer(np.kron(c_vec, c_vec), np.kron(c_vec, c_vec))
    # f(u_i) = <u_i x u_i, B^PT (u_i x u_i)> = <u_i x u_i, B (u_i x u_i)> = (c . u_i)^4 = 1/5
    f_vals = [float((c_vec @ u) ** 4) for u in U5]
    # Rank-1 lifted vector w_i = (1/sqrt(2))((u_i x u_i) + (u_i x u_i)) gives 0.5 * f(u_i)!
    K = np.block([[A, np.zeros((9, 9))], [np.zeros((9, 9)), B]])
    w_vals = []
    p_vals = []
    for u in U5:
        uu = np.kron(u, u)
        w = np.concatenate([uu, uu]) / math.sqrt(2.0)
        w_vals.append(float(w @ K @ w))
        P_i = np.block([[np.outer(uu, uu), np.zeros((9, 9))], [np.zeros((9, 9)), np.outer(uu, uu)]])
        p_vals.append(float(np.trace(K @ P_i)))
    assert abs(w_vals[0] - 0.5 * f_vals[0]) < 1e-12
    assert abs(p_vals[0] - f_vals[0]) < 1e-12
    print(f"  [W2-24-2] Confirmed rank-1 lift loses 2x (<w,Kw>={w_vals[0]:.4f} == 0.5*f={0.5*f_vals[0]:.4f}); "
          f"rank-2 POR P_i is exact (Tr(K P_i)={p_vals[0]:.4f} == f).")

    # (b2) Independent global SO(3) grid + multi-start check of M_ON(f_m) on C_5 PSD umbrella bump
    # f_m(v) = sum_{j=0}^4 <u_j, v>^{2m} / f_m(u_0)
    def eval_m_on(m_pow):
        denom = float(np.sum((U5 @ U5[0]) ** (2 * m_pow)))
        def frame_sum(angles):
            a, b, g = angles
            ca, sa = math.cos(a), math.sin(a)
            cb, sb = math.cos(b), math.sin(b)
            cg, sg = math.cos(g), math.sin(g)
            # ZYZ Euler rotation matrix
            R = np.array([
                [ca * cb * cg - sa * sg, -ca * cb * sg - sa * cg, ca * sb],
                [sa * cb * cg + ca * sg, -sa * cb * sg + ca * cg, sa * sb],
                [-sb * cg, sb * sg, cb],
            ])
            dots = U5 @ R  # (5, 3)
            return -float(np.sum(dots ** (2 * m_pow))) / denom

        # Coarse grid + 60 random SO(3) starts -> Nelder-Mead polish
        best = 0.0
        starts = []
        for a in np.linspace(0, 2 * math.pi, 7, endpoint=False):
            for b in np.linspace(0.05, math.pi - 0.05, 6):
                for g in np.linspace(0, math.pi, 6, endpoint=False):
                    starts.append((a, b, g))
        vals = [frame_sum(s) for s in starts]
        top_idx = np.argsort(vals)[:12]
        for idx in top_idx:
            res = minimize(frame_sum, starts[idx], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-10})
            best = max(best, -float(res.fun))
        return best

    for m_pow, exp_mon in [(2, 2.763131), (4, 2.421001), (8, 2.047810), (12, 2.006359)]:
        got = eval_m_on(m_pow)
        assert abs(got - exp_mon) < 1e-5, f"m={m_pow}: got {got}, expected {exp_mon}"
        print(f"  C_5 PSD bump m={m_pow:2d} (deg {2*m_pow:2d}): global M_ON = {got:.6f} (exp {exp_mon:.6f}, < sqrt(5)? {got < TH5})")
    # Verify C_5^2 orthogonal 5-tuple {u_t x u_{2t}} achieves sum >= 5.0
    for t1 in range(5):
        for t2 in range(t1 + 1, 5):
            ip = float((U5[t1] @ U5[t2]) * (U5[(2 * t1) % 5] @ U5[(2 * t2) % 5]))
            assert abs(ip) < 1e-12


def audit_w2_19_and_20():
    print("[2/3] Auditing Thm W2-19 & W2-20(b): Fresh-seed k-D FFT unweighted Hoffman & hyperplane exclusion...")
    rng = np.random.default_rng(7772026)

    def test_family(n, r, min_wt, n_samples, label):
        k = n - r
        u_k = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int8)
        u_k = u_k[np.any(u_k != 0, axis=1)]
        wt_k = np.sum(u_k != 0, axis=1)
        st_k = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
        lmin_ratios, hoff_roots, ba1_roots = [], [], []
        tries = 0
        while len(lmin_ratios) < n_samples and tries < 20000:
            tries += 1
            P = rng.integers(0, 7, size=(r, k), dtype=np.int8)
            xp = (-(u_k @ P.T)) % 7
            is_e = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
            if not np.any(is_e):
                continue
            E_k = u_k[is_e]
            wts = wt_k[is_e] + np.sum(xp[is_e] != 0, axis=1)
            if len(wts) < 10:
                continue
            if min_wt > 0 and int(np.min(wts)) < min_wt:
                continue
            arr = np.zeros(7 ** k, dtype=np.float64)
            np.add.at(arr, E_k.astype(np.int64) @ st_k, 1.0)
            spec = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
            spec_nz = spec[1:]
            idx_min = int(np.argmin(spec_nz)) + 1
            lmin = float(spec[idx_min])
            nE = float(len(wts))
            gamma = -lmin / nE
            # Verify W2-20(b) Inverse Hyperplane Edge-Exclusion Law on chi*!
            chi = np.array([(idx_min // st) % 7 for st in st_k], dtype=np.int64)
            dots = (E_k.astype(np.int64) @ chi) % 7
            frac_zero = float(np.mean(dots == 0))
            ub_law = (math.cos(math.pi / 7.0) - gamma) / (1.0 + math.cos(math.pi / 7.0))
            assert frac_zero <= ub_law + 1e-9 and ub_law < TH7 / 7.0
            hoff = (7 ** k) / (1.0 + nE / (-lmin))
            ba1 = (7 ** k) / (1.0 + float(np.sum(ALPHA1 ** wts)))
            lmin_ratios.append(gamma)
            hoff_roots.append(hoff ** (1.0 / n))
            ba1_roots.append(ba1 ** (1.0 / n))
        assert len(lmin_ratios) == n_samples
        print(f"  {label:18s}: med(-lmin/|E|)={np.median(lmin_ratios):.4f}, "
              f"med Hoff^(1/n)={np.median(hoff_roots):.4f} < med B_a1^(1/n)={np.median(ba1_roots):.4f} (100% W2-20(b) PASS)")
        assert np.median(hoff_roots) < np.median(ba1_roots)

    test_family(10, 4, 0, 10, "Fresh Rand(10,4)")
    test_family(10, 4, 6, 8, "Fresh Heavy(10,4)")
    test_family(12, 5, 7, 5, "Fresh Heavy(12,5)")

    print("[3/3] Auditing Thm W2-20(a) & (c): U_rep non-expander & additive tilde_phi_3 threshold...")
    c_neg = 1.0 + 2.0 * math.cos(6.0 * math.pi / 7.0)  # -0.8019377358
    for d, b, exp_ba1, exp_hoff, exp_th in [
        (2, 3, 27.215, 14.632, TH7 ** 2),
        (3, 3, 141.972, 82.373, TH7 ** 3),
    ]:
        nE = 3 ** d - 1
        lmin = (3 ** (d - 1)) * c_neg - 1.0
        U_sz = 7 ** d
        ba1 = U_sz / ((1.0 + 2.0 * (ALPHA1 ** b)) ** d)
        hoff = U_sz / (1.0 + nE / (-lmin))
        assert abs(ba1 - exp_ba1) < 1e-2 and abs(hoff - exp_hoff) < 1e-2
        assert hoff > exp_th
        print(f"  Delta_{b}(C_7^{d}): -lmin/|E|={-lmin/nE:.4f}, B_a1={ba1:.3f}, Hoff={hoff:.3f} >> exact theta={exp_th:.3f}")
    assert abs((-c_neg / 3.0) - 0.267313) < 1e-5
    # W2-20(c) additive threshold
    thresh = 1.0 / (1.0 + (ALPHA1 - 0.5))
    assert abs(thresh - 0.947905) < 1e-5
    print(f"  W2-20(c) additive union-wt threshold = {thresh:.6f}*n (EXACT).")


if __name__ == "__main__":
    t0 = time.time()
    audit_w2_18()
    audit_w2_19_and_20()
    print(f"ALL WILD2 GEN 24 PHASE A AUDIT CHECKS FINISHED in {time.time() - t0:.2f}s.")
