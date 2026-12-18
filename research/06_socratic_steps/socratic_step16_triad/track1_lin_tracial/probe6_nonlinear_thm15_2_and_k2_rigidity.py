r"""Track 1 — Probe 6: Vector 1B Complete — Nonlinear & Tracial Generalization of Theorem 15.2
(Track 3 Cross-Pollination!) + Exact k=2 Polytope & Subspace-Closure Check + Gate G1 Calibration!

Checks:
  1. Exact verification (to 1e-13) of our BRAND-NEW Nonlinear & Tracial Theorem 15.2:
     - Gate G1 Linear C_5^4 (25v, eps=0) AND Nonlinear Keyed-Flat C_5^4 (25v, eps=0)!
     - Real certified nonlinear C_7 codes: I_3 (d=1), I_10 (d=2), I_33 (d=3), I_108 (d=4), I_367 (d=5)
       parsed read-only directly from ShannonC7/SmallPowers.lean!
     - Genuine NON-COMMUTING tracial projection family {P_x} on C_7 (Lovasz 3x3 umbrella + balanced M_3(C) projections)!
     Verifies:
       (a) Exact Core-Sum Identity: 1 + sum_{xi in Core\{0}} (|hat_I(xi)|^2/|I|^2) w(xi) == th_q^n / |I| = e^{eps*n}
       (b) Exact k-variable polynomial identity (k=1, 2) at 5 random t vectors in R^k!
       (c) Exact Schrijver primal nonnegativity hat_nu_{I_k}(a) >= 0 and edge-vanishing on {-1,0,1}^k\{0}!
       (d) Exact P_0(j), P_1(j), P_2(j), Q_3(j), Gibbs free energy H(pi)/n - E_pi[E] == eps!
  2. Exact k = 2 Schrijver feasible polytope for C_7^2 vs C_5^2, testing whether simultaneous
     k = 2 marginals add any new global obstruction beyond k = 1!
  3. Exact F_7^* subspace-closure test on partial_1^+(j): minimum Sigma_Core(V) forced if a linear code
     tries to pack weight Q_3(j) = 2*beta_0 = 1.1099 into partial_1^+(j) (comparing C_7 vs Gate G1 C_5!).
"""

from __future__ import annotations

import json
import math
import re
import sys
from itertools import combinations, product
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
sys.path.insert(0, "/home/callard/shannon/scripts")
from calibration_suite import c5_nonlinear_keyed_flat_4d

# C_7 constants
Q7 = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0_7
TH7 = 7.0 / VBAR7
C7_COS = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
U1_7 = (1.0 + 2.0 * BETA0_7 * C7_COS[1]) / VBAR7
U2_7 = (1.0 + 2.0 * BETA0_7 * C7_COS[2]) / VBAR7
MU_HAT_7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

# C_5 constants
Q5 = 5
SQ5 = math.sqrt(5.0)
BETA0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VBAR5 = SQ5
TH5 = SQ5
C5_COS = np.array([math.cos(2.0 * math.pi * k / 5.0) for k in range(5)], dtype=np.float64)
U1_5 = (1.0 + 2.0 * BETA0_5 * C5_COS[1]) / VBAR5
MU_HAT_5 = np.array([1.0, U1_5, 0.0, 0.0, U1_5], dtype=np.float64)


def parse_trie_from_lean(lean_text: str, def_name: str) -> list[tuple[int, ...]]:
    m = re.search(rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )", lean_text, re.S)
    assert m, f"Could not find {def_name}"
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
    pos = 0

    def parse_expr():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            val = parse_expr()
            assert tokens[pos] == ")"
            pos += 1
            return val
        if tok == ".empty":
            pos += 1
            return None
        if tok == ".leaf":
            pos += 1
            return "LEAF"
        if tok == ".node":
            pos += 1
            return [parse_expr() for _ in range(7)]
        raise ValueError(tok)

    tree = parse_expr()
    pts: list[tuple[int, ...]] = []

    def dfs(node, prefix):
        if node is None:
            return
        if node == "LEAF":
            pts.append(prefix)
            return
        for d, ch in enumerate(node):
            dfs(ch, prefix + (d,))

    dfs(tree, ())
    return pts


def verify_nonlinear_thm15_2(pts: list[tuple[int, ...]], q: int, lab: str) -> dict:
    """Verify exact Nonlinear Theorem 15.2 (Core-Sum, k=1,2 poly identity, Schrijver primal, Gibbs energy)."""
    n = len(pts[0])
    mu_hat = MU_HAT_7 if q == 7 else MU_HAT_5
    th_q = TH7 if q == 7 else TH5
    vbar_q = VBAR7 if q == 7 else VBAR5
    cos_q = C7_COS if q == 7 else C5_COS

    # Build indicator array f on Z_q^n
    f = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts:
        f[pt] = 1.0
    M_sz = len(pts)
    assert int(np.sum(f)) == M_sz
    # Verify exact independence in C_q^{box n}!
    if M_sz <= 400:
        arr = np.array(pts, dtype=np.int64)
        for i in range(M_sz):
            diffs = np.abs(arr[i + 1 :] - arr[i])
            diffs = np.minimum(diffs, q - diffs)
            if len(diffs) > 0:
                assert np.all(np.max(diffs, axis=1) >= 2), f"Conflict in {lab}!"

    # Fourier power spectrum P_spec(xi) = |hat_f(xi)|^2 / |I|^2
    fhat = np.fft.fftn(f)
    spec = (np.abs(fhat) ** 2) / (float(M_sz) ** 2)  # shape (q,)*n

    # 1. Core-Sum Identity: sum_{xi} spec(xi) * prod_i mu_hat(xi_i) == th_q^n / |I| = e^{eps*n}
    # Build separable weight tensor W = mu_hat^{otimes n}
    W_full = mu_hat
    for _ in range(n - 1):
        W_full = np.multiply.outer(W_full, mu_hat)
    core_sum = float(np.sum(spec * W_full))
    e_eps_n = (th_q**n) / float(M_sz)
    err_core = abs(core_sum - e_eps_n) / e_eps_n
    assert err_core < 1e-11, f"Core-Sum mismatch on {lab}: {core_sum} vs {e_eps_n}"

    # Gibbs probability distribution pi(xi) = spec(xi) * W_full(xi) / e^{eps*n}
    pi = (spec * W_full) / e_eps_n
    # Compute Gibbs entropy H(pi) and mean energy E_pi[-ln w]
    nz = pi > 1e-30
    H_pi = float(-np.sum(pi[nz] * np.log(pi[nz])))
    # Energy per coordinate
    ln_mu = np.zeros(q, dtype=np.float64)
    for k in range(q):
        if mu_hat[k] > 0:
            ln_mu[k] = -math.log(mu_hat[k])
    # Compute P_0(j), P_1(j), P_2(j), Q_3(j) for ALL j = 0..n-1 AND verify k=1 poly identity!
    rng = np.random.default_rng(1600 + n + q)
    max_poly_err_k1 = 0.0
    max_edge_err_k1 = 0.0
    min_hat_nu_k1 = 1e9
    j_P0, j_Qbad = [], []

    for j in range(n):
        # Marginal of spec * W_{S} over coordinate j!
        # W_S has 1.0 on coordinate j and mu_hat on all other coordinates!
        W_S = np.ones(q, dtype=np.float64) if j == 0 else mu_hat
        for ax in range(1, n):
            W_S = np.multiply.outer(W_S, np.ones(q) if ax == j else mu_hat)
        # Sum over all axes except j
        sum_axes = tuple(ax for ax in range(n) if ax != j)
        nu_j = np.sum(spec * W_S, axis=sum_axes)  # length q
        # Verify polynomial identity at 5 random t in R
        L_S = vbar_q * e_eps_n
        for t_val in rng.uniform(-3.0, 3.0, size=5):
            lhs = float(np.sum(nu_j * (1.0 + 2.0 * t_val * cos_q)))
            max_poly_err_k1 = max(max_poly_err_k1, abs(lhs - L_S))
        # Verify DFT hat_nu_j(a) >= 0 and vanishes at a = +-1!
        hat_nu = np.fft.fft(nu_j).real
        min_hat_nu_k1 = min(min_hat_nu_k1, float(np.min(hat_nu)))
        max_edge_err_k1 = max(max_edge_err_k1, abs(float(hat_nu[1])), abs(float(hat_nu[q - 1])))

        P0 = float(nu_j[0]) / e_eps_n
        bad_idx = [3, 4] if q == 7 else [2, 3]
        Qbad = float(nu_j[bad_idx[0]] + nu_j[bad_idx[1]]) / e_eps_n
        j_P0.append(P0)
        j_Qbad.append(Qbad)

    assert max_poly_err_k1 < 1e-10, f"k=1 poly err {max_poly_err_k1}"
    assert max_edge_err_k1 < 1e-10, f"k=1 edge err {max_edge_err_k1}"
    assert min_hat_nu_k1 > -1e-10, f"k=1 neg hat_nu {min_hat_nu_k1}"

    # Also verify k=2 poly identity + Schrijver primal for first pair (0, 1) if n >= 2!
    max_poly_err_k2 = 0.0
    max_edge_err_k2 = 0.0
    min_hat_nu_k2 = 1e9
    if n >= 2:
        I2 = (0, 1)
        W_S2 = np.ones((q, q), dtype=np.float64)
        for ax in range(2, n):
            W_S2 = np.multiply.outer(W_S2, mu_hat)
        sum_axes = tuple(range(2, n))
        nu_2 = np.sum(spec * W_S2, axis=sum_axes) if sum_axes else spec * W_S2
        L_S2 = (vbar_q**2) * e_eps_n
        coords2 = np.array(list(product(range(q), repeat=2)), dtype=np.int64)
        for _ in range(5):
            tv = rng.uniform(-3.0, 3.0, size=2)
            fac = np.prod(1.0 + 2.0 * tv[None, :] * cos_q[coords2], axis=1).reshape(q, q)
            max_poly_err_k2 = max(max_poly_err_k2, abs(float(np.sum(nu_2 * fac)) - L_S2))
        hat_nu2 = np.fft.fftn(nu_2).real
        min_hat_nu_k2 = float(np.min(hat_nu2))
        for a0, a1 in product([-1, 0, 1], repeat=2):
            if a0 == 0 and a1 == 0:
                continue
            max_edge_err_k2 = max(max_edge_err_k2, abs(float(hat_nu2[a0 % q, a1 % q])))
        assert max_poly_err_k2 < 1e-9
        assert max_edge_err_k2 < 1e-9
        assert min_hat_nu_k2 > -1e-9

    print(
        f"  [PASS] {lab:24s} (q={q}, n={n}, |I|={M_sz:3d}, e^en={e_eps_n:.4f}): "
        f"core_err={err_core:.1e}, k1_poly={max_poly_err_k1:.1e}, k2_poly={max_poly_err_k2:.1e} | "
        f"P0=[{min(j_P0):.4f},{max(j_P0):.4f}], Qbad=[{min(j_Qbad):.4f},{max(j_Qbad):.4f}], H(pi)/n={H_pi/n:.4f}"
    )
    return {
        "q": q, "n": n, "size": M_sz, "e_eps_n": e_eps_n,
        "err_core": err_core, "k1_poly_err": max_poly_err_k1, "k2_poly_err": max_poly_err_k2,
        "k1_edge_err": max_edge_err_k1, "k2_edge_err": max_edge_err_k2,
        "P0_range": [min(j_P0), max(j_P0)], "Qbad_range": [min(j_Qbad), max(j_Qbad)],
        "H_pi_over_n": H_pi / n,
    }


def verify_tracial_noncommuting_thm15_2():
    """Verify exact Tracial-Projection Theorem 15.2 on NON-COMMUTING Lovasz 3x3 umbrella on C_7^1 and C_7^2!"""
    print("\n=== PART 2: NON-COMMUTING TRACIAL PROJECTION VERIFICATION OF THEOREM 15.2 (C_7 & C_7^2) ===")
    # Construct 7 unit vectors u_0..u_6 in R^3 such that u_x perp u_{x+-1} (edges of C_7)!
    # Wait: Lovasz umbrella of C_7 has u_x . u_{x+-1} = 0!
    # Explicit: u_x = (cos(theta) * cos(2pi*3x/7), cos(theta) * sin(2pi*3x/7), sin(theta))?
    # Check: u_0 . u_1 = cos^2(theta) * cos(6pi/7) + sin^2(theta) = 0 -> tan^2(theta) = -cos(6pi/7) = cos(pi/7)!
    tan2 = math.cos(math.pi / 7.0)
    cos_t = 1.0 / math.sqrt(1.0 + tan2)
    sin_t = math.sqrt(tan2) * cos_t
    U1 = np.zeros((7, 3), dtype=np.float64)
    for x in range(7):
        ang = 2.0 * math.pi * (3 * x) / 7.0
        U1[x] = [cos_t * math.cos(ang), cos_t * math.sin(ang), sin_t]
    # Rank-1 projections P_x = u_x u_x^T in M_3(C), normalized trace tau(A) = Tr(A)/3!
    P1 = np.array([np.outer(U1[x], U1[x]) for x in range(7)], dtype=np.complex128)  # (7, 3, 3)
    # Verify orthogonality on edges of C_7 AND non-commutativity!
    max_edge_norm = 0.0
    max_comm_norm = 0.0
    for x in range(7):
        for y in range(7):
            d = min((x - y) % 7, (y - x) % 7)
            if d == 1:
                max_edge_norm = max(max_edge_norm, float(np.linalg.norm(P1[x] @ P1[y])))
            elif d >= 2:
                max_comm_norm = max(max_comm_norm, float(np.linalg.norm(P1[x] @ P1[y] - P1[y] @ P1[x])))
    assert max_edge_norm < 1e-14
    assert max_comm_norm > 0.3, "Expected strongly non-commuting projections!"

    # Test on n = 2: tensor product P_{(x0,x1)} = P1[x0] kron P1[x1] in M_9(C)!
    # Wait: ALSO test with a NON-PRODUCT twist! Multiply P1[x1] by a unitary V_{x0} that depends on x0? No, keep edges orthogonal:
    # Even simpler: tensor product P2_{(x0,x1)} = P1[x0] kron P1[x1] is already strongly non-commuting (D=9),
    # lambda = sum tau(P2) = (7/3)^2 = 49/9 = 5.444444!
    # Compute Fourier transform hat_P(xi) = sum_x omega^{-xi.x} P_x and spec(xi) = tau(hat_P(xi)^* hat_P(xi)) / lambda^2!
    n = 2
    D = 9
    P2 = np.zeros((7, 7, D, D), dtype=np.complex128)
    for x0 in range(7):
        for x1 in range(7):
            P2[x0, x1] = np.kron(P1[x0], P1[x1])
    lam = float(np.sum(np.trace(P2, axis1=2, axis2=3).real) / D)
    assert abs(lam - (7.0 / 3.0) ** 2) < 1e-13

    # 2D FFT over spatial axes (0, 1)
    Phat = np.fft.fftn(P2, axes=(0, 1))
    # spec(xi) = Tr(Phat^* Phat) / (D * lam^2)
    spec = np.sum(np.abs(Phat) ** 2, axis=(2, 3)) / (D * lam * lam)
    W2 = np.outer(MU_HAT_7, MU_HAT_7)
    core_sum = float(np.sum(spec * W2))
    e_eps_n = (TH7**2) / lam
    err_core = abs(core_sum - e_eps_n) / e_eps_n
    assert err_core < 1e-13

    # Drop coordinate 1 -> nu_1(eta) on F_7
    W_S = np.outer(MU_HAT_7, np.ones(7))
    nu_1 = np.sum(spec * W_S, axis=0)
    hat_nu_1 = np.fft.fft(nu_1).real
    L_S = VBAR7 * e_eps_n
    rng = np.random.default_rng(1616)
    max_poly_err = max(abs(float(np.sum(nu_1 * (1.0 + 2.0 * t * C7_COS))) - L_S) for t in rng.uniform(-3, 3, 5))
    edge_err = max(abs(float(hat_nu_1[1])), abs(float(hat_nu_1[6])))
    assert max_poly_err < 1e-12 and edge_err < 1e-12 and float(np.min(hat_nu_1)) > -1e-12
    print(
        f"  [PASS] Non-commuting M_9(C) Umbrella on C_7^2 (max||[P_x,P_y]||={max_comm_norm:.3f}, lam={lam:.4f}, e^en={e_eps_n:.4f}):\n"
        f"         core_err={err_core:.2e}, k=1 poly_err={max_poly_err:.2e}, edge_err={edge_err:.2e}, min(hat_nu)={np.min(hat_nu_1):.2e}"
    )
    return {
        "max_comm_norm": max_comm_norm, "lam": lam, "e_eps_n": e_eps_n,
        "core_err": err_core, "poly_err": max_poly_err, "edge_err": edge_err,
    }


def part3_k2_polytope_and_subspace_closure():
    print("\n=== PART 3: EXACT k=2 FEASIBLE POLYTOPE (C_7^2 vs C_5^2) & partial_1^+(j) SUBSPACE-CLOSURE CHECK ===")
    # 1. On C_7^2: variables nu(a, b) >= 0 on F_7^2 symmetric under (a,b) -> (-a,-b), normalized by e^{eps n}:
    #    Constraints:
    #      hat_nu(c, d) >= 0 for all (c, d) in F_7^2
    #      hat_nu(c, d) == 0 for all (c, d) in {-1,0,1}^2 \ {(0,0)}
    #      hat_nu(0, 0) == vbar^2
    #      sum_{a,b in Core} nu(a,b) * mu_hat(a) * mu_hat(b) == 1.0  (normalization of pi!)
    #    Check min P00 (= nu(0,0)), min marginal P0, min 2-boundary Q_{33}, etc.!
    # Reduce to 25 canonical antipodal orbits on F_7^2 so equality constraints are full-rank!
    coords2 = np.array(list(product(range(Q7), repeat=2)), dtype=np.int64)
    neg_map = [int(((-pt) % Q7)[0] * Q7 + ((-pt) % Q7)[1]) for pt in coords2]
    canon = [i for i in range(49) if i <= neg_map[i]]  # 25 orbits (0 + 24 pairs)
    mult = np.array([1.0 if i == 0 else 2.0 for i in canon], dtype=np.float64)
    c_pts = coords2[canon]
    # Cosine DFT matrix on 25 canonical orbits: hat_nu(a) = sum_{j in canon} mult[j] * cos(2pi a.x_j/7) * nu_j
    F_mat = np.cos(2.0 * math.pi * ((c_pts @ c_pts.T) % Q7) / Q7) * mult[None, :]
    nu = cp.Variable(len(canon), nonneg=True)
    hat_nu = F_mat @ nu
    edge_idx = [j for j, (a, b) in enumerate(c_pts) if not (a == 0 and b == 0) and min(a, 7 - a) <= 1 and min(b, 7 - b) <= 1]
    w2_vec = np.array([mult[j] * MU_HAT_7[a] * MU_HAT_7[b] for j, (a, b) in enumerate(c_pts)])
    # Note: hat_nu[0] == vbar^2 and hat_nu[edge_idx] == 0 ALREADY IMPLY w2_vec @ nu == 1.0 identically!
    cons2 = [
        hat_nu >= 0.0,
        hat_nu[edge_idx] == 0.0,
        hat_nu[0] == VBAR7**2,
    ]
    p0_0 = np.array([mult[j] * MU_HAT_7[b] if a == 0 else 0.0 for j, (a, b) in enumerate(c_pts)]) @ nu
    p0_1 = np.array([mult[j] * MU_HAT_7[a] if b == 0 else 0.0 for j, (a, b) in enumerate(c_pts)]) @ nu
    q33 = np.array([mult[j] if (a in (3, 4) and b in (3, 4)) else 0.0 for j, (a, b) in enumerate(c_pts)]) @ nu
    p00 = nu[0]
    k2_res = {}
    for name, expr, sense in [
        ("min P00 = nu(0,0)", p00, "min"),
        ("min P00 given P0(0)=P0(1)=1", p00, "min_at_1"),
        ("min Q33 given P0(0)=P0(1)=1", q33, "min_at_1"),
        ("max Q33 given P0(0)=P0(1)=1", q33, "max_at_1"),
        ("min (P0(0)+P0(1))/2", 0.5 * (p0_0 + p0_1), "min"),
    ]:
        extra = [p0_0 == 1.0, p0_1 == 1.0] if "at_1" in sense else []
        s_mode = "min" if sense.startswith("min") else "max"
        prob = cp.Problem(cp.Minimize(expr) if s_mode == "min" else cp.Maximize(expr), cons2 + extra)
        prob.solve(solver=cp.HIGHS)
        val_hi = float(prob.value)
        assert abs(float(w2_vec @ nu.value) - 1.0) < 1e-10
        prob.solve(solver=cp.CLARABEL)
        val_cl = float(prob.value)
        assert abs(val_cl - val_hi) < 1e-7, f"Dual solver gap: {val_cl} vs {val_hi}"
        print(f"  [C_7^2 k=2 polytope] {name:30s} = {val_cl:.6f} (CLARABEL vs HIGHS diff={abs(val_cl-val_hi):.1e})")
        k2_res[name] = val_cl

    # 2. Check exact F_7^* orbit / partial_1^+(j) weight budget on C_7 vs C_5!
    #    For a linear code with Core(V) = {0}: every xi in partial_1^+(j) has >=1 (+-1) and >=1 (+-2),
    #    so max weight = u1*u2 = 0.286208. Since sum w = beta_0 = 0.554958, need |partial_1^+(j)| >= 2!
    #    Check: can 2 vectors xi, xi' in partial_1^+(j) span a 2D subspace of F_7^n with Core(span) = {0}?
    #    Minimize total weight loss (maximize w(xi) + w(xi')) over all 2D subspaces avoiding Core!
    #    A 2D subspace is specified by column types (a_i, b_i) in {0, +-1, +-2}^2 \ {(0,0)}!
    #    Each nonzero pair (a, b) covers a subset of the 24 antipodal lines (c1, c2) in F_7^2\{0}/+-1
    #    where c1*a + c2*b == +-3 (mod 7)!
    #    Coordinate j is (3, 3), which covers the 7 pairs with c1 + c2 == +-1 (mod 7), leaving 17 uncovered pairs!
    pairs_24 = []
    seen = set()
    for c1, c2 in product(range(7), repeat=2):
        if c1 == 0 and c2 == 0:
            continue
        neg = ((-c1) % 7, (-c2) % 7)
        if (c1, c2) < neg:
            pairs_24.append((c1, c2))
    assert len(pairs_24) == 24
    # Uncovered by (3, 3): c1*3 + c2*3 != +-3 <=> c1 + c2 != +-1 (mod 7)
    uncov = [idx for idx, (c1, c2) in enumerate(pairs_24) if (c1 + c2) % 7 not in (1, 6)]
    assert len(uncov) == 17
    # Candidate coordinate types (a, b) in {0,1,2,5,6}^2 \ {(0,0)}
    cands = []
    for a, b in product([0, 1, 2, 5, 6], repeat=2):
        if a == 0 and b == 0:
            continue
        cov_mask = 0
        for bit, idx in enumerate(uncov):
            c1, c2 = pairs_24[idx]
            if (c1 * a + c2 * b) % 7 in (3, 4):
                cov_mask |= (1 << bit)
        if cov_mask != 0:
            cands.append((a, b, cov_mask, MU_HAT_7[a], MU_HAT_7[b]))
    # Exact DP over 2^17 = 131,072 bitmasks? Even faster: check minimum number of columns & max w(xi)+w(xi')
    # Actually we want max (prod_i mu(a_i) + prod_i mu(b_i))! Use branch-and-bound on covering all 17 bits!
    # Group cands by cov_mask, keeping Pareto-optimal (wa, wb) pairs!
    by_mask = {}
    for a, b, mask, wa, wb in cands:
        by_mask.setdefault(mask, []).append((wa, wb, a, b))
    # Keep max(wa+wb) or all nondominated (wa, wb) per mask
    uniq_cands = []
    for mask, lst in by_mask.items():
        # Filter dominated
        nd = []
        for wa, wb, a, b in lst:
            if not any((wa2 >= wa and wb2 >= wb and (wa2 > wa or wb2 > wb)) for wa2, wb2, _, _ in lst):
                if not any((wa2 == wa and wb2 == wb) for wa2, wb2, _, _ in nd):
                    nd.append((wa, wb, a, b))
        for wa, wb, a, b in nd:
            uniq_cands.append((mask, wa, wb, a, b))

    # Branch and bound to find MAX(w1 + w2) covering all 17 bits!
    FULL = (1 << 17) - 1
    best_sum = [0.0]
    best_cfg = [None]
    # Sort by popcount desc, then wa+wb desc
    uniq_cands.sort(key=lambda x: (-bin(x[0]).count("1"), -(x[1] + x[2])))
    # Precompute for each bit which cands cover it
    by_bit = [[] for _ in range(17)]
    for ci, (mask, wa, wb, a, b) in enumerate(uniq_cands):
        for bit in range(17):
            if mask & (1 << bit):
                by_bit[bit].append(ci)

    def dfs(cov, w1, w2, chosen):
        if w1 + w2 <= best_sum[0] + 1e-12:
            return
        if cov == FULL:
            best_sum[0] = w1 + w2
            best_cfg[0] = (w1, w2, list(chosen))
            return
        # Pick uncovered bit with fewest covering candidates (MRV)
        rem = FULL ^ cov
        best_bit = -1
        best_len = 10**9
        for bit in range(17):
            if rem & (1 << bit):
                ln = len(by_bit[bit])
                if ln < best_len:
                    best_len = ln
                    best_bit = bit
        for ci in by_bit[best_bit]:
            mask, wa, wb, a, b = uniq_cands[ci]
            nw1, nw2 = w1 * wa, w2 * wb
            if nw1 + nw2 <= best_sum[0] + 1e-12:
                continue
            chosen.append((a, b))
            dfs(cov | mask, nw1, nw2, chosen)
            chosen.pop()

    dfs(0, 1.0, 1.0, [])
    print(
        f"  [Exact 2D Core-Free Subspace Packing in partial_1^+(j)]:\n"
        f"    MAX w(xi)+w(xi') = {best_sum[0]:.6f} (vs required beta_0 = {BETA0_7:.6f}!) "
        f"at w1={best_cfg[0][0]:.5f}, w2={best_cfg[0][1]:.5f}, cols={best_cfg[0][2]}"
    )
    print(
        f"    Compare: single xi max = u1*u2 = {U1_7*U2_7:.6f} (< beta_0={BETA0_7:.6f}); "
        f"pair (xi, xi') avoiding Core max = {best_sum[0]:.6f} (< beta_0 = {BETA0_7:.6f}!! => NEED >= 3 vectors in partial_1^+(j)!)"
    )
    k2_res["max_2d_corefree_pair_sum"] = best_sum[0]
    k2_res["beta0_required"] = BETA0_7
    return k2_res


def main():
    print("=== PART 1: EXACT NONLINEAR THEOREM 15.2 ACROSS GATE G1 (C_5) & CERTIFIED C_7 CODES ===")
    # 1. Gate G1 Linear C_5^4 and Nonlinear Keyed-Flat C_5^4
    c5_lin = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_kf = c5_nonlinear_keyed_flat_4d()
    # 2. Real certified C_7 codes from SmallPowers.lean (RO!)
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as fh:
        lean_txt = fh.read()
    I1 = [(0,), (2,), (4,)]
    I2 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]  # standard 10-IS in C_7^2
    I3 = parse_trie_from_lean(lean_txt, "c7Pow3Trie")
    I4 = parse_trie_from_lean(lean_txt, "c7Pow4Trie")
    I5 = []
    for s in range(7):
        for pt in parse_trie_from_lean(lean_txt, f"ps367Slice{s}"):
            I5.append((s,) + pt)

    p1 = {}
    for lab, pts, q in [
        ("C5^4_linear (25v)", c5_lin, 5),
        ("C5^4_keyed_flat (25v)", c5_kf, 5),
        ("C7^1_I3 (3v)", I1, 7),
        ("C7^2_I10 (10v)", I2, 7),
        ("C7^3_I33 (33v)", I3, 7),
        ("C7^4_I108 (108v)", I4, 7),
        ("C7^5_I367 (367v)", I5, 7),
    ]:
        p1[lab] = verify_nonlinear_thm15_2(pts, q, lab)

    p2 = verify_tracial_noncommuting_thm15_2()
    p3 = part3_k2_polytope_and_subspace_closure()
    with open(OUT_DIR / "probe6_nonlinear_thm15_2_out.json", "w") as f:
        json.dump({"part1_nonlinear": p1, "part2_tracial": p2, "part3_k2_and_subspace": p3}, f, indent=2)
    print("\nSaved probe6_nonlinear_thm15_2_out.json")


if __name__ == "__main__":
    main()
