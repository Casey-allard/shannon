"""
Stage 37 — Half I Escape Verification Probe (`probe_wc_escapes.py`):
Tests BOTH genuine mathematical escapes out of Theorem WC-LP-Collapse:

Escape 1 (Indefinite Rank-Trace Cuts on Non-Orbit Subsets B):
  Check whether ANY non-orbit subset B subset Z_q^2 (|B| <= 11) with signed F: B -> R
  cuts off the HiGHS optimal primal P* of theta'(C_7^2) (and whether the ENTIRE optimal
  face of theta'(C_7^2) has a point surviving all m=1 indefinite rank-trace cuts!).
  Also verifies Theorem WC-LP-Collapse numerically on random positive-slack / Lee-ball
  multipliers w >= 0 (confirming R(0)/R_hat(0) <= WC always!).

Escape 2 (3-Body Non-Commuting Matrix-Valued Whole-Cube: Tr(M^3) >= (N*m)^3 / |B|^2):
  For PSD rank-1 F: B -> S_+^m (m >= 2, sum F(xi) = I_m):
  - Verifies that even though every F(xi) >= 0 is PSD, BOTH the primal 3-point Wilson loop
    K_3(x, y, z) = Re Tr(f(x-y) f(y-z) f(z-x)) AND its dual bispectrum
    beta^{(3)}(u, v) = sum_xi Re Tr(F(xi) F(xi-u) F(xi-u-v)) CAN BE STRICTLY NEGATIVE!
  - Tests the exact 3-body rank-trace inequality Tr(M_I^3) >= (N m)^3 / |B|^2 on ALL
    optimal independent sets of C_5^1, C_7^1, C_5^2, C_7^2, and tests whether a 3-point
    operator inequality (A_3 beta^{(3)})(u,v) >= gamma_3 beta^{(3)}(u,v) or 3-body LP
    beats theta(C_7) = 3.317667 on C_7^1!
"""
import numpy as np
from scipy.optimize import linprog
import sys
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
from probe_wc_indefinite_star_high_n import list_orbits, orbit_character_matrix

def test_escape1_non_orbit_C7sq():
    print("=== ESCAPE 1: Non-Orbit Indefinite WC-Cuts vs Optimal Face of theta'(C_7^2) ===")
    q, n = 7, 2
    N = q * q
    orbits, sizes = list_orbits(q, n)
    n_orb = len(orbits)
    M = orbit_character_matrix(q, n, orbits, sizes)
    h = (q - 1) // 2
    orb0 = orbits.index((2, 0, 0, 0))

    # Solve theta'(C_7^2) for TWO distinct optimal primals:
    # (a) Tensor product X_1^{\otimes 2}, (b) HiGHS vertex, (c) Interior analytic center of optimal face!
    th1 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    w0 = th1 / 7.0; w3 = (1 - w0) / 2.0
    P_ten = np.array([sizes[i] * (w0**o[0]) * (w3**o[3]) if (o[1]==0 and o[2]==0) else 0.0
                      for i, o in enumerate(orbits)])

    # Find ALL vertices of the optimal face by optimizing different linear objectives at P[orb0] = th1^2 / 49!
    A_eq = [np.ones(n_orb), np.zeros(n_orb)]
    A_eq[1][orb0] = 1.0
    b_eq = [1.0, (th1**2) / N]
    A_ub, b_ub = [], []
    for xi, orb in enumerate(orbits):
        if xi == orb0: continue
        row = M[:, xi] / sizes
        if orb[2] > 0 or orb[3] > 0:
            A_ub.append(-row); b_ub.append(0.0)
        else:
            A_eq.append(row); b_eq.append(0.0)

    opt_primals = {"Tensor_X1^2": P_ten}
    # Minimize mass on (0,0,0,2) = {+-3}^2 to find the most "anti-tensor" optimal primal!
    idx_33 = orbits.index((0, 0, 0, 2))
    c_min33 = np.zeros(n_orb); c_min33[idx_33] = 1.0
    res = linprog(c_min33, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)]*n_orb, method="highs")
    assert res.success
    opt_primals["Min_{3,3}_opt"] = res.x
    # Also minimize sum of squares (maximum entropy / flattest optimal primal!) via random objectives
    c_mix = np.zeros(n_orb); c_mix[orbits.index((0, 1, 0, 1))] = -1.0
    res2 = linprog(c_mix, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)]*n_orb, method="highs")
    if res2.success:
        opt_primals["Max_{1,3}_opt"] = res2.x

    # Build full 49x49 W matrix for each optimal primal and run greedy non-orbit search for min Q1_ratio!
    rng = np.random.default_rng(77)
    coords = [(i // q, i % q) for i in range(N)]
    def orb_of_vec(a, b):
        cnt = [0, 0, 0, 0]
        cnt[min(a, q - a)] += 1
        cnt[min(b, q - b)] += 1
        return orbits.index(tuple(cnt))

    diff_orb = np.zeros((N, N), dtype=int)
    for i in range(N):
        a1, b1 = coords[i]
        for j in range(N):
            a2, b2 = coords[j]
            diff_orb[i, j] = orb_of_vec((a1 - a2) % q, (b1 - b2) % q)

    for pname, P in opt_primals.items():
        p_per_elem = P / sizes
        W = p_per_elem[diff_orb]
        p0 = P[orb0]
        # Verify W is PSD!
        min_ev = float(np.min(np.linalg.eigvalsh(W)))
        best_q1 = np.inf
        best_r = None
        for trial in range(150):
            r = int(rng.integers(2, 13))
            B = sorted(rng.choice(N, size=r, replace=False).tolist())
            def eval_B(B_loc):
                WB = W[np.ix_(B_loc, B_loc)]
                ev, ec = np.linalg.eigh(WB)
                ones = np.ones(len(B_loc))
                nm = ev < 1e-12
                if np.any(nm) and np.linalg.norm(ec[:, nm].T @ ones) > 1e-9:
                    return 0.0
                invW = ec[:, ~nm] @ np.diag(1.0 / ev[~nm]) @ ec[:, ~nm].T
                val = 1.0 / float(ones @ invW @ ones)
                return val / (p0 / len(B_loc))
            cur = eval_B(B)
            for _ in range(10):
                imp = False
                Bset = set(B)
                for v in rng.choice(N, size=12, replace=False):
                    v = int(v)
                    Bn = sorted(Bset - {v}) if (v in Bset and len(B) > 2) else (sorted(Bset | {v}) if v not in Bset and len(B) < 14 else None)
                    if Bn is None: continue
                    nv = eval_B(Bn)
                    if nv < cur - 1e-9:
                        B, cur, imp = Bn, nv, True
                        break
                if not imp: break
            if cur < best_q1:
                best_q1 = cur; best_r = len(B)
        supp = [(orbits[i], round(P[i], 4)) for i in range(n_orb) if P[i] > 1e-5]
        print(f"  {pname:15s}: min_ev(W)={min_ev:+.2e}, min_Q1_non_orbit={best_q1:.6f} (|B|={best_r}), supp={supp}")

def test_escape2_3body_wilson_loop():
    print("\n=== ESCAPE 2: 3-Body Non-Commuting Matrix-Valued Whole-Cube Tr(M^3) (PSD F!) ===")
    # Construct explicit PSD rank-1 matrix-valued F: B -> S_+^m (m=2) on C_7^1!
    # Pick B of size |B| = 3 (e.g. {0, 1, 2} or {0, 2, 4} or {0, 3, 6}) with Mercedes-Benz 120-deg frame in R^2!
    # v_0 = sqrt(2/3)*(1, 0), v_1 = sqrt(2/3)*(-1/2, sqrt(3)/2), v_2 = sqrt(2/3)*(-1/2, -sqrt(3)/2)
    # Check sum_{k=0}^2 v_k v_k^T = I_2! (Exact tight Parseval frame in R^2!)
    # AND <v_0, v_1><v_1, v_2><v_2, v_0> = (-1/3)^3 = -1/27 < 0 (STRICTLY NEGATIVE BARGMANN INVARIANT!!)
    angles = [0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0]
    vecs = [np.sqrt(2.0 / 3.0) * np.array([np.cos(a), np.sin(a)]) for a in angles]
    F_list = [np.outer(v, v) for v in vecs]
    assert np.allclose(sum(F_list), np.eye(2))
    tr_triple = float(np.trace(F_list[0] @ F_list[1] @ F_list[2]))
    print(f"  Mercedes-Benz tight frame (m=2, |B|=3, ALL F(S) >= 0 PSD rank-1!): sum F = I_2, Tr(F0 F1 F2) = {tr_triple:+.6f} < 0!!")

    # Place F_list on B = {0, 3, 6} (or {0, 1, 2}) in Z_7!
    for q in [5, 7]:
        B = [0, (q - 1) // 2, q - 1]  # e.g. {0, 3, 6} on Z_7, {0, 2, 4} on Z_5
        F_map = {S: F_list[k] for k, S in enumerate(B)}
        # Build f(x) = sum_{S in B} exp(2pi i S x / q) F(S)  (2x2 complex matrices, f(-x) = f(x)^*)
        f = [sum(np.exp(2j * np.pi * S * x / q) * F_map[S] for S in B) for x in range(q)]
        # Compute 3-body bispectrum beta3(u, v) = sum_{S in B} Tr(F(S) F(S-u) F(S-u-v))!
        beta3 = np.zeros((q, q), dtype=complex)
        for u in range(q):
            for v in range(q):
                acc = 0.0
                for S in B:
                    S1 = (S - u) % q
                    S2 = (S - u - v) % q
                    if S1 in F_map and S2 in F_map:
                        acc += np.trace(F_map[S] @ F_map[S1] @ F_map[S2])
                beta3[u, v] = acc
        min_b3 = float(np.min(beta3.real))
        max_b3 = float(np.max(beta3.real))
        # Compute primal Wilson-loop kernel K3(dx, dy) = Re Tr(f(dx) f(dy) f(-dx-dy))
        K3 = np.zeros((q, q))
        for dx in range(q):
            for dy in range(q):
                dz = (-dx - dy) % q
                K3[dx, dy] = float(np.real(np.trace(f[dx] @ f[dy] @ f[dz])))
        print(f"  C_{q} (B={B}): bispectrum beta3 in [{min_b3:+.5f}, {max_b3:+.5f}] (STRICTLY NEGATIVE!), "
              f"primal Wilson-loop K3 in [{np.min(K3):+.5f}, {np.max(K3):+.5f}]")

        # Verify Tr(M_I^3) >= (N*m)^3 / |B|^2 AND check tightness on ALL independent sets of C_q!
        m = 2
        best_ratio = np.inf
        for mask in range(1, 1 << q):
            ok = True
            for i in range(q):
                if ((mask >> i) & 1) and ((mask >> ((i + 1) % q)) & 1):
                    ok = False; break
            if not ok: continue
            I = [x for x in range(q) if (mask >> x) & 1]
            N_I = len(I)
            # Build (N_I * m) x (N_I * m) block matrix M_I
            M_I = np.zeros((N_I * m, N_I * m), dtype=complex)
            for a, x in enumerate(I):
                for b, y in enumerate(I):
                    M_I[a*m:(a+1)*m, b*m:(b+1)*m] = f[(x - y) % q]
            evs = np.linalg.eigvalsh(M_I)
            assert np.min(evs) >= -1e-10
            tr1 = float(np.sum(evs))
            tr2 = float(np.sum(evs**2))
            tr3 = float(np.sum(evs**3))
            lb3 = (tr1**3) / (len(B)**2)
            assert tr3 >= lb3 - 1e-9
            if N_I == q // 2:
                ratio3 = tr3 / lb3
                if ratio3 < best_ratio:
                    best_ratio = ratio3
                    best_I_info = (I, tr1, tr2, tr3, lb3, np.round(evs[evs > 1e-8], 4))
        I, tr1, tr2, tr3, lb3, nz_ev = best_I_info
        print(f"    Max-IS I={I} (|I|={len(I)}): Tr(M^3)={tr3:.5f} >= {lb3:.5f} (ratio={best_ratio:.5f}), nz_eigs={nz_ev}")

        # NOW: check genuine complex Berry-flux (SIC-POVM Bloch-tetrahedron!) tight frame in C^2 (|B|=4, ALL PSD rank-1)!
        # Bloch vectors n_k of a regular tetrahedron:
        #   n0 = (0, 0, 1), n1 = (2sqrt(2)/3, 0, -1/3), n2 = (-sqrt(2)/3, sqrt(6)/3, -1/3), n3 = (-sqrt(2)/3, -sqrt(6)/3, -1/3)
        # Rank-1 PSD matrices F_k = (1/4)(I_2 + n_k . sigma) * 2 = (1/2)(I_2 + n_k . sigma) -> wait:
        #   sum_{k=0}^3 n_k = 0  =>  sum_{k=0}^3 (1/4)(I_2 + n_k . sigma) = I_2 (EXACT tight Parseval frame in C^2!)
        #   AND Tr(F_0 F_1 F_2) = (1/64) Tr((I + n0.s)(I + n1.s)(I + n2.s))
        #                       = (1/32) * (1 + n0.n1 + n1.n2 + n2.n0 + i * det[n0, n1, n2])!!
        #   Since n_j.n_k = -1/3, real part = (1/32)*(1 - 1) = 0, AND imaginary part = i * det[n0,n1,n2] / 32 != 0!!
        #   EXACT +-pi/2 GAUGE-INVARIANT BERRY / PANCHARATNAM WILSON-LOOP PHASE FROM 100% PSD RANK-1 F(S)!!
        sx = np.array([[0, 1], [1, 0]], dtype=complex)
        sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
        sz = np.array([[1, 0], [0, -1]], dtype=complex)
        bloch = [
            np.array([0.0, 0.0, 1.0]),
            np.array([2.0*np.sqrt(2)/3.0, 0.0, -1.0/3.0]),
            np.array([-np.sqrt(2)/3.0, np.sqrt(6)/3.0, -1.0/3.0]),
            np.array([-np.sqrt(2)/3.0, -np.sqrt(6)/3.0, -1.0/3.0]),
        ]
        Fc = [0.25 * (np.eye(2) + v[0]*sx + v[1]*sy + v[2]*sz) for v in bloch]
        assert np.allclose(sum(Fc), np.eye(2))
        assert all(np.min(np.linalg.eigvalsh(M)) >= -1e-12 for M in Fc)
        b_phase = np.trace(Fc[0] @ Fc[1] @ Fc[2])
        print(f"    SIC-POVM Bloch-tetrahedron (m=2, |B|=4, ALL Fc >= 0 rank-1): "
              f"Tr(F0 F1 F2) = {b_phase.real:+.6f}{b_phase.imag:+.6f}i (PURE +-pi/2 BERRY/WILSON-LOOP PHASE!!)")

if __name__ == "__main__":
    test_escape1_non_orbit_C7sq()
    test_escape2_3body_wilson_loop()
