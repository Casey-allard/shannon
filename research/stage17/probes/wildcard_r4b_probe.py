import math
import cmath
import itertools
import time
import numpy as np
from scipy.optimize import linprog

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T_VALS = [2.0 * math.cos((2 * r - 1) * math.pi / 7.0) for r in (1, 2, 3)]
U_VALS = [1.0 / t for t in T_VALS]


def part1_symmetric_dopt_c73():
    print("=== PART (i): EXHAUSTIVE AUDIT OF ALL 27 MIXED GALOIS & ALL 6^3 CHIRAL-CUBIC IDENTITIES ON SYMMETRIC D_opt(C_7^3) ===")
    d = 3
    shape = (7, 7, 7)
    N = 343
    M = THETA_C7 ** 3
    t1 = T_VALS[0]
    w1_lov = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
    W_lov = np.multiply.outer(np.multiply.outer(w1_lov, w1_lov), w1_lov)

    w_r = []
    for ur in U_VALS:
        v = np.array([1.0 + 2.0 * ur * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
        w_r.append(v / (1.0 + 2.0 * ur))

    # Build the 10 symmetry orbits of Z_3(C_7^3)
    orbits = {}
    for idx in np.ndindex(shape):
        if W_lov[idx] > 1e-12:
            continue
        key = tuple(sorted(min(c, 7 - c) for c in idx))
        orbits.setdefault(key, []).append(idx)
    orb_keys = sorted(orbits.keys())
    n_orb = len(orb_keys)
    print(f"  10 symmetry orbits in Z_3(C_7^3): {[(k, len(orbits[k])) for k in orb_keys]}")

    # 4 Level-1 shift constraints: h=0,1,2,3
    shifts_h = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
    A_sym = np.zeros((4, n_orb))
    b_sym = np.array([N / M - 1.0, -1.0, -1.0, -1.0])
    for si, ev in enumerate(shifts_h):
        for oi, key in enumerate(orb_keys):
            A_sym[si, oi] = sum(math.cos(2.0 * math.pi * sum(ev[j] * xi[j] for j in range(3)) / 7.0)
                                for xi in orbits[key])

    # NOTE: On Z_3, the 4 shift rows h=0,1,2,3 have exact rank 3 because L^(1) annihilates all of Z_3!
    # So exact extreme vertices of symmetric D_opt(C_7^3) have 3 basic variables (C(10,3)=120 bases)!
    A3 = A_sym[:3]
    b3 = b_sym[:3]
    vertices = []
    for basis in itertools.combinations(range(n_orb), 3):
        B = A3[:, basis]
        if abs(np.linalg.det(B)) < 1e-10:
            continue
        x_b = np.linalg.solve(B, b3)
        if np.all(x_b >= -1e-10) and np.all(x_b <= 1.0 + 1e-10):
            vec = np.zeros(n_orb)
            for bi, val in zip(basis, x_b):
                vec[bi] = max(0.0, float(val))
            # Verify 4th row automatically satisfied to 1e-12!
            assert abs(float(A_sym[3] @ vec) - b_sym[3]) < 1e-10
            if not any(np.linalg.norm(vec - u) < 1e-7 for u in vertices):
                vertices.append(vec)
    print(f"  EXACT extreme vertices of symmetric D_opt(C_7^3) (rank=3, 10 orbits): {len(vertices)}")

    # Also test vertices with P((0,0,3)) == 0 specifically!
    idx_003 = orb_keys.index((0, 0, 3))
    verts_no003 = [v for v in vertices if v[idx_003] < 1e-9]
    print(f"  Extreme vertices with P((0,0,3)) == 0: {len(verts_no003)}")

    # All 10 unique sorted channel triples (r0 <= r1 <= r2 in {0,1,2}) — since P is coord-symmetric!
    chan_triples = sorted(set(tuple(sorted(c)) for c in itertools.product(range(3), repeat=3)))
    print(f"  Unique symmetric Galois channel triples ({len(chan_triples)}): {[(a+1,b+1,c+1) for a,b,c in chan_triples]}")

    # Precompute channel multipliers & Deltas
    chan_data = []
    for r0, r1, r2 in chan_triples:
        Wr = np.multiply.outer(np.multiply.outer(w_r[r0], w_r[r1]), w_r[r2])
        Dr = (7.0 ** 3) / ((1.0 + 2.0 * U_VALS[r0]) * (1.0 + 2.0 * U_VALS[r1]) * (1.0 + 2.0 * U_VALS[r2]) * M) - 1.0
        chan_data.append(((r0 + 1, r1 + 1, r2 + 1), np.abs(Wr), abs(Dr)))

    def eval_all_27(vec):
        P = np.zeros(shape)
        P[0, 0, 0] = 1.0
        for oi, key in enumerate(orb_keys):
            for xi in orbits[key]:
                P[xi] = vec[oi]
        a_abs = np.sqrt(np.maximum(P, 0.0))
        active = (a_abs > 1e-7)
        best = (999.0, None, None)
        per_chan = {}
        for cname, Wabs, Dabs in chan_data:
            if Dabs < 1e-8:
                continue
            br = Wabs * a_abs
            br[0, 0, 0] = 0.0
            cub = np.fft.ifftn(np.fft.fftn(br) * np.fft.fftn(a_abs)).real
            ratios = cub[active] / (Dabs * a_abs[active])
            mr = float(np.min(ratios))
            w_idx = tuple(int(x) for x in np.argwhere(active)[int(np.argmin(ratios))])
            per_chan[cname] = (mr, w_idx)
            if mr < best[0]:
                best = (mr, cname, w_idx)
        return best, per_chan

    # Evaluate ALL exact extreme vertices under ALL 10 symmetric Galois channels!
    surv_27 = []
    for vi, vec in enumerate(vertices):
        best, per_c = eval_all_27(vec)
        nz = [(orb_keys[i], round(vec[i], 4)) for i in range(n_orb) if vec[i] > 1e-7]
        if best[0] >= 0.99999:
            surv_27.append((vi, best, nz, vec, per_c))
        print(f"    V{vi:02d}: min_all27={best[0]:.5f}@{best[1]} xi={best[2]} | supp={nz}")
    print(f"  => Vertices surviving ALL 27 unsigned Galois channels (>= 1.0): {len(surv_27)}/{len(vertices)}")

    # NOW TEST ALL MIXED CHIRAL-GALOIS CUBIC MASTER IDENTITIES (Thm 4.1 + Thm R3.3) PHASE-FREE ON EVERY SURVIVING VERTEX!
    # For any angle tuple th = (th0, th1, th2) with th_j in {+pi/7, -pi/7, +3pi/7, -3pi/7, +5pi/7, -5pi/7}:
    # Exact identity for S = 1_I:
    #   (1/7^{2d}) sum_{a+b+c=0, a,b,c != 0} m_th(a) m_th(b) m_th(c) S_hat(a) S_hat(b) S_hat(c)
    #   = M * prod_j (1 + e^{3 i th_j}) - (3 M^2 / 7^d) * prod_j ((1 + e^{i th_j})(1 + e^{2 i th_j})) ... wait:
    # Let's use the EXACT general formula from Mind 2 Sec 1.1 with z_j = e^{i th_j}:
    #   sum_{a+b+c=0, !=0} m_th(a) m_th(b) m_th(c) a(a) a(b) a(c)
    #   = (7^{2d}/M^2) * prod_j (1 + z_j^3) - 3 * (7^d / M) * prod_j (1 + z_j)(1 + z_j^2) ... WAIT!
    # CHECK THE 1-ZERO TERM CAREFULLY!
    # sum_{x} (D_th S)^3 = sum_x D_{3th} S = M * prod_j (1 + z_j^3).
    # In Fourier: (1/7^{2d}) sum_{a+b+c=0} m(a) m(b) m(c) S_hat(a) S_hat(b) S_hat(c)
    #   = (1/7^{2d}) [ m(0)^3 M^3 + 3 m(0) M * sum_{b != 0} m(b) m(-b) |S_hat(b)|^2 + sum_{a+b+c=0, !=0} ... ]
    # Notice: (1/7^d) sum_b m(b) m(-b) |S_hat(b)|^2 = sum_x (D_th S)(x)^2 = sum_x (D_{2th} S)(x) = M * prod_j (1 + z_j^2)!!
    # YES!! Because (D_th S)^2 = D_{2th} S holds FOR ALL z_j = e^{i th_j}!!
    # So: sum_{b != 0} m(b) m(-b) |S_hat(b)|^2 = 7^d M * prod_j (1 + z_j^2) - m(0)^2 M^2!
    # Plugging back in (divide by M^3 / 7^{2d}, or keep unnormalized in a = S_hat/M):
    #   (1/7^{2d}) sum_{a+b+c=0, !=0} m(a) m(b) m(c) a(a) a(b) a(c)
    #   = (1/M^2) prod_j (1 + z_j^3) - (3 / (7^d M)) prod_j ((1 + z_j)(1 + z_j^2)) + (2 / 7^{2d}) prod_j (1 + z_j)^3 !!
    # WAIT A SECOND! CHECK THAT EXACT FORMULA ON C_7^3 REAL M=33 WITNESS FIRST (sanity err < 1e-13)!
    angles_1d = [s * m * math.pi / 7.0 for m in (1, 3, 5) for s in (+1, -1)]
    # Precompute 1D m_th(k) = 1 + e^{i(th + 2pi k/7)}
    m1_list = [np.array([1.0 + cmath.exp(1j * (th + 2.0 * math.pi * k / 7.0)) for k in range(7)]) for th in angles_1d]

    # Sanity check on C_7^2 (M=10) first!
    S2 = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    arr2 = np.zeros((7, 7))
    for x in S2: arr2[x] = 1.0
    a2 = np.fft.fftn(arr2) / 10.0
    max_id_err = 0.0
    for i0 in range(6):
        for i1 in range(6):
            th0, th1 = angles_1d[i0], angles_1d[i1]
            z0, z1 = cmath.exp(1j * th0), cmath.exp(1j * th1)
            M2 = np.multiply.outer(m1_list[i0], m1_list[i1])
            ma = M2 * a2
            ma[0, 0] = 0.0
            # sum_{a+b+c=0, !=0} ma(a) ma(b) ma(c) = 7^d * sum_x (ifft(ma))^3?
            # Wait: ifft(ma)(x) = (1/7^d) sum_k ma(k) e^{2pi i k x/7}, so sum_x (ifft(ma))^3 = (1/7^{2d}) sum_{a+b+c=0} ma(a)ma(b)ma(c)!
            lhs = complex(np.sum(np.fft.ifftn(ma) ** 3))
            rhs = ((1 + z0**3) * (1 + z1**3)) / (10.0 ** 2) \
                  - 3.0 * ((1 + z0) * (1 + z0**2) * (1 + z1) * (1 + z1**2)) / (49.0 * 10.0) \
                  + 2.0 * (((1 + z0) ** 3) * ((1 + z1) ** 3)) / (49.0 ** 2)
            max_id_err = max(max_id_err, abs(lhs - rhs))
    print(f"\n  Sanity check of ALL 36 mixed chiral-cubic identities on C_7^2 (M=10): max_err = {max_id_err:.2e}")

    # Now test ALL 6^3 = 216 (actually unique sorted up to sign-perm, let's test all 56 sorted triples of the 6 angles!)
    # Wait: for symmetric P, sign permutations of coords are identical, so only sorted triples (i0 <= i1 <= i2) matter (56 triples)!
    ang_triples = list(itertools.combinations_with_replacement(range(6), 3))
    print(f"  Testing ALL {len(ang_triples)} mixed chiral-Galois cubic identities (phase-free UB/|RHS|) on surviving vertices + centroid:")

    def eval_chiral_56(vec, M_val):
        P = np.zeros(shape)
        P[0, 0, 0] = 1.0
        for oi, key in enumerate(orb_keys):
            for xi in orbits[key]:
                P[xi] = vec[oi]
        a_abs = np.sqrt(np.maximum(P, 0.0))
        best = (999.0, None)
        for i0, i1, i2 in ang_triples:
            th0, th1, th2 = angles_1d[i0], angles_1d[i1], angles_1d[i2]
            zs = [cmath.exp(1j * t) for t in (th0, th1, th2)]
            rhs = np.prod([1 + z**3 for z in zs]) / (M_val ** 2) \
                  - 3.0 * np.prod([(1 + z) * (1 + z**2) for z in zs]) / ((7.0 ** 3) * M_val) \
                  + 2.0 * np.prod([(1 + z) ** 3 for z in zs]) / ((7.0 ** 6))
            rhs_abs = abs(rhs)
            if rhs_abs < 1e-12:
                continue
            M3 = np.multiply.outer(np.multiply.outer(np.abs(m1_list[i0]), np.abs(m1_list[i1])), np.abs(m1_list[i2]))
            ma = M3 * a_abs
            ma[0, 0, 0] = 0.0
            # Phase-free upper bound on |sum_{a+b+c=0, !=0} m(a)m(b)m(c) a(a)a(b)a(c)| / 7^{2d}:
            # = sum_x (ifft(ma))^3! Since ma >= 0 and symmetric? Wait: |m_th(k)| is NOT symmetric (k vs -k)!
            # CAREFUL! For asymmetric ma >= 0, (1/7^{2d}) sum_{a+b+c=0} ma(a) ma(b) ma(c) = Re(sum_x (ifft(ma))^3) ONLY?
            # Check! sum_x ( (1/N) sum_a ma(a) w^{ax} )^3 = (1/N^3) sum_{a,b,c} ma(a)ma(b)ma(c) sum_x w^{(a+b+c)x}
            # = (1/N^2) sum_{a+b+c=0} ma(a) ma(b) ma(c) — EXACT REAL POSITIVE EVEN WHEN ma IS ASYMMETRIC!!
            ub = float(np.real(np.sum(np.fft.ifftn(ma) ** 3)))
            rat = ub / rhs_abs
            if rat < best[0]:
                labels = ["+1", "-1", "+3", "-3", "+5", "-5"]
                best = (rat, (labels[i0], labels[i1], labels[i2]))
        return best

    # Test on ALL vertices + centroid + dense convex combinations of surviving vertices!
    for vi, best27, nz, vec, per_c in surv_27:
        b_ch = eval_chiral_56(vec, M)
        print(f"    SURVIVING V{vi:02d} (min_all27={best27[0]:.5f}): BEST 56-chiral UB/|RHS| = {b_ch[0]:.5f} at angles {b_ch[1]} | supp={nz}")
    # Also test ALL extreme vertices under 56-chiral!
    max_surv_combined = 0.0
    worst_v = None
    for vi, vec in enumerate(vertices):
        b27, _ = eval_all_27(vec)
        bch = eval_chiral_56(vec, M)
        comb = min(b27[0], bch[0])
        if comb > max_surv_combined:
            max_surv_combined = comb
            worst_v = (vi, b27, bch)
    print(f"  => ACROSS ALL {len(vertices)} EXTREME VERTICES: max min(all27, all56_chiral) = {max_surv_combined:.5f} at V{worst_v[0]:02d} (27={worst_v[1][0]:.5f}@{worst_v[1][1]}, ch56={worst_v[2][0]:.5f}@{worst_v[2][1]})")

    # Test 500 random interior convex combinations of surviving vertices (and all vertices) to be 100% sure no interior point survives!
    rng = np.random.default_rng(777)
    max_int = 0.0
    best_int = None
    # Focus heavily on mixtures of the P((0,0,3))==0 face!
    V_mat = np.array(verts_no003)
    for trial in range(250):
        w = rng.dirichlet(np.ones(len(verts_no003)))
        vec = w @ V_mat
        b27, _ = eval_all_27(vec)
        bch = eval_chiral_56(vec, M)
        comb = min(b27[0], bch[0])
        if comb > max_int:
            max_int = comb
            best_int = (b27, bch, [(orb_keys[i], round(float(vec[i]), 4)) for i in range(n_orb) if vec[i] > 1e-4])
    print(f"  => ACROSS 250 RANDOM POINTS ON P((0,0,3))=0 FACE: max min(all27, all56_chiral) = {max_int:.5f}")
    print(f"     worst interior point: 27={best_int[0][0]:.5f}@{best_int[0][1]}, ch56={best_int[1][0]:.5f}@{best_int[1][1]}")
    print(f"     weights: {best_int[2]}")


def part2_stage18_lb_specs():
    print("\n=== PART (ii): STAGE 18 EXACT MULTI-HOLE & IMPERFECT-POCKET LB THRESHOLDS ===")
    w26 = 3.258840066218353
    print(f"  Wave26 benchmark = {w26:.10f} (w26^4={w26**4:.4f}, w26^5={w26**5:.4f}, w26^6={w26**6:.4f})")
    # 1. Exact fractional clique cover / imperfection ratio of H_40 = C_7^2 \ N[(0,0)]!
    verts2 = list(itertools.product(range(7), repeat=2))
    H40 = [v for v in verts2 if not (v == (0, 0) or all((v[k] % 7) in (0, 1, 6) for k in range(2)))]
    # All maximal cliques of H40 are subsets of 2x2 boxes z + {0,1}^2 intersected with H40
    H_pos = {v: i for i, v in enumerate(H40)}
    cliques = []
    for z1 in range(7):
        for z2 in range(7):
            c = [H_pos[((z1 + d1) % 7, (z2 + d2) % 7)] for d1 in (0, 1) for d2 in (0, 1)
                 if ((z1 + d1) % 7, (z2 + d2) % 7) in H_pos]
            if c:
                cliques.append(c)
    A_ub = np.zeros((40, len(cliques)))
    for ci, cl in enumerate(cliques):
        for v in cl:
            A_ub[v, ci] = -1.0
    res = linprog(np.ones(len(cliques)), A_ub=A_ub, b_ub=-np.ones(40), bounds=(0, None), method='highs')
    chi_f_H40 = float(res.fun)
    print(f"  H_40 = C_7^2 \\ N[(0,0)]: |V|=40, alpha=9, exact chi_bar_f(H_40)={chi_f_H40:.6f}, ratio chi_bar_f/alpha = {chi_f_H40/9.0:.6f} (vs Wave26 floor 1.086280!)")

    # 2. Exact Stage 18 threshold table for dominating-fiber & multi-hole residual trellises!
    print("  Exact Stage 18 Hole-Punching / Imperfect-Pocket Thresholds:")
    for d, m, k, alpha_d, alpha_m, bench_name, bench in [
        (4, 1, 1, 108, 3, "108^(1/4)=3.22371", 108**0.25),
        (4, 1, 2, 108, 3, "108^(1/4)=3.22371", 108**0.25),
        (4, 2, 1, 108, 10, "108^(1/4)=3.22371", 108**0.25),
        (5, 1, 1, 367, 3, "367^(1/5)=3.25787", 367**0.2),
        (5, 1, 3, 367, 3, "Wave26=3.25884", w26),
        (5, 2, 1, 367, 10, "Wave26=3.25884", w26),
        (5, 3, 1, 367, 33, "Wave26=3.25884", w26),
        (6, 1, 1, 1109, 3, "Wave26=3.25884", w26),
        (6, 1, 20, 1109, 3, "Wave26=3.25884", w26),
        (6, 1, 345, 1109, 3, "Wave26=3.25884", w26),
    ]:
        # Need k / bench^{d-m} + N / bench^d > 1 => N > bench^d - k * bench^m
        req_N = math.floor(bench**d - k * (bench**m)) + 1
        # Resulting rho if N == req_N
        coeffs = [0.0] * (d + 1)
        coeffs[0] = 1.0
        coeffs[m] = -float(k)
        coeffs[d] = -float(req_N)
        roots = np.roots(coeffs)
        rho = max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)
        tot_equiv = req_N + k * alpha_m
        print(f"    (d={d}, hole={d-m}, m={m}, k={k:3d}): need N >= {req_N:4d} (equiv {tot_equiv:4d} vs alpha_{d}={alpha_d}) => rho={rho:.7f} > {bench_name}")


if __name__ == "__main__":
    part1_symmetric_dopt_c73()
    part2_stage18_lb_specs()
    print(f"\nDone in {time.time()-t0:.2f}s")
