import math
import cmath
import itertools
from collections import defaultdict, deque
import numpy as np


def c_adj(n, u, v):
    if u == v:
        return False
    for a, b in zip(u, v):
        diff = (a - b) % n
        if diff > 1 and diff < n - 1:
            return False
    return True


def is_indep(n, S):
    S = list(S)
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if c_adj(n, S[i], S[j]):
                return False
    return True


def build_c7_2_10():
    return [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]


def build_c7_3_33():
    import random
    verts = list(itertools.product(range(7), repeat=3))
    N = len(verts)
    adj = [set() for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if c_adj(7, verts[i], verts[j]):
                adj[i].add(j)
                adj[j].add(i)
    rng = random.Random(42)
    for trial in range(200):
        order = list(range(N))
        rng.shuffle(order)
        S = set()
        blocked = [0] * N
        for v in order:
            if blocked[v] == 0:
                S.add(v)
                for u in adj[v]:
                    blocked[u] += 1
        for step in range(4000):
            if len(S) >= 33:
                return [verts[i] for i in sorted(S)]
            cands = [v for v in range(N) if v not in S and blocked[v] == 1]
            if not cands:
                break
            v = rng.choice(cands)
            u = next(x for x in adj[v] if x in S)
            S.remove(u)
            for w in adj[u]:
                blocked[w] -= 1
            S.add(v)
            for w in adj[v]:
                blocked[w] += 1
            free = [w for w in adj[u] if w not in S and blocked[w] == 0]
            rng.shuffle(free)
            for w in free:
                if blocked[w] == 0:
                    S.add(w)
                    for z in adj[w]:
                        blocked[z] += 1
    raise RuntimeError("no 33")


def compute_betti_f2(simplices_by_dim):
    max_dim = max(simplices_by_dim.keys())
    f_vec = [len(simplices_by_dim[k]) for k in range(max_dim + 1)]
    ranks = {}
    for k in range(1, max_dim + 1):
        cols = sorted(simplices_by_dim[k])
        rows = sorted(simplices_by_dim[k - 1])
        row_idx = {r: i for i, r in enumerate(rows)}
        basis = {}
        rk = 0
        for simp in cols:
            vec = 0
            for pos in range(k + 1):
                face = simp[:pos] + simp[pos + 1:]
                vec ^= (1 << row_idx[face])
            while vec:
                pivot = vec.bit_length() - 1
                if pivot in basis:
                    vec ^= basis[pivot]
                else:
                    basis[pivot] = vec
                    rk += 1
                    break
        ranks[k] = rk
    betti = []
    for k in range(max_dim + 1):
        ker_dim = f_vec[k] - (ranks.get(k, 0) if k >= 1 else 0)
        im_dim = ranks.get(k + 1, 0)
        betti.append(ker_dim - im_dim)
    return f_vec, betti


def probe_A_cech_lovasz_radius():
    print("=== PROBE A: WC1 PERSISTENT HOMOLOGY K_2(S) -> K_3(S) & LOVASZ-RADIUS r* VOLUME ===")
    S2 = build_c7_2_10()
    S3 = build_c7_3_33()

    for name, S, d, n in [("C_5^2 I_5", [(t, (2*t)%5) for t in range(5)], 2, 5),
                          ("C_7^2 M=10", S2, 2, 7),
                          ("C_7^3 M=33", S3, 3, 7)]:
        all_pts = list(itertools.product(range(n), repeat=d))
        # Build K_2(S): simplices in z + {0, 1, 2}^d
        max_s2 = set()
        for z in all_pts:
            box = tuple(idx for idx, s in enumerate(S) if all(((s[j] - z[j]) % n) <= 2 for j in range(d)))
            if box:
                max_s2.add(box)
        s2_by_dim = defaultdict(set)
        for ms in max_s2:
            for k in range(1, len(ms) + 1):
                for comb in itertools.combinations(ms, k):
                    s2_by_dim[k - 1].add(comb)
        f2, b2 = compute_betti_f2(s2_by_dim)

        # Lovasz-radius r_* = 1/2 + u_1 volume decomposition!
        u1 = 1.0 / (2.0 * math.cos(math.pi / n))
        r_star = 0.5 + u1
        # Exact 1D overlap function kappa(delta) = max(0, 2*r_star - dist)
        def ov1(delta):
            dist = min(delta % n, (-delta) % n)
            return max(0.0, 2.0 * r_star - dist)

        # Pairwise Bonferroni-2 overlap sum: sum_{i<j} prod_k ov1(S[i][k] - S[j][k])
        pair_ov = 0.0
        kiss_edges = 0
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                v = 1.0
                for k in range(d):
                    v *= ov1(S[i][k] - S[j][k])
                if v > 0:
                    pair_ov += v
                    kiss_edges += 1

        # Exact covered volume of U_{r_*} via pixel decomposition on each Q_x = x + [-0.5, 0.5]^d!
        # Inside Q_x, each neighbor s in N_S(x) covers a box I_1 x ... x I_d where:
        #   if s_j == x_j: [0, 1]
        #   if s_j == x_j - 1: [0, u1]
        #   if s_j == x_j + 1: [1 - u1, 1]
        # Wait: only 3 critical intervals along each axis: [0, 1-u1], [1-u1, u1], [u1, 1] (lengths 1-u1, 2u1-1, 1-u1)!
        # EXACT 3^d subdivision per pixel (ZERO sampling error!)!
        seg_lens = [1.0 - u1, 2.0 * u1 - 1.0, 1.0 - u1]
        S_set = set(S)
        total_cov = 0.0
        total_psi = 0.0
        total_ov = 0.0
        total_uncov = 0.0
        for x in all_pts:
            # Find neighbors in N_S(x)
            nbrs = []
            for delta in itertools.product([-1, 0, 1], repeat=d):
                y = tuple((x[j] + delta[j]) % n for j in range(d))
                if y in S_set:
                    nbrs.append(delta)
            # Check each of the 3^d sub-boxes inside Q_x
            # sub-box index c_j in {0, 1, 2}:
            # delta_j == 0 covers {0, 1, 2}; delta_j == -1 covers {0, 1}; delta_j == +1 covers {1, 2}
            for cell in itertools.product((0, 1, 2), repeat=d):
                vol = 1.0
                for c in cell:
                    vol *= seg_lens[c]
                cnt = 0
                for delta in nbrs:
                    ok = True
                    for j in range(d):
                        if delta[j] == -1 and cell[j] == 2:
                            ok = False
                            break
                        if delta[j] == 1 and cell[j] == 0:
                            ok = False
                            break
                    if ok:
                        cnt += 1
                total_psi += cnt * vol
                if cnt >= 1:
                    total_cov += vol
                    total_ov += (cnt - 1) * vol
                else:
                    total_uncov += vol

        V_cnt = n ** d - (2 ** d) * len(S)
        disj_void_lb = V_cnt * ((2.0 - 2.0 * u1) ** d)
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        lov_defect = 1.0 - len(S) / (theta_n ** d)
        print(f"{name}:")
        print(f"  K_2(S) f-vec={f2}, F_2-Betti={b2}  (compare K_3(S) = T^{d}!)")
        print(f"  Exact r*={r_star:.6f}: total_psi/(n^d)={total_psi/n**d:.6f} (M/theta^d={len(S)/theta_n**d:.6f})")
        print(f"  Uncov/n^d={total_uncov/n**d:.6f}, DisjVoidLB/n^d={disj_void_lb/n**d:.6f} (ratio={disj_void_lb/total_uncov:.4f})")
        print(f"  ExactOv/n^d={total_ov/n**d:.6f}, Bonf2_PairOv/n^d={pair_ov/n**d:.6f} (kiss_edges={kiss_edges})")
        print(f"  Exact (Uncov - Ov)/n^d={(total_uncov - total_ov)/n**d:.6f} == 1 - M/theta^d = {lov_defect:.6f}")
        print(f"  Bonf2 LB (DisjVoidLB - PairOv)/n^d = {(disj_void_lb - pair_ov)/n**d:+.6f}")


def probe_B_witten_odd_even():
    print("\n=== PROBE B: ODD vs EVEN CYCLE REAL-ROOTEDNESS & PT-SYMMETRIC SPECTRUM OF T_{C_5^2}(lambda) ===")
    # Build C_5^2 slice transfer matrix T(lambda) (1411 states -> compress by Z_5^2 x D_4? No, only 29 orbits? Actually 1411 is tiny!)
    # Even simpler: compute exact Z(C_7 x C_n; lambda) for n=3,4,5,6,7 (C_7 has only 29 IS! Takes 0.01s!)
    def slice_transfer_roots(base_n, cycle_len):
        # Base graph = C_{base_n} (1D cycle, small!), product with C_{cycle_len}
        adj = [0] * base_n
        for i in range(base_n):
            adj[i] |= (1 << ((i + 1) % base_n)) | (1 << ((i - 1) % base_n))
        all_is = []
        for mask in range(1 << base_n):
            if all(not ((mask >> i) & 1 and (mask & adj[i])) for i in range(base_n)):
                all_is.append(mask)
        cn = []
        pop = []
        for mask in all_is:
            c = mask
            for i in range(base_n):
                if (mask >> i) & 1:
                    c |= adj[i]
            cn.append(c)
            pop.append(bin(mask).count("1"))
        K = len(all_is)
        # Exact polynomial DP for Tr(T(lam)^cycle_len)
        total = defaultdict(int)
        compat = [[j for j in range(K) if (all_is[j] & cn[i]) == 0] for i in range(K)]
        for s0 in range(K):
            dp = {s0: {pop[s0]: 1}}
            for _ in range(cycle_len - 1):
                ndp = defaultdict(lambda: defaultdict(int))
                for s, poly in dp.items():
                    for nxt in compat[s]:
                        w = pop[nxt]
                        tgt = ndp[nxt]
                        for deg, cnt in poly.items():
                            tgt[deg + w] += cnt
                dp = ndp
            for s, poly in dp.items():
                if s0 in compat[s]:
                    for deg, cnt in poly.items():
                        total[deg] += cnt
        maxd = max(total.keys())
        coeffs = [total[k] for k in range(maxd + 1)]
        roots = np.roots(coeffs[::-1])
        real_cnt = int(np.sum(np.abs(roots.imag) < 1e-6))
        # Check Newton log-concavity i_k^2 >= ((k+1)/k) * ((d-k+1)/(d-k)) * i_{k-1} * i_{k+1}
        newton_fails = []
        for k in range(1, maxd):
            lhs = coeffs[k] * coeffs[k] * k * (maxd - k)
            rhs = coeffs[k - 1] * coeffs[k + 1] * (k + 1) * (maxd - k + 1)
            if lhs < rhs:
                newton_fails.append(k)
        cpx = [r for r in roots if abs(r.imag) >= 1e-6]
        return maxd, real_cnt, coeffs[-3:], newton_fails, cpx[:2]

    print("1D Base C_7 x C_m (m=3..8):")
    for m in range(3, 9):
        deg, rc, tail, nf, cpx = slice_transfer_roots(7, m)
        print(f"  C_7 x C_{m}: alpha={deg}, real={rc}/{deg}, tail={tail}, newton_fails={nf}, sample_cpx={[complex(round(z.real,2),round(z.imag,2)) for z in cpx]}")
    print("1D Base C_5 x C_m (m=3..8):")
    for m in range(3, 9):
        deg, rc, tail, nf, cpx = slice_transfer_roots(5, m)
        print(f"  C_5 x C_{m}: alpha={deg}, real={rc}/{deg}, tail={tail}, newton_fails={nf}, sample_cpx={[complex(round(z.real,2),round(z.imag,2)) for z in cpx]}")


def probe_C_multipair_residual_trellis():
    print("\n=== PROBE C: MULTI-PAIR RESIDUAL-GRAPH PRIMITIVE TRELLIS (ESCAPING SINGLE-PAIR IMPOSSIBILITY!) ===")
    # Test d=2, k=1: S_0 subset C_7^2, H = C_7^2 \ N[S_0], exact alpha(H x C_7)!
    # We compute exact alpha(H x C_7) via fast branch-and-bound / slice DP on C_7 slices!
    # Wait: for a given S_0 in C_7^2, let allowed_mask be the 49-bit mask of H = C_7^2 \ N[S_0]!
    # Then H x C_7 is a 7-cycle of slices in H!
    # Even better: check ALL size M_0 = 1, 2, 3 subsets S_0 of C_7^2 (up to symmetry!)
    verts2 = list(itertools.product(range(7), repeat=2))
    N2 = 49
    adj2 = [0] * N2
    for i in range(N2):
        for j in range(N2):
            if i != j and c_adj(7, verts2[i], verts2[j]):
                adj2[i] |= (1 << j)
    cn2 = [(1 << i) | adj2[i] for i in range(N2)]

    # First check: in our exact 33-point IS of C_7^3 (and across 50 random 33-sets!), what is the MINIMUM
    # number of points inside N[s_0] x C_7, and what is the EXACT alpha((C_7^2 \ N[(0,0)]) x C_7)?
    # For S_0 = {(0,0)}: H has 40 vertices! Find alpha(H x C_7) via fast 1-2 swap + exact upper bound!
    # Actually, let's check BOTH exact CP-SAT (if ortools available) OR fast exact solver!
    try:
        from ortools.sat.python import cp_model
        has_cpsat = True
    except ImportError:
        has_cpsat = False
    print(f"  OR-Tools CP-SAT available: {has_cpsat}")

    def exact_alpha_H_x_C7(H_verts):
        """Compute exact alpha(H x C_7) using CP-SAT (takes <0.2s for |H|<=40!)."""
        model = cp_model.CpModel()
        # Variables x[v_idx, t] for v_idx in range(len(H)), t in range(7)
        m = len(H_verts)
        x = [[model.NewBoolVar(f"x_{i}_{t}") for t in range(7)] for i in range(m)]
        # Cliques: for each z in Z_7^2, each t in Z_7, sum over v in H \cap (z+{0,1}^2), dt in {0,1} <= 1
        H_pos = {v: i for i, v in enumerate(H_verts)}
        for z1 in range(7):
            for z2 in range(7):
                box_vs = []
                for d1 in (0, 1):
                    for d2 in (0, 1):
                        v = ((z1 + d1) % 7, (z2 + d2) % 7)
                        if v in H_pos:
                            box_vs.append(H_pos[v])
                if not box_vs:
                    continue
                for t in range(7):
                    t2 = (t + 1) % 7
                    lits = [x[i][t] for i in box_vs] + [x[i][t2] for i in box_vs]
                    if len(lits) > 1:
                        model.Add(sum(lits) <= 1)
        model.Maximize(sum(x[i][t] for i in range(m) for t in range(7)))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 10.0
        solver.parameters.num_search_workers = 4
        status = solver.Solve(model)
        return int(round(solver.ObjectiveValue())), solver.StatusName(status)

    if has_cpsat:
        # Test M_0 = 1: S_0 = {(0,0)}
        for name, S0 in [
            ("M0=1 {(0,0)}", [(0, 0)]),
            ("M0=2 {(0,0),(0,2)}", [(0, 0), (0, 2)]),
            ("M0=2 {(0,0),(2,2)}", [(0, 0), (2, 2)]),
            ("M0=2 {(0,0),(2,1)}", [(0, 0), (2, 1)]),
            ("M0=2 {(0,0),(3,3)}", [(0, 0), (3, 3)]),
            ("M0=3 {(0,0),(0,2),(0,4)}", [(0, 0), (0, 2), (0, 4)]),
            ("M0=3 {(0,0),(2,1),(4,2)}", [(0, 0), (2, 1), (4, 2)]),
            ("M0=4 {(0,0),(0,2),(2,4),(4,0)}", [(0, 0), (0, 2), (2, 4), (4, 0)]),
            ("M0=5 half-opt", build_c7_2_10()[:5]),
        ]:
            assert is_indep(7, S0)
            blocked = 0
            for v in S0:
                blocked |= cn2[verts2.index(v)]
            H_verts = [verts2[i] for i in range(N2) if not ((blocked >> i) & 1)]
            N_val, st = exact_alpha_H_x_C7(H_verts)
            # Solve M0/lam^2 + N_val/lam^3 = 1 => lam^3 - M0*lam - N_val = 0
            M0 = len(S0)
            roots = np.roots([1.0, 0.0, -float(M0), -float(N_val)])
            lam = max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)
            print(f"  {name:32s}: |H|={len(H_verts):2d}, alpha(H x C_7)={N_val:2d} ({st}), PRIMITIVE rho={lam:.6f} (vs sqrt10=3.162278, 33^(1/3)=3.207534)")

        # ALSO TEST MULTI-PAIR OVERLAPPING PORT TRELLIS ON C_7^2 (NO SINGLE-ROOT BOTTLENECK!)
        # Wait: test d=3, k=1 (S_0 in C_7^3 -> H x C_7 inside C_7^4!) for M0=1: S_0={(0,0,0)}!
        # Wait: |H| = 343 - 27 = 316, 316*7 = 2212 bool vars — let's check if 5s CP-SAT finds a good bound!
        # Even better: check if a 2-step overlap on C_7^2 (states = subsets/pairs) beats 3.2075!


def probe_D_wc2_glsce_fusion():
    print("\n=== PROBE D: WC2 (CHIRAL m=3) x G-LSCE CROSS-POLLINATION IDENTITY ===")
    # Check exact relation between chiral operator D_{pi/7} and G-LSCE!
    # For any S = 1_I in C_7^d:
    # Let u_sigma = D_{sigma*pi/7} S, with |u_sigma|^2 = B_d S (independent of sigma!), u_sigma^3 = D_{3*sigma*pi/7} S!
    # Look at Mind 2's G-LSCE: (L^{(r)} S)(x) * S(x) = S(x), where L^{(r)} = prod_j (I + u_r A_{C_7})!
    # Wait: FACTOR (I + u_r A_{C_7}) = (I + u_r T + u_r T^{-1}) in terms of chiral shift operators!
    # Notice: for u_1 = 1/(2 cos(pi/7)):
    #   I + u_1 (T + T^{-1}) = u_1 T^{-1} (T^2 + (2 cos(pi/7)) T + I) = u_1 T^{-1} (T + e^{i*pi/7} I)(T + e^{-i*pi/7} I)!!
    # OH!! MY!! GOD!! CHECK THAT FACTORIZATION RIGHT NOW!!
    #   (I + e^{i*pi/7} T)(I + e^{-i*pi/7} T^{-1}) = I + e^{i*pi/7} T + e^{-i*pi/7} T^{-1} + I = 2 I + ... (not quite)
    #   (I + e^{i*pi/7} T)(I + e^{-i*pi/7} T) = I + 2 cos(pi/7) T + T^2 = 2 cos(pi/7) T (I + u_1 (T + T^{-1}))!!
    for r, ang in [(1, math.pi/7), (2, 3*math.pi/7), (3, 5*math.pi/7)]:
        u_r = 1.0 / (2.0 * math.cos(ang))
        # Verify Fourier symbol: (1 + e^{i(ang + 2pi k/7)})(1 + e^{i(-ang + 2pi k/7)}) vs 2 cos(ang) e^{2pi i k/7} (1 + 2 u_r cos(2pi k/7))
        errs = []
        for k in range(7):
            lhs = (1.0 + cmath.exp(1j * (ang + 2*math.pi*k/7))) * (1.0 + cmath.exp(1j * (-ang + 2*math.pi*k/7)))
            rhs = 2.0 * math.cos(ang) * cmath.exp(1j * 2*math.pi*k/7) * (1.0 + 2.0 * u_r * math.cos(2*math.pi*k/7))
            errs.append(abs(lhs - rhs))
        print(f"  Channel r={r} (angle={r}*pi/7, u_r={u_r:+.6f}): EXACT FACTORIZATION err = {max(errs):.2e}")


if __name__ == "__main__":
    probe_A_cech_lovasz_radius()
    probe_B_witten_odd_even()
    probe_C_multipair_residual_trellis()
    probe_D_wc2_glsce_fusion()
