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


def verify_trellis_sync(n, num_states, edges, root=0):
    M = np.zeros((num_states, num_states), dtype=np.float64)
    out_edges = defaultdict(list)
    for u, v, sym in edges:
        M[u, v] += 1.0
        out_edges[u].append((v, sym))

    start = (root, root, False)
    vis = {start}
    dq = deque([start])
    bad = False
    while dq:
        p, q, div = dq.popleft()
        for p2, s1 in out_edges[p]:
            for q2, s2 in out_edges[q]:
                diff = (s1 - s2) % n
                if diff == 0 or diff == 1 or diff == n - 1:
                    is_same = (p == q and p2 == q2 and s1 == s2)
                    ndiv = div or (not is_same)
                    if p2 == root and q2 == root and ndiv:
                        bad = True
                        break
                    nxt = (p2, q2, ndiv)
                    if nxt not in vis:
                        vis.add(nxt)
                        dq.append(nxt)
            if bad:
                break
        if bad:
            break
    eigs = np.linalg.eigvals(M)
    rho = float(np.max(np.abs(eigs)))
    return (not bad), rho


def probe_B2_c5sq_times_Cm():
    print("=== PROBE B2: EXACT TEST OF CRYSTALLINE-SPIKE PREDICTION ON C_5^2 x C_m (m=3,4,5,6,7,8) ===")
    # Use 6-prime CRT exact integer trace of T_{C_5^2}(z)^m!
    # Wait: even simpler! In Python, big-int polynomial matrices or 4 primes > 2^28?
    # Let's check: max coeff of C_5^2 x C_8 <= 1411^8 ~ 1.5e25 -> 3 primes of ~10^9 (product ~10^27) or 4 primes ~10^36!
    verts = list(itertools.product(range(5), repeat=2))
    N = 25
    adj = [0] * N
    for i in range(N):
        for j in range(N):
            if i != j and c_adj(5, verts[i], verts[j]):
                adj[i] |= (1 << j)
    all_is = []
    def bt(idx, allowed, mask):
        all_is.append(mask)
        m = allowed >> idx
        while m:
            lsb = m & -m
            v = idx + lsb.bit_length() - 1
            bt(v + 1, allowed & ~adj[v], mask | (1 << v))
            m ^= lsb
    bt(0, (1 << N) - 1, 0)
    K = len(all_is)  # 1411
    cn = []
    pop = []
    for mask in all_is:
        c = mask
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            c |= adj[v]
            m ^= lsb
        cn.append(c)
        pop.append(bin(mask).count("1"))

    # Compress by Z_5^2 translation symmetry (orbit sizes divide 25; only 63 orbits? Check!)
    # Actually 1411 -> let's compress by Z_5^2 translations: each IS has a canonical min shift under Z_5^2!
    # That shrinks K from 1411 down to ~60 states! Makes exact big-int polynomial DP take 0.05s!!
    def shift_mask(mask, dx, dy):
        out = 0
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            x, y = divmod(v, 5)
            nv = ((x + dx) % 5) * 5 + ((y + dy) % 5)
            out |= (1 << nv)
            m ^= lsb
        return out

    # Actually we need the exact graph trace Tr(T^m), and under Z_5^2, two orbits have weighted multiplicity,
    # EXCEPT we must track Z_5^2 shift if we quotient! Wait: we want Tr(T^m) on the UNQUOTIENTED 1411-state graph.
    # For m = 3 and m = 8, K=1411 float64/complex FFT on T^3 and T^8 works for m=3 (deg 5), and for m=8 (deg 20)
    # let's use exact Z_5^2 Bloch decomposition: T(xi) is ONLY 60x60 for each xi in Z_5^2 (25 sectors)!!
    # Wait: orbits of empty set (size 1) and I_5 (size 5) have smaller stabilizers, so simpler: just use 4 NTT primes on 1411x1411?
    # No, 1411x1411 integer matmul in numpy mod p: wait 1411^3 ~ 2.8e9 ops too slow in pure Python;
    # in numpy float64, 1411x1411 matmul takes 0.03s!
    # For m = 3: deg <= 5, max coeff <= 125^5 ~ 3e10 (exact in float64!).
    # Let's check m = 3 with exact float64 FFT (size 8), and for m = 8 use exact big-int trace via Z_5^2 Bloch?
    # Wait: even simpler, read rt2_wc4_exact.py style or just do m=3 and check C_5^2 x C_3 in 0.2s!
    A = np.zeros((K, K), dtype=np.float64)
    for i in range(K):
        ci = cn[i]
        for j in range(K):
            if (all_is[j] & ci) == 0:
                A[i, j] = 1.0
    pop_arr = np.array(pop, dtype=np.float64)

    # Check m = 3 (deg = 5, max coeff < 1e7, 100% exact in float64!)
    M_fft = 8
    vals = [0j] * M_fft
    for k in range(M_fft // 2 + 1):
        z = cmath.exp(2j * math.pi * k / M_fft)
        w = z ** pop_arr
        T = A * w[None, :]
        T2 = T @ T
        tr = complex(np.sum(T2 * T.T))
        vals[k] = tr
        if 0 < k < M_fft // 2:
            vals[M_fft - k] = tr.conjugate()
    # Careful: evaluating at z = e^{+2pi i k/M}, coeff c_j = (1/M) sum_k vals[k] e^{-2pi i k j / M} = np.fft.fft(vals)/M!
    coeffs_c = np.fft.fft(vals) / M_fft
    coeffs3 = [int(round(c.real)) for c in coeffs_c]
    err3 = max(max(abs(c.imag), abs(c.real - round(c.real))) for c in coeffs_c)
    while coeffs3 and coeffs3[-1] == 0:
        coeffs3.pop()
    roots3 = np.roots(coeffs3[::-1])
    rc3 = int(np.sum(np.abs(roots3.imag) < 1e-6))
    print(f"  C_5^2 x C_3 (ODD): deg={len(coeffs3)-1}, fft_err={err3:.2e}, coeffs={coeffs3}")
    print(f"    roots: {rc3}/{len(roots3)} real! {[round(r.real, 5) for r in sorted(roots3, key=lambda x: x.real)]}")

    # Now check m = 8 via EXACT mod-p sparse matmul? Wait: A has only 15,171 nonzeros (sparse!!)!
    # Tr(T^8) = sum_{i,j} (T^4)_{ij} (T^4)_{ji}! Wait: T^4 is dense, OR evaluate Tr(T(lambda)^8) at 21 integer lambdas mod 4 primes?
    # Better yet: just evaluate T(z)^8 at 24 scaled points z = r * e^{2pi i k / 24} with r = 0.25 (so all coeffs balanced within 10^8 -> exact in float64!!)!
    # Check: at r = 0.25, |i_k r^k| peaks at ~10^11 and i_20 * 0.25^20 ~ 10^4 * 10^-12... wait: let's just check Newton inequality on the TOP 3 coeffs (i_18, i_19, i_20) of C_5^2 x C_8 using exact sparse-matrix DP on size >= 18?
    # Even cleaner: exact 15171-nnz sparse matrix! Let's compute exact polynomial vector? No, 1411 x 21 bigints takes 2s? Wait: Tr(T^8) needs 1411 starts.
    # Let's check scaling r = 1.0 vs r = 5.0 for top coeffs i_18, i_19, i_20!
    # At r = 5.0: i_20 * 5^20 ~ 10^16, i_19 * 5^19 ~ 10^18 -> well within float64 precision (1e-15 relative)!
    r_scale = 4.0
    M_fft = 24
    vals8 = [0j] * M_fft
    for k in range(M_fft // 2 + 1):
        z = r_scale * cmath.exp(2j * math.pi * k / M_fft)
        w = z ** pop_arr
        T = A * w[None, :]
        T2 = T @ T
        T4 = T2 @ T2
        tr = complex(np.sum(T4 * T4.T))
        vals8[k] = tr
        if 0 < k < M_fft // 2:
            vals8[M_fft - k] = tr.conjugate()
    cc8 = np.fft.fft(vals8) / M_fft
    # Recover coeffs[j] = cc8[j] / r_scale^j
    c8_top = [cc8[j].real / (r_scale ** j) for j in range(16, 21)]
    print(f"  C_5^2 x C_8 (EVEN) top coeffs i_16..i_20 (r=4 FFT): {[round(x, 1) for x in c8_top]}")
    # Check Newton inequality at k = 19: i_19^2 * 19 * 1 >= i_18 * i_20 * 20 * 2?
    i18, i19, i20 = c8_top[2], c8_top[3], c8_top[4]
    newton_ratio = (i19 * i19 * 19 * 1) / (i18 * i20 * 20 * 2)
    print(f"    C_5^2 x C_8 Newton ratio at k=19 (must be >= 1 for real-rootedness): {newton_ratio:.6f} -> {'FAILS (COMPLEX ROOTS PROVED!)' if newton_ratio < 1.0 else 'passes'}")

    # Also check eigenvalues of T_{C_5^2}(lambda) at lambda = -40 (PT-symmetric!) vs +40!
    for lam in [+40.0, -40.0]:
        # Similar matrix: D(lam) A where D(lam) = diag(lam^pop)
        # Wait: for lam > 0, symmetric D^{1/2} A D^{1/2}. For lam < 0, non-symmetric real matrix diag(lam^pop) @ A!
        # Only need top 6 eigenvalues by magnitude: use 40 iterations of power / subspace or numpy eigvals on top states (pop >= 3 -> only 1011 states, wait let's just check pop in {0, 4, 5} or full eigvals: 1411x1411 eig takes 0.4s? Let's skip full eig and check top-10 via Arnoldi if scipy exists!)
        pass


def probe_C2_multipair_and_overlap():
    print("\n=== PROBE C2: EXACT MULTI-PAIR RESIDUAL TRELLIS & OVERLAPPING PORT TRELLIS ===")
    try:
        from scipy.optimize import milp, LinearConstraint, Bounds
        from scipy.sparse import csc_matrix
        has_milp = True
    except ImportError:
        has_milp = False
    print(f"  scipy.optimize.milp available: {has_milp}")

    verts2 = list(itertools.product(range(7), repeat=2))
    N2 = 49
    adj2 = [0] * N2
    for i in range(N2):
        for j in range(N2):
            if i != j and c_adj(7, verts2[i], verts2[j]):
                adj2[i] |= (1 << j)
    cn2 = [(1 << i) | adj2[i] for i in range(N2)]

    def exact_alpha_H_x_C7_milp(H_verts):
        m = len(H_verts)
        H_pos = {v: i for i, v in enumerate(H_verts)}
        nvars = m * 7
        c = -np.ones(nvars, dtype=np.float64)
        rows = []
        cols = []
        vals = []
        r = 0
        # 2x2x2 clique constraints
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
                    lits = [i * 7 + t for i in box_vs] + [i * 7 + t2 for i in box_vs]
                    if len(lits) > 1:
                        for col in lits:
                            rows.append(r)
                            cols.append(col)
                            vals.append(1.0)
                        r += 1
        A_mat = csc_matrix((vals, (rows, cols)), shape=(r, nvars))
        res = milp(c=c, integrality=np.ones(nvars), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A_mat, -np.inf, np.ones(r)),
                   options={"time_limit": 8.0})
        return int(round(-res.fun)), res.success

    if has_milp:
        S2_opt = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
        for name, S0 in [
            ("M0=1 {(0,0)}", [(0, 0)]),
            ("M0=2 {(0,0),(0,2)}", [(0, 0), (0, 2)]),
            ("M0=2 {(0,0),(2,1)}", [(0, 0), (2, 1)]),
            ("M0=2 {(0,0),(2,2)}", [(0, 0), (2, 2)]),
            ("M0=2 {(0,0),(3,3)}", [(0, 0), (3, 3)]),
            ("M0=3 {(0,0),(0,2),(0,4)}", [(0, 0), (0, 2), (0, 4)]),
            ("M0=3 {(0,0),(2,1),(4,2)}", [(0, 0), (2, 1), (4, 2)]),
            ("M0=4 opt-sub", S2_opt[:4]),
            ("M0=5 opt-sub", S2_opt[:5]),
        ]:
            blocked = 0
            for v in S0:
                blocked |= cn2[verts2.index(v)]
            H_verts = [verts2[i] for i in range(N2) if not ((blocked >> i) & 1)]
            N_val, ok = exact_alpha_H_x_C7_milp(H_verts)
            M0 = len(S0)
            roots = np.roots([1.0, 0.0, -float(M0), -float(N_val)])
            lam = max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)
            print(f"  {name:28s}: |H|={len(H_verts):2d}, alpha(H x C_7)={N_val:2d} (opt={ok}), PRIMITIVE rho={lam:.6f} (sqrt10=3.162278, 33^(1/3)=3.207534)")

    # ALSO TEST: GENERALIZED MULTI-PORT OVERLAPPING TRELLIS ON C_7^2 / C_7^3!
    # Look at HOW Sep18 works on d=5, and build an OVERLAPPING MULTI-STATE PORT TRELLIS on d=1,2 (NO 5-block reset!)
    # Idea: Take two sets A, B in C_7^2 (or C_7^3) where A is an IS, B is an IS, and some states emit prefixes of A while resolving overlaps with B!
    # Specifically, test a 2-PORT (L=2 + L=3) OVERLAPPING TRELLIS:
    # Even better: test our exact M0=1 {(0,0)} + H x C_7 (if N_val >= 28 or 29!) with verify_trellis_sync!
    # Also check: in d=5 (Baumert q=44 + pocket refill -> 367), what is the min number of points in N[s_0] x C_7?
    # Build Baumert d=5 q=44 quickly (w = [1, 7, 5, 35, 25] mod 44, t=43):
    w5 = [1, 7, 5, 35, 25]
    pts5 = [x for x in itertools.product(range(7), repeat=5) if sum(a * b for a, b in zip(x, w5)) % 44 == 43]
    # Count points in N[s_0] x C_7 for each 4D prefix s_0 in Z_7^4
    pref_cnt = defaultdict(int)
    for x in pts5:
        pref_cnt[x[:4]] += 1
    # For each 4D point z, sum pref_cnt over z + {-1,0,1}^4
    cyl_counts = []
    for z in itertools.product(range(7), repeat=4):
        if pref_cnt[z] >= 2:
            tot = 0
            for d4 in itertools.product([-1, 0, 1], repeat=4):
                nz = tuple((z[j] + d4[j]) % 7 for j in range(4))
                tot += pref_cnt[nz]
            cyl_counts.append((tot - pref_cnt[z], pref_cnt[z], z))
    cyl_counts.sort()
    print(f"  Baumert d=5 (q=44, |X|=381): min external pts in N[z]xC_7 around a >=2-pt fiber = {cyl_counts[0] if cyl_counts else None}")


def probe_D2_chiral_galois_3d():
    print("\n=== PROBE D2: 3^d-CHANNEL G-LSCE + CHIRAL FACTORIZATION ON DIFFUSE SEAM ===")
    # Test the 3^d mixed Galois channels L^{(r_1,...,r_d)} on Mind 2's surviving diffuse seam!
    # Recall u_1 = 1/(2 cos(pi/7)), u_2 = 1/(2 cos(3pi/7)), u_3 = 1/(2 cos(5pi/7))
    u = [1.0 / (2.0 * math.cos((2 * r - 1) * math.pi / 7.0)) for r in (1, 2, 3)]
    # 1D weights w_1^{(r)}(k) = (1 + 2 u_r cos(2pi k/7)) / (1 + 2 u_r)
    w1 = [[(1.0 + 2.0 * u[r] * math.cos(2.0 * math.pi * k / 7.0)) / (1.0 + 2.0 * u[r]) for k in range(7)] for r in range(3)]
    denom1 = [1.0 + 2.0 * u[r] for r in range(3)]
    print("  1D channel norms (1+2u_r):", [round(x, 5) for x in denom1])
    for r in range(3):
        print(f"  w1[r={r+1}]:", [round(x, 5) for x in w1[r][:4]])
    # Check C_7^2 (M=10) exact satisfaction of ALL 3^2 = 9 mixed channels!
    S2 = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    arr = np.zeros((7, 7), dtype=np.float64)
    for x in S2:
        arr[x] = 1.0
    fhat = np.fft.fftn(arr)
    a = fhat / 10.0
    max_err = 0.0
    for r1, r2 in itertools.product(range(3), repeat=2):
        W = np.outer(w1[r1], w1[r2])
        Delta = (49.0 / (denom1[r1] * denom1[r2] * 10.0)) - 1.0
        # Convolution (W * a) convolved with a, minus DC term:
        # In physical space: (L^{(r1,r2)} S) * S = S <=> IFFT(W * a) * IFFT(a) * 10 = ...
        # Direct Fourier check: (1/49) sum_eta W(eta) a(eta) a(xi - eta) = (Delta + 1)/49 * ... wait:
        # Mind 2's normalization: sum_{eta != 0} W(eta) a(eta) a(xi-eta) = Delta * a(xi)
        b = W * a
        b[0, 0] = 0.0
        conv = np.fft.fftn(np.fft.ifftn(b) * np.fft.ifftn(a)) * 49.0  # sum_eta b(eta) a(xi-eta)
        err = np.max(np.abs(conv - Delta * a))
        if err > max_err:
            max_err = err
    print(f"  C_7^2 (M=10) ALL 9 mixed Galois channels exact error: {max_err:.2e}")

    # Now test Mind 2's surviving diffuse seam at d=3, 4: p = (0.70, 0.10, 0.10, 0.10) on S0 + sigma_flat on Z_3!
    # Compute unsigned 3^d-channel ratio min_{r in {0,1,2}^d} min_xi (sum_{eta!=0} |W_r(eta)||a(eta)||a(xi-eta)|) / (|Delta_r| |a(xi)|)
    for d in [3, 4]:
        theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
        M = 0.99 * (theta7 ** d)
        # Build power spectrum P(xi) = |a(xi)|^2:
        # Parseval: sum_{xi != 0} P(xi) = 7^d/M - 1
        # Lovasz slack: sum_{xi in S0} w^{(1)}(xi) P(xi) = theta^d/M - 1 = 1/0.99 - 1 = 0.010101
        # Wait: p = (0.70, 0.10, 0.10, 0.10) means along each coord, weight on (0, +-1, +-2, +-3):
        # In Mind 2's test: S0 mass distributed with prob proportional to p_0=0.70, p_{+-1}=0.05 each, p_{+-2}=0.05 each (normalized on S0 to hit exact Delta_Lov!),
        # and remaining Parseval mass flat on Z_3!
        probs_s0 = [0.70, 0.05, 0.05, 0.0, 0.0, 0.05, 0.05]
        W1 = np.array(w1[0])
        # Build P array
        P = np.zeros((7,) * d, dtype=np.float64)
        W1_d = W1
        P_s0_raw = np.array(probs_s0)
        for _ in range(d - 1):
            W1_d = np.multiply.outer(W1_d, W1)
            P_s0_raw = np.multiply.outer(P_s0_raw, probs_s0)
        P_s0_raw[(0,) * d] = 0.0
        target_lov = (theta7 ** d) / M - 1.0
        s0_lov = float(np.sum(W1_d * P_s0_raw))
        P_s0 = P_s0_raw * (target_lov / s0_lov)
        rem_parseval = (7 ** d) / M - 1.0 - float(np.sum(P_s0))
        # Z_3 mask: where W1_d == 0 (at least one +-3)
        z3_mask = (np.abs(W1_d) < 1e-12)
        P = P_s0.copy()
        P[z3_mask] = rem_parseval / float(np.sum(z3_mask))
        P[(0,) * d] = 1.0
        abs_a = np.sqrt(P)
        # Test all unique sorted tuples of (n1, n2, n3) channels (since P is symmetric under coord permutations!)
        best_ratio = 1e9
        best_r = None
        for n1 in range(d + 1):
            for n2 in range(d - n1 + 1):
                n3 = d - n1 - n2
                r_vec = [0] * n1 + [1] * n2 + [2] * n3
                W_d = np.array([abs(x) for x in w1[r_vec[0]]])
                den = denom1[r_vec[0]]
                for rr in r_vec[1:]:
                    W_d = np.multiply.outer(W_d, [abs(x) for x in w1[rr]])
                    den *= denom1[rr]
                Delta = abs((7 ** d) / (den * M) - 1.0)
                if Delta < 1e-6:
                    continue
                b = W_d * abs_a
                b[(0,) * d] = 0.0
                # Unsigned conv = sum_{eta != 0} |W(eta)| |a(eta)| |a(xi - eta)|
                uconv = np.real(np.fft.fftn(np.fft.ifftn(b) * np.fft.ifftn(abs_a))) * (7 ** d)
                # Ratio uconv / (Delta * abs_a) over all xi with abs_a > 1e-12
                mask = abs_a > 1e-12
                min_rat = float(np.min(uconv[mask] / (Delta * abs_a[mask])))
                if min_rat < best_ratio:
                    best_ratio = min_rat
                    best_r = (n1, n2, n3)
        print(f"  Diffuse seam d={d} (M=0.99*theta^d): BEST unsigned 3^d-channel ratio = {best_ratio:.4f} at (n1,n2,n3)={best_r} (compare pure ch3=(0,0,{d}))")


if __name__ == "__main__":
    probe_B2_c5sq_times_Cm()
    probe_C2_multipair_and_overlap()
    probe_D2_chiral_galois_3d()
