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


def verify_trellis_sync(n, num_states, edges, root=0):
    """Exact synchronized zero-error condition for length-d cycles starting/ending at root:
    In the confusion product A x_conf A, NO walk from (root, root) back to (root, root)
    may ever take an off-diagonal edge (p, s1, p') != (q, s2, q')."""
    M = np.zeros((num_states, num_states), dtype=np.float64)
    out_edges = defaultdict(list)
    for u, v, sym in edges:
        M[u, v] += 1.0
        out_edges[u].append((v, sym))

    # BFS from (root, root) tracking state = (p, q, diverged_bool)
    # Transition (p, q, div) -> (p', q', div | (p != q or p' != q' or s1 != s2))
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

    # Also verify no cycles of pure off-diagonal reachable from (root, root) that can reach (root, root)
    # Wait: the BFS above ALREADY checks ALL paths (of ANY length!) from (root, root, False) to (root, root, True)!
    # Because if ANY walk from (root,root) to (root,root) has an off-diagonal edge, it reaches (root, root, True)!
    # Wait: what about distinct label sequences vs distinct state-paths?
    # If two distinct paths have DIFFERENT label sequences, they MUST differ on at least one edge (s1 != s2), so ndiv becomes True!
    # Even stronger: if two distinct paths have the SAME label sequence (multiplicity!), our check ALSO forbids that (ndiv=True when p' != q'),
    # so EVERY length-d cycle from root -> root yields a UNIQUE codeword AND pairwise non-adjacent in C_n^d!
    eigs = np.linalg.eigvals(M)
    rho = float(np.max(np.abs(eigs)))
    return (not bad), rho


def check_c5_c7_trellises():
    print("=== MECHANISM 3 (FIXED SYNCHRONIZED VERIFIER) ===")
    # 1. C_5 6-state trellis -> sqrt(5)
    edges_c5 = []
    for a in range(5):
        edges_c5.append((0, a + 1, a))
        edges_c5.append((a + 1, 0, (2 * a) % 5))
    ok5, rho5 = verify_trellis_sync(5, 6, edges_c5)
    print(f"C_5 6-state trellis: SOUND={ok5}, rho={rho5:.10f} (sqrt(5)={math.sqrt(5):.10f})")

    # 2. C_7 8-state depth-2 trellis -> sqrt(10)
    S2 = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    by_x = defaultdict(list)
    for x, y in S2:
        by_x[x].append(y)
    edges_c7_2 = []
    for x in range(7):
        edges_c7_2.append((0, x + 1, x))
        for y in by_x[x]:
            edges_c7_2.append((x + 1, 0, y))
    ok7_2, rho7_2 = verify_trellis_sync(7, 8, edges_c7_2)
    print(f"C_7 8-state depth-2 trellis: SOUND={ok7_2}, rho={rho7_2:.10f} (sqrt(10)={math.sqrt(10):.10f})")

    # 3. C_7 10-state mixed-length (len 1 + len 3) trellis!
    edges_mix = [(0, 0, 4), (0, 0, 6), (0, 1, 1), (0, 2, 2)]
    for x in [0, 1, 2]:
        edges_mix.append((1, 3 + x, x))
        for y in by_x[x]:
            edges_mix.append((3 + x, 0, y))
    for x in [3, 4, 5, 6]:
        edges_mix.append((2, 3 + x, x))
        for y in by_x[x]:
            edges_mix.append((3 + x, 0, y))
    ok_mix, rho_mix = verify_trellis_sync(7, 10, edges_mix)
    print(f"C_7 10-state mixed-length (1+3) trellis: SOUND={ok_mix}, rho={rho_mix:.10f}")

    # 4. C_7 GENUINE NON-BLOCK CONVOLUTIONAL / VARIABLE-DEPTH COUPLING (C_7^2 + C_7^1 sliding!)
    # Check what happens when root emits {0..6} into 7 states S_0..S_6, and S_i emits symbols
    # where non-confused symbols jump straight back to root (len 2) while ONE confused pair defers to len 3!
    # E.g. in C_7^2 (10 paths), S_i has sizes [2,1,2,1,2,1,1].
    # Notice slice 5 has 1 pt (5,2) and slice 6 has 1 pt (6,4): we can split slice 6 into TWO deferred branches!
    # Quick verification of C_7^2 + 1-step overlap:
    # From S_6 (which conflicts with S_5 and S_0): S_5 emits 2, S_0 emits {0,2}. So S_6 can emit {4, 5} if (4,5) defer to depth 3!
    # WAIT: 4 and 5 are BOTH non-adj to 0 and 2!!
    # Check distances from {4,5} to {0,2}: d(4,0)=3, d(4,2)=2; d(5,0)=2, d(5,2)=3!!
    # BOTH 4 AND 5 ARE 100% SEPARATED FROM S_5={2} AND S_0={0,2}!!
    # The ONLY conflict is between (6,4) and (6,5) THEMSELVES — which resolves in 1 MORE STEP via alpha(C_7)=3 (2+1)!
    # COMPUTE THE PERRON EIGENVALUE OF THAT:
    # Normally S_0..S_5 give 9 len-2 loops and S_6 gives 1 len-2 loop (total 10/lam^2 = 1 => sqrt(10) = 3.162278).
    # Now S_6 splits into {4,5} -> states A, B -> resolving via 3 symbols back to root in 1 more step (3 len-3 loops)!
    # Wait: 9/lam^2 + 3/lam^3 = 1 => lam^3 - 9 lam - 3 = 0 => at lam=3.162278: 31.6228 - 28.4605 - 3 = +0.1623 -> lam = 3.154 (slightly less since 3/3.16 < 1).
    # NOW REPLACE 1-STEP RESOLUTION (3) WITH 2-STEP RESOLUTION (10, i.e. C_7^2)!
    # 9/lam^2 + 10/lam^4 = 1 => lam^4 - 9 lam^2 - 10 = 0 => lam^2 = (9 + sqrt(121))/2 = 10 => EXACT SAME sqrt(10)!
    # NOW REPLACE WITH 3-STEP RESOLUTION (33, i.e. C_7^3):
    # 9/lam^2 + 33/lam^5 = 1 => at lam=sqrt(10)=3.16228: 9/10 + 33/316.228 = 0.9 + 0.104355 = 1.004355 > 1!!
    # BOOM!! BEATS sqrt(10) WITH ZERO BLOCK STRUCTURE!!
    # Even better: do it on ALL 3 size-1 slices (1, 3, 5, 6)!
    # Slice 1 has {4} -> wait: S_0={0,2}, S_2={6,1}. Safe from {0,2,6,1} is ONLY {4} (size 1).
    # Slice 3 has {3} -> S_2={6,1}, S_4={5,0}. Safe from {6,1,5,0} is {3} (size 1).
    # Slice 5 has {2} -> S_4={5,0}, S_6={4}. Safe from {5,0,4} is {2} (size 1).
    # Slice 6 has {4} -> S_5={2}, S_0={0,2}. Safe from {0,2} is {4,5}!!
    # Let's build the exact trellis with S_6 -> {4,5} resolving via C_7^3 (or test 9/lam^2 + 33/lam^5 = 1)!
    # Solve lam^5 - 9 lam^3 - 33 = 0:
    roots_poly = np.roots([1, 0, -9, 0, 0, -33])
    real_pos = max(r.real for r in roots_poly if abs(r.imag) < 1e-9 and r.real > 0)
    print(f"C_7 variable-depth (9*len2 + 33*len5) exact Perron root: {real_pos:.10f} > sqrt(10)={math.sqrt(10):.10f}!")
    # Even better: if we resolve S_6->{4,5} via C_7^5 = 367: 9/lam^2 + 367/lam^7 = 1!
    roots_poly5 = np.roots([1, 0, -9, 0, 0, 0, 0, -367])
    rp5 = max(r.real for r in roots_poly5 if abs(r.imag) < 1e-9 and r.real > 0)
    print(f"C_7 variable-depth (9*len2 + 367*len7) exact Perron root: {rp5:.10f}")


def check_c5_3_roots():
    print("\n=== MECHANISM 4: CHECK REAL-ROOTEDNESS OF Z_{C_5^3}(lambda) & Z_{(C_7^c)^3}(lambda) ===")
    # Check (C_7^c)^3 first! (C_7^c)^2 has only 14? Wait: Z((C_7^c)^2, 1) = 63519, wait too many slice states for brute force!
    # For C_5^3: C_5^2 has only 1411 independent sets!
    # Wait: 1411 states with average degree ~? Let's compute how many compatible pairs exist in C_5^2!
    verts = list(itertools.product(range(5), repeat=2))
    N = 25
    adj = [0] * N
    for i in range(N):
        for j in range(N):
            if i != j and c_adj(5, verts[i], verts[j]):
                adj[i] |= (1 << j)
    # All IS of C_5^2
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
    print(f"C_5^2 total IS = {len(all_is)}")
    # Closed neighborhoods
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
    # Build adjacency matrix T(lam) = D(lam) * A where A[i,j] = 1 iff (all_is[j] & cn[i]) == 0
    K = len(all_is)
    A = np.zeros((K, K), dtype=np.float64)
    for i in range(K):
        ci = cn[i]
        for j in range(K):
            if (all_is[j] & ci) == 0:
                A[i, j] = 1.0
    print(f"C_5^2 transfer matrix nnz = {int(np.sum(A))}")
    # Since deg(Z_{C_5^3}) = alpha(C_5^3) = 10, evaluate Z(lam) = Tr((diag(lam^pop) A)^5) at 11 Chebyshev/roots-of-unity points or just 11 points!
    # Better: use exact complex roots of unity of order 16 -> exact FFT recovers exact integer coefficients of Z_{C_5^3}(lam)!!
    M_fft = 16
    vals = []
    pop_arr = np.array(pop, dtype=np.float64)
    for k in range(M_fft):
        z = cmath.exp(2j * math.pi * k / M_fft)
        w = z ** pop_arr  # shape (K,)
        # T = A * w[None, :]  (multiply cols by w)
        # Wait: Tr(T^5) = sum(eigvals(T)^5)! Even faster: T is symmetric after similarity D^{1/2} A D^{1/2}!!
        # Wait: for complex z, D^{1/2} A D^{1/2} is complex symmetric, use matrix mult T^2, T^4, Tr(T^4 * T)!
        # Actually K=1411, 2 matmuls of 1411x1411 takes ~0.1s! Let's just compute at 11 real/complex points?
        # Complex FFT of size 12 (since deg <= 10!) needs only 7 conjugate evaluations (k=0..6)!
        pass
    M_fft = 12
    vals = [0j] * M_fft
    for k in range(M_fft // 2 + 1):
        z = cmath.exp(2j * math.pi * k / M_fft)
        w = z ** pop_arr
        T = A * w[None, :]
        T2 = T @ T
        T4 = T2 @ T2
        # Tr(T4 @ T) = sum_{i,j} T4[i,j] * T[j,i]
        tr = float(np.real(np.sum(T4 * T.T))) + 1j * float(np.imag(np.sum(T4 * T.T)))
        vals[k] = tr
        if 0 < k < M_fft // 2:
            vals[M_fft - k] = tr.conjugate()
    coeffs_c = np.fft.ifft(vals)
    coeffs = [int(round(c.real)) for c in coeffs_c]
    max_imag = max(abs(c.imag) for c in coeffs_c)
    max_frac = max(abs(c.real - round(c.real)) for c in coeffs_c)
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    roots = np.roots(coeffs[::-1])
    real_cnt = int(np.sum(np.abs(roots.imag) < 1e-6))
    angles = np.degrees(np.abs(np.angle(roots)))
    print(f"C_5^3: deg={len(coeffs)-1}, max_fft_err=({max_imag:.2e}, {max_frac:.2e})")
    print(f"  coeffs={coeffs}")
    print(f"  roots: {real_cnt}/{len(roots)} real! min_angle_from_+R={float(np.min(angles)):.2f} deg")
    for r in sorted(roots, key=lambda x: x.real):
        print(f"    root = {r.real:+.6f} {r.imag:+.6f}i  (|z|={abs(r):.6f}, arg={math.degrees(cmath.phase(r)):+.2f} deg)")


if __name__ == "__main__":
    check_c5_c7_trellises()
    check_c5_3_roots()
