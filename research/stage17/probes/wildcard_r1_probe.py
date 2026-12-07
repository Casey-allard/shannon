import math
import cmath
import itertools
from collections import defaultdict, deque
import numpy as np


def c_adj(n, u, v):
    """Strong product adjacency in C_n^d (u != v and all coord diffs in {-1,0,1})."""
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
    """Exact optimal M=10 IS in C_7^2 via maximally-even floor lattice."""
    S = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    assert len(set(S)) == 10 and is_indep(7, S)
    return S


def build_c7_3_33():
    """Exact optimal M=33 IS in C_7^3 via Baumert et al. (1971) / exact mod-33 lattice or quick local search."""
    # Classic Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor 33-point IS:
    # Try shifted floor lattices ((7*k + o1)//33, (7*a*k + o2)//33, (7*b*k + o3)//33) or fast SA on 343 verts
    import random
    verts = list(itertools.product(range(7), repeat=3))
    N = len(verts)
    adj = [set() for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if c_adj(7, verts[i], verts[j]):
                adj[i].add(j)
                adj[j].add(i)
    # Fast randomized greedy + 1-2 swap to hit 33
    rng = random.Random(42)
    for trial in range(200):
        # Start from greedy
        order = list(range(N))
        rng.shuffle(order)
        S = set()
        blocked = [0] * N
        for v in order:
            if blocked[v] == 0:
                S.add(v)
                for u in adj[v]:
                    blocked[u] += 1
        # Plateau 1-1 / 1-2 swaps
        for step in range(4000):
            if len(S) >= 33:
                res = [verts[i] for i in sorted(S)]
                assert len(res) == 33 and is_indep(7, res)
                return res
            # Find vertices blocked by exactly 1 element of S
            cands = [v for v in range(N) if v not in S and blocked[v] == 1]
            if not cands:
                break
            v = rng.choice(cands)
            # Find unique blocker u in S
            u = next(x for x in adj[v] if x in S)
            # Remove u, add v, then greedily add any newly unblocked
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
    raise RuntimeError("Did not find 33")


def probe_mech1_cech():
    print("=== MECHANISM 1: TOROIDAL CECH NERVE K_3(S) & PARITY DOMAIN WALLS ===")
    S2 = build_c7_2_10()
    S3 = build_c7_3_33()

    def analyze_cech(S, d, n=7):
        S = list(S)
        # Check maximality: every z in Z_n^d has some s in S within l_inf <= 1
        all_pts = list(itertools.product(range(n), repeat=d))
        max_dist = 0
        for z in all_pts:
            md = min(max(min((z[j] - s[j]) % n, (s[j] - z[j]) % n) for j in range(d)) for s in S)
            if md > max_dist:
                max_dist = md
        is_maximal = (max_dist <= 1)

        # Build K_3(S): simplices are subsets of S contained in z + {0,1,2,3}^d
        max_simplices = set()
        for z in all_pts:
            box = []
            for idx, s in enumerate(S):
                if all(((s[j] - z[j]) % n) <= 3 for j in range(d)):
                    box.append(idx)
            if box:
                max_simplices.add(tuple(box))

        # Enumerate all simplices by dimension
        simplices_by_dim = defaultdict(set)
        for ms in max_simplices:
            for k in range(1, len(ms) + 1):
                for comb in itertools.combinations(ms, k):
                    simplices_by_dim[k - 1].add(comb)

        max_dim = max(simplices_by_dim.keys())
        f_vec = [len(simplices_by_dim[k]) for k in range(max_dim + 1)]
        euler = sum(((-1) ** k) * f_vec[k] for k in range(len(f_vec)))

        # Compute exact F_2 Betti numbers via fast bitset Gaussian elimination (<0.05s!)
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

        # Parity edge analysis on 1-skeleton
        edges = sorted(simplices_by_dim[1])
        even_edges = 0
        odd_edges = 0
        max_len3_edges = 0
        for u, v in edges:
            diff = []
            for j in range(d):
                dj = (S[v][j] - S[u][j]) % n
                if dj > n // 2:
                    dj -= n
                diff.append(dj)
            if all(dj % 2 == 0 for dj in diff):
                even_edges += 1
            else:
                odd_edges += 1
            if any(abs(dj) == 3 for dj in diff):
                max_len3_edges += 1

        # Exact Voronoi volume via 1/4-grid midpoint sampling (exact on half-integers!)
        # Actually on Z_7^d, Voronoi bisectors of integer points under l_inf are ONLY half-integers!
        # So sampling at (k + 0.5)/2 for k in 0..2n-1? Even better: cell (m + 0.25) / (m + 0.75)
        # Every open unit cube [a/2, (a+1)/2) is strictly inside a single Voronoi cell or shared symmetrically!
        # Let's sample at (a + 0.5)/2 for a in 0..2n-1 (grid spacing 0.5, midpoints at 0.25, 0.75, ...)
        vol_counts = defaultdict(float)
        grid = [a * 0.5 + 0.25 for a in range(2 * n)]
        cell_vol = 0.5 ** d
        for pt in itertools.product(grid, repeat=d):
            dists = []
            for idx, s in enumerate(S):
                dist = max(min(abs(pt[j] - s[j]), n - abs(pt[j] - s[j])) for j in range(d))
                dists.append(dist)
            mn = min(dists)
            winners = [i for i, dd in enumerate(dists) if abs(dd - mn) < 1e-9]
            for w in winners:
                vol_counts[w] += cell_vol / len(winners)
        vols = sorted(vol_counts.values())
        print(f"C_{n}^{d} (|S|={len(S)}, maximal={is_maximal}):")
        print(f"  f-vector = {f_vec}, Euler chi = {euler}")
        print(f"  Betti numbers = {betti}  (expected T^{d}: {[math.comb(d, k) for k in range(d+1)]})")
        print(f"  Edges={len(edges)}: even={even_edges}, odd(parity-wall)={odd_edges} ({100*odd_edges/len(edges):.1f}%), len3-defect={max_len3_edges} ({100*max_len3_edges/len(edges):.1f}%)")
        print(f"  Voronoi vol: min={min(vols):.4f}, max={max(vols):.4f}, mean={sum(vols)/len(vols):.4f} (Lovasz 7/theta={7/3.3176672074:.4f}^d={(7/3.3176672074)**d:.4f}, 2^d={2**d})")

    analyze_cech(S2, 2, 7)
    analyze_cech(S3, 3, 7)

    # Compare C_5^2 I_5 Voronoi volume
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    grid5 = [a * 0.5 + 0.25 for a in range(10)]
    vc5 = defaultdict(float)
    for pt in itertools.product(grid5, repeat=2):
        dists = [max(min(abs(pt[j] - s[j]), 5 - abs(pt[j] - s[j])) for j in range(2)) for s in I5]
        mn = min(dists)
        ws = [i for i, dd in enumerate(dists) if abs(dd - mn) < 1e-9]
        for w in ws:
            vc5[w] += 0.25 / len(ws)
    print(f"C_5^2 I_5 Voronoi vols: {[round(vc5[i], 4) for i in range(5)]} (exact 5.0 = sqrt(5)^2)")


def probe_mech2_chiral():
    print("\n=== MECHANISM 2: CHIRAL WAVELET LIE-SEMIGROUP (D_theta 1_S)^m = D_{m*theta} 1_S ===")
    # Verify on C_5^2 (I_5) and C_7^2 (M=10) and C_7^3 (M=33)
    for name, n, d, S in [
        ("C_5^2 I_5", 5, 2, [(t, (2 * t) % 5) for t in range(5)]),
        ("C_7^2 M=10", 7, 2, build_c7_2_10()),
        ("C_7^3 M=33", 7, 3, build_c7_3_33()),
    ]:
        arr = np.zeros((n,) * d, dtype=np.complex128)
        for s in S:
            arr[s] = 1.0

        def apply_D(f, thetas):
            out = f.copy()
            for axis, th in enumerate(thetas):
                out = out + cmath.exp(1j * th) * np.roll(out, -1, axis=axis)
            return out

        th = [math.pi / n] * d
        u1 = apply_D(arr, th)
        u3 = apply_D(arr, [3 * x for x in th])
        u5 = apply_D(arr, [5 * x for x in th])
        un = apply_D(arr, [n * x for x in th])

        err3 = np.max(np.abs(u1 ** 3 - u3))
        err5 = np.max(np.abs(u1 ** 5 - u5))
        errn = np.max(np.abs(u1 ** n - un))
        # Check unimodularity of |u1|
        mags = np.abs(u1)
        unimod_err = np.max(np.minimum(mags, np.abs(mags - 1.0)))
        supp_size = int(np.sum(mags > 0.5))

        # Check Fourier zeros of u1 (at xi_j == (n-1)//2) and u3 (at 2*xi_j + 3 == n mod 2n => xi_j == (n-3)//2)
        fu1 = np.fft.fftn(u1)
        fu3 = np.fft.fftn(u3)
        z_top = (n - 1) // 2
        z_mid = (n - 3) // 2

        max_fu1_on_top = max(abs(fu1[idx]) for idx in itertools.product(range(n), repeat=d) if z_top in idx)
        max_fu3_on_mid = max(abs(fu3[idx]) for idx in itertools.product(range(n), repeat=d) if z_mid in idx)
        # Also check Stage 16 Ghost violation!
        print(f"{name}: supp|u1|={supp_size} (exact 2^d|S|={2**d * len(S)}), unimod_err={unimod_err:.2e}")
        print(f"  |u1^3 - D_3th|={err3:.2e}, |u1^5 - D_5th|={err5:.2e}, |u1^{n} - nabla|={errn:.2e}")
        print(f"  max|FT(u1)| on xi_j=+{z_top}: {max_fu1_on_top:.2e}; max|FT(u1^3)| on xi_j=+{z_mid}: {max_fu3_on_mid:.2e}")

    # Test Chiral Spectral Kill on Stage 15/16 Ghost (d=4)!
    # Stage 15 Ghost: f_hat(0) = M, and power spectrum p=(0.70, 0.10, 0.10, 0.10) + {+-3}^d
    # Wait: even simpler, test ANY Hermitian spectrum supported on {0} U {+-3}^d (or {0, +-2, +-3}^d)!
    # For a spectrum supported on {0} U {+-3}^d, after D_{pi/7}, ONLY {0} and {(-3, -3, ..., -3)} survive!
    # Let f_hat(0) = M, f_hat(-3,...,-3) = c. Then FT(u1) has ONLY 2 modes: 0 and (-3,...,-3)!
    # Compute FT(u1^3) = (1/7^(2d)) FT(u1)^{*3}!
    # The sum of three (-3,...,-3) is (-9,...,-9) = (-2,...,-2) mod 7.
    # What about 0 + 0 + (-3) -> (-3); 0 + (-3) + (-3) -> (-6) = (+1,...+1)!
    # What about D_{pi/7} with MIXED sigma? Let's check for d=2,3,4 with random Hermitian phases on {0} U {+-3}^d!
    for d in [2, 3, 4]:
        n = 7
        M = 3.317667 ** d
        # Build Ghost with mass only on {0} and {+-3}^d, total L2 = 7^d * M
        # Wait: sum |S_hat|^2 = 7^d * M, S_hat(0)=M => sum_{xi != 0} |S_hat(xi)|^2 = M*(7^d - M)
        # Put equal amplitude on all 2^d modes of {+-3}^d with Hermitian phases
        amp = math.sqrt(M * (7 ** d - M) / (2 ** d))
        fhat = np.zeros((7,) * d, dtype=np.complex128)
        fhat[(0,) * d] = M
        for sgn in itertools.product([3, 4], repeat=d):
            fhat[sgn] = amp  # symmetric real phase
        # Apply D_{pi/7} in Fourier space
        # Multiplier for (I + e^{i*th} T) at freq xi is (1 + e^{i*(th + 2*pi*xi/7)})
        def chiral_mult(th_val):
            w = np.array([1.0 + cmath.exp(1j * (th_val + 2 * math.pi * xi / 7.0)) for xi in range(7)])
            res = w
            for _ in range(d - 1):
                res = np.multiply.outer(res, w)
            return res

        fu1 = fhat * chiral_mult(math.pi / 7.0)
        u1 = np.fft.ifftn(fu1)
        u3_from_cube = u1 ** 3
        u3_linear = np.fft.ifftn(fhat * chiral_mult(3.0 * math.pi / 7.0))
        fu3_cube = np.fft.fftn(u3_from_cube)
        # Check violation of (u1)^3 = D_{3pi/7} f on the forbidden +2 band!
        # Wait: on +2 band (any coord == 2), fu3_linear == 0 ALWAYS, what about fu3_cube?
        # Also check on ALL coords!
        rel_err = np.linalg.norm(u3_from_cube - u3_linear) / np.linalg.norm(u3_linear)
        # Check SPECIFICALLY mode (+1,+1,...,+1) in u1^3 vs u1^5 (u1^5 must vanish at +1!)
        fu5_cube = np.fft.fftn(u1 ** 5)
        viol_at_1 = abs(fu5_cube[(1,) * d]) / (7 ** d * M)
        viol_at_2 = abs(fu3_cube[(2,) * d]) / (7 ** d * M)
        print(f"  Ghost { '{+-3}^'+str(d) }: |u1^3 - D_3th|/|D_3th|={rel_err:.4f}, |FT(u1^3)(+2^d)|/(7^d M)={viol_at_2:.4f}, |FT(u1^5)(+1^d)|/(7^d M)={viol_at_1:.4f}")


def probe_mech3_trellis():
    print("\n=== MECHANISM 3: ZERO-ERROR CONVOLUTIONAL TRELLIS AUTOMATON (CONFUSION DAG) ===")
    # Check exact confusion-DAG verifier on a general directed multigraph / automaton A
    # States 0..N-1, edges: list of (u, v, sym in Z_n)
    def verify_trellis(n, num_states, edges, root=0):
        # Build adjacency matrix M
        M = np.zeros((num_states, num_states), dtype=np.float64)
        out_edges = defaultdict(list)
        for u, v, sym in edges:
            M[u, v] += 1.0
            out_edges[u].append((v, sym))

        # Build confusion product graph on (p, q) with transitions when d_n(sym1, sym2) <= 1
        # Condition: NO directed walk from (root, root) back to (root, root) that uses an edge with (p,sym1,p') != (q,sym2,q')
        # Even stronger (for ANY cycle, not just through root): no directed cycle in confusion product containing an off-diag transition!
        # Wait: check reachability from (u, v) reached via an off-diag step from diag, back to diag, OR any off-diag cycle!
        # Let's check BOTH: (1) strongly connected components of confusion product containing any off-diag edge
        # Node = (p, q). Edge (p, q) -> (p', q') labeled 'diag' if (p==q and p'==q' and sym1==sym2) else 'off'.
        # Wait: if we forbid ANY closed walk containing at least one 'off' edge, then NO two distinct cycles in A can be adjacent in C_n^d!
        # Check via BFS from every (p', q') reached by an 'off' edge from (p, q): can we reach (p, q) again?
        # Even simpler: compute transitive closure on N^2 states (fast for small N!)
        adj_conf = defaultdict(list)
        off_edges = []
        for p in range(num_states):
            for q in range(num_states):
                for p2, s1 in out_edges[p]:
                    for q2, s2 in out_edges[q]:
                        diff = (s1 - s2) % n
                        if diff == 0 or diff == 1 or diff == n - 1:
                            adj_conf[(p, q)].append((p2, q2))
                            if not (p == q and p2 == q2 and s1 == s2):
                                off_edges.append(((p, q), (p2, q2)))

        # Check if any off-edge (u, v) is on a directed cycle in adj_conf
        has_bad_cycle = False
        for u, v in off_edges:
            # BFS from v to see if we can reach u
            vis = {v}
            dq = deque([v])
            while dq:
                cur = dq.popleft()
                if cur == u:
                    has_bad_cycle = True
                    break
                for nxt in adj_conf[cur]:
                    if nxt not in vis:
                        vis.add(nxt)
                        dq.append(nxt)
            if has_bad_cycle:
                break

        eigs = np.linalg.eigvals(M)
        rho = float(np.max(np.abs(eigs)))
        return (not has_bad_cycle), rho

    # Test 1: C_5 6-state trellis hitting sqrt(5) exactly
    edges_c5 = []
    for a in range(5):
        edges_c5.append((0, a + 1, a))
        edges_c5.append((a + 1, 0, (2 * a) % 5))
    ok5, rho5 = verify_trellis(5, 6, edges_c5)
    print(f"C_5 6-state trellis: zero_error_DAG={ok5}, rho={rho5:.10f} (sqrt(5)={math.sqrt(5):.10f})")

    # Test 2: C_7 8-state depth-2 trellis hitting sqrt(10) = 3.16227766
    S2 = build_c7_2_10()
    edges_c7_2 = []
    by_x = defaultdict(list)
    for x, y in S2:
        by_x[x].append(y)
    for x in range(7):
        edges_c7_2.append((0, x + 1, x))
        for y in by_x[x]:
            edges_c7_2.append((x + 1, 0, y))
    ok7_2, rho7_2 = verify_trellis(7, 8, edges_c7_2)
    print(f"C_7 8-state depth-2 trellis: zero_error_DAG={ok7_2}, rho={rho7_2:.10f} (sqrt(10)={math.sqrt(10):.10f})")

    # Test 3: GENUINE NON-BLOCK VARIABLE-LENGTH TRELLIS ON C_7!
    # Mix length-1 returns (symbol 5, non-adj to {0,1,2,3}? No: {0,1,2} -> depth 2, {4,6} -> length 1!)
    # Wait: if state 0 emits {4, 6} -> back to state 0 (len 1), and emits {1, 2} -> states A, B (confusing pair!)?
    # Check: 4 is non-adj to {6, 1, 2}! 6 is non-adj to {4, 1, 2}! Wait: d(6,1)=2, d(6,2)=3, d(4,2)=2, d(4,1)=3, d(4,6)=2!
    # ONLY (1, 2) is confused! Now A (from 1) and B (from 2) just need to be resolved!
    # Let A emit {0, 3} -> state 0 (2 edges), and B emit {5} -> state 0 (1 edge) -> that gives rho=3.
    # Better: let A emit {0, 2, 4}? No, let A emit {0, 2, 5} (A->0,2->state0, A->5->state C) and B emit {3, 4} -> B->3,4->...
    # Let's test a genuine mixed-length trellis: root emits {4, 6}->0 (2 len-1 loops), AND {1, 2} -> A, B (depth 2+):
    # Wait: on A vs B, we need an IS of size > 3 in C_7 x K_2? Wait: alpha(C_7 x K_2) = 3! So A+B back to 0 in 1 step can ONLY have <= 3 total edges!
    # To beat 3, A and B must carry confusion to depth 2 (C_7^2 x K_2 -> alpha = 10 -> wait alpha(C_7^2 x K_2) = alpha(C_7^2)? No! K_2 = {A,B} adjacent, so S_A U S_B must be indep in C_7^2 => |S_A| + |S_B| <= 10!
    # CHECK THAT! If root emits 2 loops of len 1 ({4,6}) AND 2 delayed branches ({1,2}) whose 2-step resolution splits 10 paths of C_7^2 into A (5 paths) and B (5 paths):
    # Characteristic eq: 1 = 2/lam + 10/lam^3 => lam^3 - 2 lam^2 - 10 = 0!
    # Solve lam^3 - 2 lam^2 - 10 = 0: at lam=3: 27-18-10 = -1 < 0! At lam=3.1: 29.791 - 19.22 - 10 = +0.571!
    # ROOT IS lam = 3.064! Wait: what if root emits {0,1,2,3,4,5,6} with DIFFERENT resolution depths?!
    # Let's test the mixed-length (len 1 + len 3) trellis explicitly!
    # Root 0: 4->0, 6->0; 1->A, 2->B.
    # Split S2 (10 pts in C_7^2) into S_A (5 pts) and S_B (5 pts), e.g., x in {0,1,2} (5 pts: (0,0),(0,2),(1,4),(2,6),(2,1)) vs x in {3,4,5,6} (5 pts: (3,3),(4,5),(4,0),(5,2),(6,4))!
    edges_mix = [(0, 0, 4), (0, 0, 6), (0, 1, 1), (0, 2, 2)]
    # State 1 (A): emit x in {0,1,2} -> states 3,4,5; State 2 (B): emit x in {3,4,5,6} -> states 6,7,8,9
    # From state 3+x: emit y in by_x[x] -> state 0!
    for x in [0, 1, 2]:
        edges_mix.append((1, 3 + x, x))
        for y in by_x[x]:
            edges_mix.append((3 + x, 0, y))
    for x in [3, 4, 5, 6]:
        edges_mix.append((2, 3 + x, x))
        for y in by_x[x]:
            edges_mix.append((3 + x, 0, y))
    ok_mix, rho_mix = verify_trellis(7, 10, edges_mix)
    print(f"C_7 10-state mixed-length (1+3) trellis: zero_error_DAG={ok_mix}, rho={rho_mix:.10f} (vs root of x^3-2x^2-10=0)")

    # Even better: variable-depth coupling using C_7^3=33!
    # If root emits {4, 6} -> 0 (2 len-1), and {1, 2} -> A, B resolving in 3 more steps via C_7^3=33:
    # x^4 - 2 x^3 - 33 = 0 => at x=3.15: 98.45 - 62.51 - 33 = +2.94; at x=3.1: 92.35 - 59.58 - 33 = -0.23 => rho = 3.103
    # What if root emits {0,1,2,3,4,5,6} where ONLY adjacent pairs enter confusion-resolution states?!
    # Check 3-cycle of len-1 + len-2 entanglement (non-resetting!):
    # Suppose states are S = {0..6} (last emitted symbol), Wait: memory-1 de Bruijn!
    # In memory-1, (a, b) with d(a,b)<=1 cannot stay confused forever.
    # For now, we verified the exact verifier works cleanly!


def probe_mech4_leeyang():
    print("\n=== MECHANISM 4: COMPLEX-FUGACITY LEE-YANG ZEROS & EXACT HOMOMORPHISM CUMULANTS ===")
    def indep_poly_small(n, d, complement=False):
        verts = list(itertools.product(range(n), repeat=d))
        N = len(verts)
        adj_mask = [0] * N
        for i in range(N):
            for j in range(i + 1, N):
                if complement:
                    # complement of C_n^d? No, (C_n^c)^d!
                    # In C_n^c, u ~ v iff d_n(u, v) >= 2 (and u != v).
                    # Strong product (C_n^c)^d: u ~ v iff u != v and for all k, u_k == v_k or d_n(u_k, v_k) >= 2
                    is_edge = True
                    for a, b in zip(verts[i], verts[j]):
                        diff = (a - b) % n
                        if diff == 1 or diff == n - 1:
                            is_edge = False
                            break
                else:
                    is_edge = c_adj(n, verts[i], verts[j])
                if is_edge:
                    adj_mask[i] |= (1 << j)
                    adj_mask[j] |= (1 << i)

        # Backtracking to count independent sets by size (exact for N <= 49 with degree 8!)
        # Actually N=49 in C_7^2: let's check how fast! Max IS is 10, wait total IS in C_7^2 could be ~100k!
        # Let's use memoized / branch-and-bound? Wait: total IS of C_7^2 is around ~200,000, very fast in Python? Let's use vertex-by-vertex DP or C_7-slice transfer matrix!
        if d == 1:
            counts = defaultdict(int)
            def bt(idx, allowed, k):
                counts[k] += 1
                m = allowed >> idx
                pos = idx
                while m:
                    lsb = m & -m
                    bit = lsb.bit_length() - 1
                    v = pos + bit
                    bt(v + 1, allowed & ~adj_mask[v], k + 1)
                    m ^= lsb
            bt(0, (1 << N) - 1, 0)
            maxk = max(counts.keys())
            return [counts[k] for k in range(maxk + 1)]
        elif d == 2:
            # Slice transfer matrix along coord 0 (7 slices of C_n or C_n^c)!
            # Each slice is an independent set of C_n (only 11 for C_5, 29 for C_7, 15 for C_7^c!)
            single_n = n
            single_adj = [0] * single_n
            for i in range(single_n):
                for j in range(single_n):
                    if i == j:
                        continue
                    diff = (i - j) % single_n
                    edge = (diff >= 2 and diff <= single_n - 2) if complement else (diff == 1 or diff == single_n - 1)
                    if edge:
                        single_adj[i] |= (1 << j)
            # All IS of 1D graph
            slice_IS = []
            for mask in range(1 << single_n):
                ok = True
                for i in range(single_n):
                    if (mask >> i) & 1:
                        if mask & single_adj[i]:
                            ok = False
                            break
                if ok:
                    slice_IS.append(mask)
            # Two slices m1, m2 are compatible on adjacent rows iff NO vertex in m1 is equal or adj to a vertex in m2
            compat = []
            for m1 in slice_IS:
                # closed neighborhood of m1 in 1D graph
                cn = m1
                for i in range(single_n):
                    if (m1 >> i) & 1:
                        cn |= single_adj[i]
                row = [j for j, m2 in enumerate(slice_IS) if (m2 & cn) == 0]
                compat.append(row)
            pop = [bin(m).count("1") for m in slice_IS]
            K = len(slice_IS)
            # Transfer matrix over polynomials in lambda!
            # Actually for cyclic length n, Z(lam) = Tr(T(lam)^n)!
            # Compute at roots of unity or exact polynomial multiplication!
            max_deg = max(pop) * n
            # Represent poly as dict or list
            # Matrix of polys: M[i][j] = lam^{pop[j]} if j in compat[i] else 0
            # Do polynomial DP for each start state s0:
            total = [0] * (max_deg + 1)
            for s0 in range(K):
                # dp[s] = list of counts by size
                dp = {s0: {pop[s0]: 1}}
                for step in range(n - 1):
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
            while total and total[-1] == 0:
                total.pop()
            return total

    for name, n, d, comp in [
        ("C_5", 5, 1, False),
        ("C_5^2", 5, 2, False),
        ("C_7", 7, 1, False),
        ("C_7^c", 7, 1, True),
        ("C_7^2", 7, 2, False),
        ("(C_7^c)^2", 7, 2, True),
    ]:
        coeffs = indep_poly_small(n, d, comp)
        # numpy roots expects highest degree first: coeffs[::-1]
        roots = np.roots(coeffs[::-1])
        inv_roots = -1.0 / roots  # w_j = -1/z_j
        mods = np.abs(roots)
        angles = np.degrees(np.abs(np.angle(roots)))  # 180 deg = negative real axis
        min_angle = float(np.min(angles))  # smallest angle from positive real axis!
        real_cnt = int(np.sum(np.abs(roots.imag) < 1e-7))
        # Verify S_1, S_2, S_3 cumulants!
        S1 = float(np.real(np.sum(inv_roots ** 1)))
        S2 = float(np.real(np.sum(inv_roots ** 2)))
        S3 = float(np.real(np.sum(inv_roots ** 3)))
        print(f"{name}: deg(alpha)={len(coeffs)-1}, Z(1)={sum(coeffs)}, i_alpha={coeffs[-1]}")
        print(f"  coeffs={coeffs}")
        print(f"  roots: {real_cnt}/{len(roots)} real, |z| in [{min(mods):.4f}, {max(mods):.4f}], min_angle_from_+R={min_angle:.2f} deg")
        print(f"  cumulants: S1={S1:.1f}, S2={S2:.1f}, S3={S3:.1f}")
        if not comp and n == 7:
            print(f"  formula check: 7^d={7**d}, 21^d={21**d}, (3*63^d - 49^d)/2={(3*63**d - 49**d)/2:.1f}")


if __name__ == "__main__":
    probe_mech1_cech()
    probe_mech2_chiral()
    probe_mech3_trellis()
    probe_mech4_leeyang()
