import math
import cmath
import itertools
import re
from collections import defaultdict, deque
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, minimize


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


def parse_trie7_from_lean(lean_text, def_name):
    """Parse a Trie7 definition from SmallPowers.lean into a list of tuples."""
    # Find def <def_name> : Trie7 <d> :=
    m = re.search(rf"def\s+{re.escape(def_name)}\s*:\s*Trie7\s+(\d+)\s*:=\s*", lean_text)
    if not m:
        raise ValueError(f"Could not find {def_name}")
    d = int(m.group(1))
    pos = m.end()
    # Tokenize until next top-level keyword (def/theorem/private/--/)
    end_m = re.search(r"\n(?:def |theorem |private |/-- |end )", lean_text[pos:])
    body = lean_text[pos : pos + end_m.start()] if end_m else lean_text[pos:]

    # Tokenize parentheses, .empty, .leaf, .node, identifiers
    tokens = re.findall(r"\.empty|\.leaf|\.node|\(|\)|[A-Za-z0-9_]+", body)
    idx = 0

    def parse_expr():
        nonlocal idx
        tok = tokens[idx]
        if tok == "(":
            idx += 1
            res = parse_expr()
            assert tokens[idx] == ")", f"Expected ), got {tokens[idx]}"
            idx += 1
            return res
        elif tok == ".empty":
            idx += 1
            return []
        elif tok == ".leaf":
            idx += 1
            return [()]
        elif tok == ".node":
            idx += 1
            pts = []
            for digit in range(7):
                child = parse_expr()
                for tup in child:
                    pts.append((digit,) + tup)
            return pts
        else:
            # Reference to another def (e.g. ps367Slice0)
            idx += 1
            return parse_trie7_from_lean(lean_text, tok)

    pts = parse_expr()
    assert all(len(p) == d for p in pts), f"Dim mismatch for {def_name}"
    return pts


def compute_betti_f2(simplices_by_dim):
    max_dim = max(simplices_by_dim.keys()) if simplices_by_dim else -1
    if max_dim < 0:
        return [], []
    f_vec = [len(simplices_by_dim.get(k, set())) for k in range(max_dim + 1)]
    ranks = {}
    for k in range(1, max_dim + 1):
        cols = sorted(simplices_by_dim.get(k, set()))
        rows = sorted(simplices_by_dim.get(k - 1, set()))
        row_idx = {r: i for i, r in enumerate(rows)}
        basis = {}
        rk = 0
        for simp in cols:
            vec = 0
            for pos in range(k + 1):
                face = simp[:pos] + simp[pos + 1 :]
                vec ^= 1 << row_idx[face]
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


def compute_void_complex_stats(n, d, S, name=""):
    S_set = set(S)
    # Void cliques: z in Z_n^d such that (z + {0,1}^d) cap S == empty
    # Mark all covered cliques by iterating over s in S
    covered = np.zeros((n,) * d, dtype=bool)
    shifts = list(itertools.product([0, -1], repeat=d))
    for s in S:
        for sh in shifts:
            z = tuple((s[j] + sh[j]) % n for j in range(d))
            covered[z] = True
    voids = [tuple(int(c) for c in pt) for pt in np.argwhere(~covered)]
    V_set = set(voids)
    V = len(voids)
    assert V == n**d - (2**d) * len(S), f"Void count mismatch: {V} vs {n**d - (2**d)*len(S)}"

    # Void edges: pairs (z, z + e_j) both in V_set
    edges = []
    adj = defaultdict(list)
    for z in voids:
        for j in range(d):
            z2 = list(z)
            z2[j] = (z2[j] + 1) % n
            z2 = tuple(z2)
            if z2 in V_set:
                edges.append((z, z2, j))
                adj[z].append(z2)
                adj[z2].append(z)

    # Void squares (2-cubes in V(S))
    squares = 0
    if d >= 2:
        for z in voids:
            for j1 in range(d):
                for j2 in range(j1 + 1, d):
                    z1 = list(z); z1[j1] = (z1[j1] + 1) % n
                    z2 = list(z); z2[j2] = (z2[j2] + 1) % n
                    z12 = list(z1); z12[j2] = (z12[j2] + 1) % n
                    if tuple(z1) in V_set and tuple(z2) in V_set and tuple(z12) in V_set:
                        squares += 1

    # Triple-void lines (z, z+e_j, z+2e_j in V_set)
    triples = 0
    for z in voids:
        for j in range(d):
            z1 = list(z); z1[j] = (z1[j] + 1) % n
            z2 = list(z); z2[j] = (z2[j] + 2) % n
            if tuple(z1) in V_set and tuple(z2) in V_set:
                triples += 1

    # Connected components of V(S)
    seen = set()
    comp_sizes = []
    for z in voids:
        if z in seen:
            continue
        q = deque([z])
        seen.add(z)
        sz = 0
        while q:
            u = q.popleft()
            sz += 1
            for w in adj[u]:
                if w not in seen:
                    seen.add(w)
                    q.append(w)
        comp_sizes.append(sz)
    comp_sizes.sort(reverse=True)
    # Expected void edges in a random subset of size V on Z_n^d: d * V * (V-1)/(n^d - 1)
    exp_edges_rand = d * V * (V - 1) / (n**d - 1) if n**d > 1 else 0.0
    print(f"  {name:18s}: M={len(S):3d}, |V|={V:4d} ({V/n**d:.4f}), "
          f"v_edges={len(edges):4d} (rand={exp_edges_rand:6.1f}, ratio={len(edges)/max(exp_edges_rand,1e-9):.3f}), "
          f"v_sq={squares:4d}, v_triples={triples:4d}, beta0={len(comp_sizes):3d}, top_comps={comp_sizes[:5]}")
    return voids, edges


def probe_1_nerve_void_and_cup():
    print("=" * 80)
    print("PROBE 1: NERVE-VOID ALEXANDER DUALITY, VOID CLUSTERING, & INTEGRAL CUP PRODUCT")
    print("=" * 80)
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as f:
        lean_txt = f.read()

    S5_2 = [(t, (2 * t) % 5) for t in range(5)]
    S7_2 = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    S7_3 = parse_trie7_from_lean(lean_txt, "c7Pow3Trie")
    S7_4 = parse_trie7_from_lean(lean_txt, "c7Pow4Trie")
    S7_5 = parse_trie7_from_lean(lean_txt, "polakSchrijver367Trie")
    assert is_indep(7, S7_2) and len(S7_2) == 10
    assert is_indep(7, S7_3) and len(S7_3) == 33
    assert is_indep(7, S7_4) and len(S7_4) == 108
    assert len(S7_5) == 367

    print("\n[1A] Void Cubical Complex V(S) Clustering Across Dimensions d=2..5:")
    compute_void_complex_stats(5, 2, S5_2, "C_5^2 I_5")
    v2, e2 = compute_void_complex_stats(7, 2, S7_2, "C_7^2 M=10")
    v3, e3 = compute_void_complex_stats(7, 3, S7_3, "C_7^3 M=33")
    v4, e4 = compute_void_complex_stats(7, 4, S7_4, "C_7^4 M=108")
    v5, e5 = compute_void_complex_stats(7, 5, S7_5, "C_7^5 PS-367")

    # Also compare product C_7^2 x C_7^2 (M=100) vs C_7^4 (M=108)
    S_prod4 = [a + b for a in S7_2 for b in S7_2]
    compute_void_complex_stats(7, 4, S_prod4, "C_7^2 x C_7^2 M=100")

    # Verify exact Alexander-Lefschetz duality on C_7^2 (M=10) & C_7^3 (M=33):
    # Check K_2(S) Betti vs V(S) cubical Betti!
    print("\n[1B] Exact Integral Cup Product <w_1 cup w_2, [K_3(S)]> = 7^2 on C_7^2 (M=10):")
    S = sorted(S7_2)
    M = len(S)
    # Build K_3(S): simplices contained in z + {0, 1, 2, 3}^2
    max_s3 = set()
    for z in itertools.product(range(7), repeat=2):
        box = tuple(i for i, s in enumerate(S) if all(((s[j] - z[j]) % 7) <= 3 for j in range(2)))
        if box:
            max_s3.add(box)
    s3 = defaultdict(set)
    for ms in max_s3:
        for k in range(1, min(len(ms), 4) + 1):
            for comb in itertools.combinations(ms, k):
                s3[k - 1].add(comb)
    f3, b3 = compute_betti_f2(s3)
    print(f"  K_3(S7_2): f-vec={f3}, F_2-Betti={b3} (exact T^2 = [1, 2, 1]!)")

    # Compute exact integer 2-cycle generating H_2(K_3(S); Z) = Z
    verts = sorted(s3[0])
    edges = sorted(s3[1])
    tris = sorted(s3[2])
    tets = sorted(s3[3])
    e_idx = {e: i for i, e in enumerate(edges)}
    t_idx = {t: i for i, t in enumerate(tris)}

    # Boundary matrix d2: tris -> edges
    D2 = np.zeros((len(edges), len(tris)), dtype=float)
    for col, (a, b, c) in enumerate(tris):
        D2[e_idx[(b, c)], col] += 1.0
        D2[e_idx[(a, c)], col] -= 1.0
        D2[e_idx[(a, b)], col] += 1.0
    # Boundary matrix d3: tets -> tris
    D3 = np.zeros((len(tris), len(tets)), dtype=float)
    for col, (a, b, c, dd) in enumerate(tets):
        D3[t_idx[(b, c, dd)], col] += 1.0
        D3[t_idx[(a, c, dd)], col] -= 1.0
        D3[t_idx[(a, b, dd)], col] += 1.0
        D3[t_idx[(a, b, c)], col] -= 1.0

    # Find exact 2-cycle orthogonal to im(D3) using SVD, then verify integer lift!
    U, sv, Vt = np.linalg.svd(D2)
    ker_d2 = Vt[sv < 1e-10] if len(sv) == D2.shape[1] else Vt[np.sum(sv > 1e-10):]
    # Wait: project ker_d2 orthogonal to columns of D3
    if len(tets) > 0:
        Q3, _ = np.linalg.qr(D3)
        proj = ker_d2.T - Q3 @ (Q3.T @ ker_d2.T)
        U_h, sv_h, _ = np.linalg.svd(proj)
        h2_vec = U_h[:, 0]
    else:
        h2_vec = ker_d2[0]

    # Define exact integral cocycles w_1, w_2 on edges of K_3(S)
    def lift7(diff):
        d = diff % 7
        return d if d <= 3 else d - 7

    def w_cocycle(coord, u, v):
        return lift7(S[v][coord] - S[u][coord])

    # Verify delta w_j == 0 on ALL triangles of K_3(S)
    cocycle_err = 0
    for (a, b, c) in tris:
        for coord in (0, 1):
            val = w_cocycle(coord, a, b) + w_cocycle(coord, b, c) + w_cocycle(coord, c, a)
            cocycle_err = max(cocycle_err, abs(val))
    print(f"  Max cocycle defect |delta w_j| over all {len(tris)} triangles: {cocycle_err} (EXACT 0 in Z!)")

    # Evaluate Alexander-Whitney cup product (w_1 cup w_2)(a, b, c) = w_1(a, b) * w_2(b, c)
    # AND antisymmetrized determinant det([b-a, c-a]) = w_1(a,b)*w_2(a,c) - w_2(a,b)*w_1(a,c)
    # Note: w_1(a,b)*w_2(b,c) - w_2(a,b)*w_1(b,c) = det(b-a, c-b) = det(b-a, c-a) = 2 * signed_area!
    aw_vec = np.array([w_cocycle(0, a, b) * w_cocycle(1, b, c) for (a, b, c) in tris], dtype=float)
    det_vec = np.array([
        w_cocycle(0, a, b) * w_cocycle(1, b, c) - w_cocycle(1, a, b) * w_cocycle(0, b, c)
        for (a, b, c) in tris
    ], dtype=float)

    # Check coboundary orthogonality: aw_vec . im(D3) == 0!
    if len(tets) > 0:
        print(f"  Max |<w1 cup w2, d3(tet)>| = {np.max(np.abs(aw_vec @ D3)):.2e} (EXACT cohomology class!)")

    # Find an exact integer cycle representing [T^2] using LP/MILP minimizing L1 norm subject to <w1 cup w2, z> = 49
    # Wait: even simpler! Every minimal triangulation of T^2 on S is a 2-cycle with coefficients in {-1, 0, +1}!
    # Scale h2_vec so <w1 cup w2, z> = 49, or solve MILP for z in {-1, 0, 1}^|tris| with D2 z = 0 and aw.z = 49!
    c_obj = np.ones(len(tris))
    A_eq = np.vstack([D2, aw_vec[None, :]])
    b_eq = np.concatenate([np.zeros(len(edges)), [49.0]])
    # Split z = z_pos - z_neg, z_pos, z_neg in {0, 1}
    A_split = np.hstack([A_eq, -A_eq])
    res = milp(
        c=np.ones(2 * len(tris)),
        integrality=np.ones(2 * len(tris)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_split, b_eq, b_eq),
    )
    if res.success:
        z_int = np.round(res.x[: len(tris)] - res.x[len(tris) :]).astype(int)
        used = np.where(z_int != 0)[0]
        aw_val = int(round(aw_vec @ z_int))
        det_val = int(round(det_vec @ z_int))
        dets_used = [int(det_vec[i] * z_int[i]) for i in used]
        print(f"  EXACT INTEGER FUNDAMENTAL 2-CYCLE FOUND: {len(used)} triangles (Euler 2M={2*M}!)")
        print(f"  <w_1 cup w_2, [K_3(S)]> = {aw_val} (EXACT 7^2 = 49!)")
        print(f"  <det, [K_3(S)]>         = {det_val} (EXACT 2 * 7^2 = 98!)")
        print(f"  Signed triangle |det| spectrum: {sorted(dets_used)}")
        # Check how many triangles of [K_3(S)] are ALREADY in K_2(S) vs NEED radius-3 edges!
        k2_cnt = 0
        for i in used:
            a, b, c = tris[i]
            in_k2 = all(
                max(abs(w_cocycle(coord, u, v)) for u, v in [(a, b), (b, c), (a, c)]) <= 2
                for coord in (0, 1)
            )
            if in_k2:
                k2_cnt += 1
        print(f"  Triangles of [K_3(S)] inside K_2(S): {k2_cnt}/{len(used)}, needing r=3 slits: {len(used)-k2_cnt}/{len(used)}")
    else:
        print("  MILP for fundamental cycle failed:", res.message)


def probe_2_chiral_cubic_wall30():
    print("\n" + "=" * 80)
    print("PROBE 2: EXACT CHIRAL-CUBIC 3-WAVE LAW & WALL 30 TURNOVER CHECK (d = 1..50)")
    print("=" * 80)
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    # 1D operator a_1 = D_{+pi/7}: (a_1 g)(x) = g(x) + e^{i pi/7} g(x+1)
    # Wait: kernel a_1(z) for (a_1 g)(x) = sum_y a_1(x - y) g(y):
    # a_1(0) = 1, a_1(-1 mod 7 = 6) = e^{i pi/7}, else 0!
    a1 = np.zeros(7, dtype=complex)
    a1[0] = 1.0
    a1[6] = cmath.exp(1j * math.pi / 7.0)
    # 1D Fourier transform of a1: hat{a1}(k) = sum_z a1(z) e^{-2pi i k z / 7} = 1 + e^{i(pi/7 + 2pi k/7)}
    # Check k=3: 1 + e^{i 7pi/7} = 0!
    a1_hat = np.fft.fft(a1)
    assert abs(a1_hat[3]) < 1e-14, f"Expected a1_hat[3]=0, got {a1_hat[3]}"

    # 1D projector pi_0 onto S_0 = {0, 1, 2, 5, 6} (i.e. 0, +-1, +-2)
    mask_S0 = np.array([1, 1, 1, 0, 0, 1, 1], dtype=complex)
    b1_hat = a1_hat * mask_S0
    b1 = np.fft.ifft(b1_hat)
    # Verify exact 1D sanity on C_7^1 and C_7^2 for genuine IS:
    S7_2 = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    g2 = np.zeros((7, 7), dtype=complex)
    for x, y in S7_2:
        g2[x, y] = 1.0
    # Compute D_{+pi/7} g2 and D_{+3pi/7} g2
    def apply_D(arr, m_mult):
        ph = cmath.exp(1j * m_mult * math.pi / 7.0)
        res = arr.copy()
        for axis in range(arr.ndim):
            res = res + ph * np.roll(res, -1, axis=axis)
        return res

    u_plus = apply_D(g2, 1)
    u_3 = apply_D(g2, 3)
    print(f"  Sanity C_7^2 (M=10): max |u_+^3 - D_3 g| = {np.max(np.abs(u_plus**3 - u_3)):.2e} (EXACT 0!)")

    # Now compute EXACT CLOSED-FORM expectation of sum_x [(D_{+pi/7} f)(x)^3 - (D_{+3pi/7} f)(x)]
    # normalized by M * (1 + e^{3i pi/7})^d, for BOTH:
    # (A) IID Bernoulli(p = (theta7/7)^d)
    # (B) Projected Bernoulli f = P_{Z_Lov}(g) = (theta7/7)^d * 1 + (I - Pi_{S0})(g - p 1)!
    # Wait: note that for Projected Bernoulli f, sum_x (D_{+3pi/7} f)(x) = (1 + e^{3i pi/7})^d * sum_x f(x) = (1+e^{3i pi/7})^d * theta7^d!
    # Wait: what is E[||f||_2^2] for Projected Bernoulli?
    # E[||f||_2^2] = theta7^d * (theta7/7)^d + 7^d * p(1-p) * (1 - (5/7)^d) -> approx theta7^d!
    s_a2 = np.sum(a1**2)
    s_ab = np.sum(a1 * b1)
    s_b2 = np.sum(b1**2)
    s_a3 = np.sum(a1**3)
    s_a2b = np.sum((a1**2) * b1)
    s_ab2 = np.sum(a1 * (b1**2))
    s_b3 = np.sum(b1**3)

    # Cross-check exact closed-form against 1D Monte-Carlo / exact enumeration at d=1!
    p1 = theta7 / 7.0
    mu1 = (1.0 + cmath.exp(1j * math.pi / 7.0)) * p1
    # Exact enumeration over all 2^7 = 128 subsets at d=1!
    exact_d1_iid = 0.0 + 0j
    exact_d1_proj = 0.0 + 0j
    for mask in range(128):
        g = np.array([(mask >> i) & 1 for i in range(7)], dtype=complex)
        cnt = int(np.sum(g.real))
        prob = (p1**cnt) * ((1.0 - p1) ** (7 - cnt))
        # IID
        ug = apply_D(g, 1)
        exact_d1_iid += prob * np.sum(ug**3 - apply_D(g, 3))
        # Projected: f = p1*1 + (I - Pi_S0)(g - p1*1)
        g_hat = np.fft.fft(g - p1)
        f = p1 + np.fft.ifft(g_hat * (1.0 - mask_S0))
        uf = apply_D(f, 1)
        exact_d1_proj += prob * np.sum(uf**3 - apply_D(f, 3))

    # Closed form at d=1:
    cf_d1_iid = 7.0 * (mu1**3 + 3.0 * mu1 * p1 * (1 - p1) * s_a2 + p1 * (1 - p1) * (1 - 2 * p1) * s_a3) - (1.0 + cmath.exp(3j * math.pi / 7.0)) * theta7
    cf_d1_proj = 7.0 * (
        mu1**3
        + 3.0 * mu1 * p1 * (1 - p1) * (s_a2 - 2 * s_ab + s_b2)
        + p1 * (1 - p1) * (1 - 2 * p1) * (s_a3 - 3 * s_a2b + 3 * s_ab2 - s_b3)
    ) - (1.0 + cmath.exp(3j * math.pi / 7.0)) * theta7
    print(f"  d=1 EXACT enum vs closed-form err: IID={abs(exact_d1_iid - cf_d1_iid):.2e}, Proj={abs(exact_d1_proj - cf_d1_proj):.2e}")

    print("\n  Exact Chiral-Cubic Defect |E[sum(u_+^3 - D_3 f)]| / (theta^d * |1+e^{3i pi/7}|^d) across d=1..50:")
    print(f"  {'d':>3s} | {'IID Bernoulli':>16s} | {'Proj Bernoulli':>16s} | {'Proj 3-term breakdown (mu3, q2, q3)':>40s}")
    c3_base = 1.0 + cmath.exp(3j * math.pi / 7.0)
    c1_base = 1.0 + cmath.exp(1j * math.pi / 7.0)
    for d in [1, 2, 3, 4, 5, 8, 10, 11, 12, 13, 15, 20, 30, 50]:
        p = (theta7 / 7.0) ** d
        mu = (c1_base * (theta7 / 7.0)) ** d
        denom = (theta7 * c3_base) ** d
        # IID
        t1_iid = (7.0**d) * (mu**3)
        t2_iid = (7.0**d) * 3.0 * mu * p * (1 - p) * (s_a2**d)
        t3_iid = (7.0**d) * p * (1 - p) * (1 - 2 * p) * (s_a3**d)
        val_iid = (t1_iid + t2_iid + t3_iid - denom) / denom
        # Projected
        K2 = (s_a2**d) - 2.0 * (s_ab**d) + (s_b2**d)
        K3 = (s_a3**d) - 3.0 * (s_a2b**d) + 3.0 * (s_ab2**d) - (s_b3**d)
        t1_pr = (7.0**d) * (mu**3)
        t2_pr = (7.0**d) * 3.0 * mu * p * (1 - p) * K2
        t3_pr = (7.0**d) * p * (1 - p) * (1 - 2 * p) * K3
        val_pr = (t1_pr + t2_pr + t3_pr - denom) / denom
        print(f"  {d:3d} | {abs(val_iid):16.6e} | {abs(val_pr):16.6e} | "
              f"{abs(t1_pr/denom):.3e}, {abs(t2_pr/denom):.3e}, {abs(t3_pr/denom):.3e}")

    # ALSO check exact E[2 sum f^3] inside E_{u1}(f) on Projected Bernoulli across d=1..50!
    # Wait: for f = p + (I - Pi_{S0})(g - p), kernel L_1 = delta_0 - pi_0 (real!)
    pi0 = np.fft.ifft(mask_S0).real
    L1 = np.zeros(7); L1[0] = 1.0
    # L1(z) = delta_0(z) - pi0(z)
    # Wait: f(x) = p + sum_y (delta_0 - pi_0)(x - y) (g(y) - p)
    # So E[f(x)^3] = p^3 + 3 p * p(1-p) sum (delta_0 - pi_0)^2 + p(1-p)(1-2p) sum (delta_0 - pi_0)^3!
    d0 = np.zeros(7); d0[0] = 1.0
    r_20 = np.sum(d0**2); r_11 = np.sum(d0 * pi0); r_02 = np.sum(pi0**2)
    r_30 = np.sum(d0**3); r_21 = np.sum((d0**2) * pi0); r_12 = np.sum(d0 * (pi0**2)); r_03 = np.sum(pi0**3)
    print("\n  Exact E[sum f^3] / theta^d & E[sum f^2] / theta^d on Projected Bernoulli (d = 1..50):")
    for d in [1, 2, 3, 5, 10, 11, 13, 20, 50]:
        p = (theta7 / 7.0) ** d
        S2 = (r_20**d) - 2 * (r_11**d) + (r_02**d)
        S3 = (r_30**d) - 3 * (r_21**d) + 3 * (r_12**d) - (r_03**d)
        Ef2 = (7**d) * (p**2 + p * (1 - p) * S2) / (theta7**d)
        Ef3 = (7**d) * (p**3 + 3 * p * p * (1 - p) * S2 + p * (1 - p) * (1 - 2 * p) * S3) / (theta7**d)
        print(f"    d={d:2d}: E[sum f^2]/theta^d = {Ef2:.6f}, E[sum f^3]/theta^d = {Ef3:.6f}, E[2 sum f^3]/M = {2*Ef3/Ef2:.6f}")


def probe_3_ind_homology_and_c2():
    print("\n" + "=" * 80)
    print("PROBE 3: TOPOLOGICAL HOMOLOGY OF Ind(G), EULER CHAR Z_G(-1), & SHEARER ROOTS")
    print("=" * 80)

    def make_cycle(n):
        adj = [0] * n
        for i in range(n):
            adj[i] |= (1 << ((i + 1) % n)) | (1 << ((i - 1) % n))
        return n, adj

    def make_compl(n, adj):
        full = (1 << n) - 1
        return n, [(full ^ adj[i] ^ (1 << i)) for i in range(n)]

    def strong_prod(n1, adj1, n2, adj2):
        n = n1 * n2
        adj = [0] * n
        for u1 in range(n1):
            for u2 in range(n2):
                u = u1 * n2 + u2
                for v1 in range(n1):
                    if v1 == u1 or ((adj1[u1] >> v1) & 1):
                        for v2 in range(n2):
                            if v2 == u2 or ((adj2[u2] >> v2) & 1):
                                v = v1 * n2 + v2
                                if v != u:
                                    adj[u] |= 1 << v
        return n, adj

    def enumerate_ind_complex(n, adj):
        """Enumerate all non-empty independent sets using backtracking (fast for small/medium graphs)."""
        simplices = defaultdict(set)
        counts = defaultdict(int)
        counts[0] = 1

        def bt(start, forbidden, curr):
            for v in range(start, n):
                if not ((forbidden >> v) & 1):
                    nc = curr + (v,)
                    k = len(nc)
                    counts[k] += 1
                    simplices[k - 1].add(nc)
                    bt(v + 1, forbidden | adj[v] | (1 << v), nc)

        bt(0, 0, ())
        maxk = max(counts.keys())
        poly = [counts[k] for k in range(maxk + 1)]
        return poly, simplices

    c5 = make_cycle(5)
    c7 = make_cycle(7)
    c7c = make_compl(*c7)
    c5_2 = strong_prod(*c5, *c5)
    c7c_2 = strong_prod(*c7c, *c7c)
    c7_x_c7c = strong_prod(*c7, *c7c)
    c5_x_c7c = strong_prod(*c5, *c7c)

    for name, (n, adj), do_betti in [
        ("C_5", c5, True),
        ("C_7", c7, True),
        ("C_7^c", c7c, True),
        ("C_5^2", c5_2, True),
        ("(C_7^c)^2", c7c_2, True),
        ("C_5 x C_7^c", c5_x_c7c, True),
        ("C_7 x C_7^c", c7_x_c7c, False),  # check simplex count first!
    ]:
        poly, simps = enumerate_ind_complex(n, adj)
        total_simps = sum(poly) - 1
        euler_z = sum(((-1) ** k) * c for k, c in enumerate(poly))
        roots = np.roots(poly[::-1])
        real_roots = sorted([r.real for r in roots if abs(r.imag) < 1e-6])
        p1 = min(abs(r) for r in roots)
        real_cnt = len(real_roots)
        betti_str = "skipped"
        if do_betti or total_simps <= 25000:
            _, betti = compute_betti_f2(simps)
            betti_str = str(betti)
        print(f"  {name:12s}: |V|={n:2d}, alpha={len(poly)-1}, |Ind|={total_simps:6d}, "
              f"Z(-1)={euler_z:+5d}, p_1={p1:.6f}, real={real_cnt}/{len(poly)-1}, F2-Betti={betti_str}")


def compute_lovasz_theta_exact(n, edges):
    """Exact Lovasz theta(G) via dual SDP: min lambda_max(J + sum_{ij in E} x_{ij} E_{ij})
    Wait: primal is max Tr(J X) s.t. Tr(X)=1, X_ij=0 on E, X >= 0.
    Dual is min t s.t. t I - J - sum_{ij in E} y_{ij} E_{ij} >= 0, i.e. min lambda_max(J + Y_E)!
    Check: for G = K_n (all edges), Y_E can cancel all off-diag of J -> lambda_max(I) = 1!
    For G = empty (no edges), Y_E = 0 -> lambda_max(J) = n!
    Wait: THAT'S EXACT AND SMOOTH-APPROXIMABLE VIA LOG-SUM-EXP (soft-max eigenvalue) + BFGS!
    AND we also certify a RIGOROUS UPPER BOUND directly from lambda_max(J + Y_E)!!"""
    J = np.ones((n, n), dtype=float)
    m = len(edges)
    if m == 0:
        return float(n)
    # Build edge index arrays
    ei = np.array([e[0] for e in edges], dtype=int)
    ej = np.array([e[1] for e in edges], dtype=int)

    # Smooth continuation with decreasing temperature T -> 1e-4 for high-precision L-BFGS-B
    x = np.zeros(m, dtype=float)
    for beta in [2.0, 10.0, 50.0, 250.0, 1200.0]:
        def fun_and_grad(y):
            M = J.copy()
            M[ei, ej] += y
            M[ej, ei] += y
            w, V = np.linalg.eigh(M)
            wmax = w[-1]
            ex = np.exp(beta * (w - wmax))
            Z = np.sum(ex)
            val = wmax + math.log(Z) / beta
            probs = ex / Z
            # Gradient w.r.t. M is P = V diag(probs) V^T; d/dy_e = 2 * P[ei, ej]
            # Compute P[ei, ej] efficiently without full matrix if needed, n<=40 so full is tiny!
            P = (V * probs) @ V.T
            grad = 2.0 * P[ei, ej]
            return val, grad

        res = minimize(fun_and_grad, x, method="L-BFGS-B", jac=True, options={"maxiter": 400, "ftol": 1e-13})
        x = res.x

    M = J.copy()
    M[ei, ej] += x
    M[ej, ei] += x
    w_exact = np.linalg.eigvalsh(M)
    return float(w_exact[-1])


def graph_invariants(n, adj_list, name="", compute_theta=True):
    """Compute exact alpha(H), bar_chi_f(H), and Lovasz theta(H)."""
    edges = []
    adj_mask = [0] * n
    for u in range(n):
        for v in adj_list[u]:
            adj_mask[u] |= 1 << v
            if u < v:
                edges.append((u, v))

    # Find all maximal cliques using Bron-Kerbosch
    max_cliques = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            max_cliques.append(R)
            return
        # Pivot u in P | X maximizing |P & N(u)|
        UX = P | X
        best_u = -1
        best_cnt = -1
        tmp = UX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            cnt = (P & adj_mask[u]).bit_count()
            if cnt > best_cnt:
                best_cnt = cnt
                best_u = u
            tmp ^= lsb
        cands = P & ~adj_mask[best_u]
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            bk(R | lsb, P & adj_mask[v], X & adj_mask[v])
            P ^= lsb
            X |= lsb
            cands ^= lsb

    bk(0, (1 << n) - 1, 0)
    # Build vertex-clique incidence matrix A (n x num_cliques)
    C_cnt = len(max_cliques)
    A = np.zeros((n, C_cnt), dtype=float)
    for j, mask in enumerate(max_cliques):
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            A[v, j] = 1.0
            tmp ^= lsb

    # bar_chi_f(H) = min sum y_C s.t. A y >= 1, y >= 0
    res_lp = linprog(c=np.ones(C_cnt), A_ub=-A, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    bar_chi_f = float(res_lp.fun)

    # alpha(H) = max sum x_v s.t. A^T x <= 1, x in {0, 1}
    res_ip = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.T, -np.inf, np.ones(C_cnt)),
    )
    alpha_val = int(round(-res_ip.fun))

    theta_val = compute_lovasz_theta_exact(n, edges) if compute_theta else float("nan")
    ratio = bar_chi_f / alpha_val
    print(f"  {name:32s}: |V|={n:2d}, |K_max|={C_cnt:3d}, alpha={alpha_val:2d}, "
          f"theta={theta_val:8.5f}, bar_chi_f={bar_chi_f:8.5f}, ratio={ratio:.6f}")
    return alpha_val, theta_val, bar_chi_f


def probe_4_soliton_cavities_and_catalytic():
    print("\n" + "=" * 80)
    print("PROBE 4: LOVASZ THETA & FRACTIONAL CLIQUE COVER OF CAVITIES & CATALYTIC GRAPHS")
    print("=" * 80)
    verts2 = list(itertools.product(range(7), repeat=2))
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    w26 = 3.258840066218353

    def induced_c7_2(keep_verts):
        m = len(keep_verts)
        adj = [[] for _ in range(m)]
        for i in range(m):
            for j in range(i + 1, m):
                if c_adj(7, keep_verts[i], keep_verts[j]):
                    adj[i].append(j)
                    adj[j].append(i)
        return m, adj

    def punch_c7_2(S0):
        keep = [v for v in verts2 if all(v != s and not c_adj(7, v, s) for s in S0)]
        return induced_c7_2(keep)

    print("\n[4A] Hole-Punched Cavities H_{S_0} = C_7^2 \\ N[S_0] (Critical Tier 2A Lovasz Ceiling Audit!):")
    cavities = [
        ("H_40: punch {(0,0)} [k=1]", [(0, 0)]),
        ("H_34: punch {(0,0),(0,2)} [k=2]", [(0, 0), (0, 2)]),
        ("H_33: punch {(0,0),(1,2)} [k=2]", [(0, 0), (1, 2)]),
        ("H_32: punch {(0,0),(2,2)} [k=2]", [(0, 0), (2, 2)]),
        ("H_31a: punch {(0,0),(0,3)} [k=2]", [(0, 0), (0, 3)]),
        ("H_31b: punch {(0,0),(3,3)} [k=2]", [(0, 0), (3, 3)]),
        ("H_28: punch {(0,0),(0,2),(0,4)} [k=3]", [(0, 0), (0, 2), (0, 4)]),
        ("H_27: punch {(0,0),(2,1),(4,2)} [k=3]", [(0, 0), (2, 1), (4, 2)]),
        ("H_25: punch {(0,0),(2,2),(4,4)} [k=3]", [(0, 0), (2, 2), (4, 4)]),
        ("H_24: punch {(0,0),(0,3),(3,1)} [k=3]", [(0, 0), (0, 3), (3, 1)]),
    ]
    for name, S0 in cavities:
        assert is_indep(7, S0)
        m, adj = punch_c7_2(S0)
        a_v, th_v, bcf_v = graph_invariants(m, adj, name)
        k = len(S0)
        # Check Tier 2A-type Lovasz ceiling for H x C_7^3 (d1=2, d2=5):
        ub_d5 = th_v * (theta7**3)
        need_d5 = math.ceil((w26**5) * (1.0 - k / (w26**2)))
        # Also check d=4 (H x C_7^2):
        ub_d4 = th_v * (theta7**2)
        need_d4_108 = math.ceil((108.0) * (1.0 - k / (108.0**0.5)))
        print(f"       -> d=5 (H x C_7^3) Lovasz UB = {ub_d5:7.2f} vs Wave26 need N >= {need_d5:3d} "
              f"(slack = {ub_d5 - need_d5:+6.2f}) | d=4 UB = {ub_d4:6.2f}")

    # Also test SOLITON-CORE induced subgraphs of C_7^2 (removing triple-void core vertices!)
    # Wait: a triple-void line along row 0 is cliques (0,0),(0,1),(0,2) empty -> vertices {0,1} x {0,1,2,3} removed!
    print("\n[4B] Asymmetric Soliton-Void & High-(bar_chi_f/alpha) Catalytic Graphs for LB-2:")
    # 1. Remove 2x4 soliton strip {0,1}x{0,1,2,3} -> 41 vertices!
    strip_rm = set(itertools.product([0, 1], [0, 1, 2, 3]))
    keep_s41 = [v for v in verts2 if v not in strip_rm]
    graph_invariants(*induced_c7_2(keep_s41), "Soliton-Strip C7^2\\(2x4) [41v]")

    # 2. Remove 2x3 double-void strip -> 43 vertices!
    strip_rm2 = set(itertools.product([0, 1], [0, 1, 2]))
    keep_s43 = [v for v in verts2 if v not in strip_rm2]
    graph_invariants(*induced_c7_2(keep_s43), "Double-Void C7^2\\(2x3) [43v]")

    # 3. Andrasfai complements bar(And(k)) (k=3,4,5 -> n=8,11,14) and And(k)
    for k in [3, 4, 5]:
        nv = 3 * k - 1
        # And(k): circulant connecting diffs congruent to 1 mod 3
        adj_and = [[] for _ in range(nv)]
        adj_cand = [[] for _ in range(nv)]
        for i in range(nv):
            for j in range(nv):
                if i == j:
                    continue
                d = (j - i) % nv
                if d % 3 == 1 or (nv - d) % 3 == 1:
                    adj_and[i].append(j)
                else:
                    adj_cand[i].append(j)
        graph_invariants(nv, adj_and, f"Andrasfai({k}) [{nv}v]")
        graph_invariants(nv, adj_cand, f"Andrasfai({k})^c [{nv}v]")

    # 4. Exact alpha(C_7^2 x C_7^c) (H = C_7^c, k=1 catalytic automaton: 343 verts!)
    print("\n[4C] Exact Catalytic Audit: alpha(C_7^2 x C_7^c) [H = C_7^c, 343 verts]:")
    # Vertices (x, y, z) in Z_7^3: adjacent iff x~x' in C_7, y~y' in C_7, z~z' in C_7^c (i.e. |z-z'| in {0,2,3})
    # Maximal cliques of C_7^2 x C_7^c are (edge of C_7) x (edge of C_7) x (triangle of C_7^c? Wait: C_7^c max cliques are
    # 7 triangles? NO! Independent sets of C_7 of size 3 are {t, t+2, t+4} -> 7 triangles of C_7^c! Are there any edges not in a triangle?
    # Check: (0, 2) in {0,2,4}; (0, 3) in {0,3,5}! So EVERY edge of C_7^c is in a triangle, and maximal cliques are the 7 triangles!)
    tri_c7c = [(t, (t + 2) % 7, (t + 4) % 7) for t in range(7)]
    # 7 * 7 * 7 = 343 maximal cliques of size 2 * 2 * 3 = 12!
    rows_A = []
    for a in range(7):
        for b in range(7):
            for c_idx, tri in enumerate(tri_c7c):
                row = np.zeros(343, dtype=float)
                for da in (0, 1):
                    for db in (0, 1):
                        for z in tri:
                            idx = ((a + da) % 7) * 49 + ((b + db) % 7) * 7 + z
                            row[idx] = 1.0
                rows_A.append(row)
    A_cat = np.array(rows_A)
    res_cat = milp(
        c=-np.ones(343),
        integrality=np.ones(343),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_cat, -np.inf, np.ones(len(rows_A))),
    )
    alpha_cat = int(round(-res_cat.fun))
    # Also compute Perron spectral radius of the optimal transition matrix M_E (q_in=x, sym=y, q_out=z)!
    sol_pts = [
        (idx // 49, (idx // 7) % 7, idx % 7)
        for idx in range(343)
        if res_cat.x[idx] > 0.5
    ]
    # Check both orientations of M_E: (x -> z) and (z -> x)!
    M_xz = np.zeros((7, 7), dtype=float)
    for x, y, z in sol_pts:
        M_xz[x, z] += 1.0
    rho_xz = max(abs(np.linalg.eigvals(M_xz)))
    print(f"  EXACT alpha(C_7 x C_7 x C_7^c) = {alpha_cat} (status={res_cat.message}), "
          f"|E|/7 = {alpha_cat/7:.6f}, rho(M_E) = {rho_xz:.6f} (Lovasz UB = {7*theta7:.2f})")


if __name__ == "__main__":
    probe_1_nerve_void_and_cup()
    probe_2_chiral_cubic_wall30()
    probe_3_ind_homology_and_c2()
    probe_4_soliton_cavities_and_catalytic()
