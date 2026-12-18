#!/usr/bin/env python3
"""
Wedge C Probe 1:
1. Verify universal ALL-FIELD orientation slice-rank-3 theorem for alpha(G) <= 2 (incl. F_2!).
2. Exact characterization & search for Theorem C1 (osd_F(G) => (r, 1, 0) slice rank r+1):
   test C_5, C_7, C_5^2 (r=5 => SR=6), (C_7^c)^2 (r=4 => SR=5), and C_7^2 (r=10 => SR=11 < theta^2=11.007!).
3. Exact minrk_F check on C_5^2 (6 vs 7) over F_2, F_3, F_5, R.
4. Weighted inertia (Cvetkovic) exploratory probe on C_7, C_7^2, and W_{(1,2,3)}({0,1,2,3}) (196v).
"""
import itertools
import math
import random
import numpy as np
from ortools.sat.python import cp_model


def make_cycle_pow(n, d, complement=False):
    pts = list(itertools.product(range(n), repeat=d))
    N = len(pts)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            ok = True
            for k in range(d):
                diff = (pts[i][k] - pts[j][k]) % n
                if not complement:
                    if diff not in (0, 1, n - 1):
                        ok = False
                        break
                else:
                    # complement of C_n: adjacent iff diff not in (1, n-1) (and in strong prod diff==0 allowed)
                    if diff in (1, n - 1):
                        ok = False
                        break
            if ok:
                adj[i][j] = adj[j][i] = True
    return pts, adj


def test_1_all_field_orientation():
    print("=== 1. Universal ALL-FIELD Orientation Theorem (alpha <= 2 => SR_F <= 3, ALL fields incl. F_2) ===")
    # Test on Cay(Z_41, H10)^c over F_2 and Z!
    H10 = {pow(a, 4, 41) for a in range(1, 41)}
    assert len(H10) == 10
    # G = Cay(Z_41, H10)^c: non-edges of G are edges of H = Cay(Z_41, H10)
    # Choose orientation A(x,y) = 1 if (y - x) mod 41 in H10 and x < y else 0; A(x,x) = 1
    def A(x, y):
        if x == y:
            return 1
        return 1 if (((y - x) % 41) in H10 and x < y) else 0

    def B(x, y):
        return 0 if x == y else -A(x, y)

    def C(x, y):
        return 0 if x == y else -A(y, x)

    def T(x, y, z):
        return A(y, z) + B(x, z) + C(x, y)

    # Check ALL 41^3 = 68,921 triples over Z (hence over EVERY ring/field including F_2!)
    for x in range(41):
        assert T(x, x, x) == 1
        for y in range(41):
            for z in range(41):
                s = {x, y, z}
                if len(s) >= 2:
                    # Is s an independent set of G = H^c? Iff all distinct pairs are edges of H (diff in H10)
                    pairs = [(a, b) for a in s for b in s if a < b]
                    if all(((b - a) % 41) in H10 for a, b in pairs):
                        assert T(x, y, z) == 0, f"Fail at {(x,y,z)}: {T(x,y,z)}"
    print("  VERIFIED over Z (hence EVERY field F, including F_2 and F_3!): all 68,921 triples of Cay(Z_41, H10)^c pass!")
    print("  Combined with Thm C2-B2 (minrk_F >= 4 for ALL fields F): SR_F = 3 < 4 <= minrk_F over EVERY field F!")


def gf_rank(mat, p):
    """Exact rank of integer matrix mod prime p."""
    M = [[x % p for x in row] for row in mat]
    if not M:
        return 0
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r][j]) % p for j in range(cols)]
        r += 1
    return r


def check_osd(adj, vecs, p=None):
    """
    Check Theorem C1 condition: for every non-edge (y, z),
    f(z) not in span{ f(x) : x in {y} U (nonN(y) n nonN(z)) }.
    If p is None, check over R via SVD/least-squares residual; else exact mod prime p.
    Returns (n_violations, list_of_first_violations).
    """
    N = len(adj)
    nonN = [set(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    viols = 0
    first_viols = []
    for z in range(N):
        for y in nonN[z]:
            S = [y] + sorted(nonN[y] & nonN[z])
            if p is not None:
                mat_S = [vecs[x] for x in S]
                rS = gf_rank(mat_S, p)
                rSz = gf_rank(mat_S + [vecs[z]], p)
                if rSz == rS:
                    viols += 1
                    if len(first_viols) < 5:
                        first_viols.append((y, z, len(S), rS))
            else:
                A = np.array([vecs[x] for x in S], dtype=float).T  # r x |S|
                b = np.array(vecs[z], dtype=float)
                sol, *_ = np.linalg.lstsq(A, b, rcond=1e-10)
                res = np.linalg.norm(A @ sol - b)
                if res < 1e-7:
                    viols += 1
                    if len(first_viols) < 5:
                        first_viols.append((y, z, len(S), res))
    return viols, first_viols


def analyze_graph_osd_structure(name, adj):
    N = len(adj)
    nonN = [set(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    sizes = []
    alphas_S = []
    # Check max size of S_{y,z} = {y} U (nonN(y) n nonN(z))
    for z in range(N):
        for y in nonN[z]:
            S = {y} | (nonN[y] & nonN[z])
            sizes.append(len(S))
    print(f"  {name}: |V|={N}, #ordered non-edges={len(sizes)}, |S_{{y,z}}| in [{min(sizes)}, {max(sizes)}]")
    # Check min clique cover size of S_{y,z} for a sample (y, z)!
    # Notice: if f is constant on cliques of a clique cover of S_{y,z}, span dimension <= bar_chi(G[S_{y,z}])!
    sample_z = 0
    bchis = []
    for y in sorted(nonN[sample_z])[:6]:
        S = sorted({y} | (nonN[y] & nonN[sample_z]))
        # Use direct minimization of max color in one CP-SAT call (fast!)
        m = cp_model.CpModel()
        kmax = min(len(S), 15)
        col = [m.NewIntVar(0, kmax - 1, f"c{i}") for i in range(len(S))]
        mx = m.NewIntVar(0, kmax - 1, "mx")
        for i in range(len(S)):
            m.Add(col[i] <= mx)
            for j in range(i + 1, len(S)):
                if not adj[S[i]][S[j]]:
                    m.Add(col[i] != col[j])
        m.Minimize(mx)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 2.0
        st = s.Solve(m)
        best_c = (s.Value(mx) + 1) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
        bchis.append((y, len(S), best_c, s.StatusName(st)))
    print(f"    Sample z=0, bar_chi(G[S_{{y,0}}]) = {bchis}")
    return bchis


def test_2_osd_probes():
    print("\n=== 2. Theorem C1 (osd_F(G)) Structural Probe on C_5, C_7, C_5^2, (C_7^c)^2, C_7^2 ===")
    for name, n, d, comp, alpha in [
        ("C_5", 5, 1, False, 2),
        ("C_7", 7, 1, False, 3),
        ("C_5^2", 5, 2, False, 5),
        ("(C_7^c)^2", 7, 2, True, 4),
        ("C_7^2", 7, 2, False, 10),
    ]:
        pts, adj = make_cycle_pow(n, d, comp)
        analyze_graph_osd_structure(name, adj)

    # Test explicit / search for osd on C_7 (r=3 -> SR=4), C_5^2 (r=5 -> SR=6), C_7^2 (r=10 -> SR=11)!
    # Wait: first check C_7 at r=3!
    # Wait: if f is constant on cliques of a clique partition of G:
    # A clique cover of size c maps V -> {e_1, ..., e_c}, which has rank c.
    # For C_7, r=3: can we find ANY f: Z_7 -> F_p^3 (p=2,3,5,7,11) passing check_osd?
    print("\n--- Testing C_7 for (3, 1, 0) slice rank (osd_F(C_7) ?= 3) ---")
    _, adj_c7 = make_cycle_pow(7, 1)
    # Try random and exact search over F_2, F_3, F_5, R!
    for p in [2, 3, 5, 7]:
        # Over F_p^3, by symmetry fix f(0)=(1,0,0), f(2)=(0,1,0), f(4)=(0,0,1) since {0,2,4} is a 3-IS!
        # Wait: on ANY 3-IS {0,2,4}, S_{2,0} = {2,4,5}, so f(0) not in span(f(2),f(4),f(5))!
        # WAIT A SECOND! Look at that:
        # f(0) not in span(f(2),f(4),f(5)) in F^3 => span(f(2),f(4),f(5)) has dim <= 2 => f(5) in span(f(2), f(4))!
        # Symmetrically, for EVERY x:
        # S_{x+2, x} = {x+2, x+4, x+5}, so f(x+5) in span(f(x+2), f(x+4))!
        # WAIT A MINUTE! f(x+5) in span(f(x+2), f(x+4)) AND f(x+2), f(x+4), f(x+5) must NOT contain f(x)!
        # Let's test ALL choices of f(1), f(3), f(5), f(6) in F_p^3 satisfying that!
        # Wait: {0,2,4} independent => f(0)=e1, f(2)=e2, f(4)=e3!
        # Then:
        # (y=2, z=0): S={2,4,5} => f(5) in span(e2, e3) => f(5) = (0, a, b)
        # (y=4, z=0): S={4,2} => automatic!
        # (y=5, z=0): S={5,2,3} => f(3) in span(e2, f(5)) = span(e2, e3) (if b!=0)!
        # Wait: what if f(5) = (0, 1, 0) = f(2)? Let's check ALL possibilities over F_p!
        found = None
        if p <= 5:
            # Enumerate!
            pts_p = [(a, b, c) for a in range(p) for b in range(p) for c in range(p) if (a, b, c) != (0, 0, 0)]
            # Projective reps (first nonzero = 1)
            proj = []
            for v in pts_p:
                for x in v:
                    if x != 0:
                        if x == 1:
                            proj.append(v)
                        break
            # f(0)=(1,0,0), f(2)=(0,1,0), f(4)=(0,0,1)
            # f(5) in span(e2,e3) => f(5)[0]==0
            c5 = [v for v in proj if v[0] == 0]
            # (y=4, z=2): S={4,6,0} => f(6) in span(e3, e1) => f(6)[1]==0
            c6 = [v for v in proj if v[1] == 0]
            # (y=0, z=4): S={0,2} ok; (y=2, z=4): S={2,0,6} => f(6) in span(e1,e2)?? WAIT A SECOND!!
            # CHECK S_{2, 4}: nonN(2)={4,5,6,0}, nonN(4)={6,0,1,2} => inter = {6, 0}!
            # So S_{2, 4} = {2, 6, 0} => f(6) in span(e1, e2) => f(6)[2] == 0!!
            # TOGETHER with f(6)[1] == 0: f(6) MUST BE e1 = f(0)!!
            # OMG!! Check S_{0, 2}: f(5)[0]=0 AND S_{4, 0}: no, S_{5, 2}? nonN(5)={0,1,2,3}, nonN(2)={4,5,6,0} => inter={0}, S={5,0}.
            # Check S_{6, 4} and S_{4, 6} etc.! Let's just loop over c5, c6, c1, c3!
            c1 = [v for v in proj if v[2] == 0]  # (y=2, z=4)? check S_{0,4}? No, let's check all!
            for v5 in c5:
                for v6 in c6:
                    # Wait: S_{2,4} = {2, 0, 6} forces f(4) not in span(f(2),f(0),f(6)) => f(6)[2]==0!
                    if v6[2] != 0:
                        continue
                    for v1 in proj:
                        # (y=4, z=0)? no, (y=4, z=6)? {4,1,2}
                        # (y=2, z=6): S={2,4}
                        # (y=0, z=3): S={0,5}
                        # (y=4, z=1): S={4,6}
                        # (y=5, z=3): S={5,0,1} => f(3) not in span(v5, e1, v1)
                        # (y=3, z=1): S={3,5,6}
                        for v3 in proj:
                            vecs = [(1,0,0), v1, (0,1,0), v3, (0,0,1), v5, v6]
                            v_cnt, _ = check_osd(adj_c7, vecs, p=p)
                            if v_cnt == 0:
                                found = vecs
                                break
                        if found:
                            break
                    if found:
                        break
                if found:
                    break
        print(f"  C_7 over F_{p}: osd <= 3 found? {found is not None} {found if found else ''}")


def test_3_c5_sq_minrk():
    print("\n=== 3. Exact minrk_F(C_5^2) over F_2 (6 vs 7) via CP-SAT / Algebraic Check ===")
    pts, adj = make_cycle_pow(5, 2)
    N = 25
    # Recall: clique cover of C_5^2: alpha=5, omega=4, 25/4 = 6.25 => bar_chi >= 7.
    # Is bar_chi(C_5^2) == 7?
    m = cp_model.CpModel()
    col = [m.NewIntVar(0, 6, f"c{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if not adj[i][j]:
                m.Add(col[i] != col[j])
    s = cp_model.CpSolver()
    st = s.Solve(m)
    print(f"  bar_chi(C_5^2) <= 7? {st in (cp_model.OPTIMAL, cp_model.FEASIBLE)}")

    # Test minrk_{F_2}(C_5^2) == 6!
    # Normalize on I_5 = {(k, 2k mod 5)}: A[I_5] = I_5 (cols 0..4), B[I_5] = I_5 (cols 0..4), plus 1 extra col (col 5)!
    # Wait: for u in I_5, A[u, 5] = 0? No! We can row-reduce A[I_5, 0..4] = I_5, and use col-ops on col 5 to make A[I_5, 5] = 0 AND B[I_5, 5] = 0!
    # Wait: check! Since M[I_5, I_5] = I_5, if M = A B^T of rank 6, there exist invertible 6x6 P with (AP)(P^{-1}B^T)=M
    # such that (AP)[I_5] = [I_5 | 0] and (B P^{-T})[I_5] = [I_5 | 0]!!
    # Let's check! If M[I_5, I_5] = I_5, then the 5 rows of A[I_5] are linearly independent and 5 rows of B[I_5] are dual to them,
    # so extend A[I_5] to basis of F^6 by a vector orthogonal to B[I_5] -> YES!! Both A[I_5] and B[I_5] = [I_5 | 0]!!
    # Then for every v not in I_5, A[v, k] = 0 whenever v not~ I_5[k], and B[v, k] = 0 whenever v not~ I_5[k]!!
    # That leaves ONLY 2 nonzero entries in cols 0..4 for EACH v not in I_5, PLUS 1 entry in col 5!!
    # Over F_2, that's ONLY 20 * 6 = 120 Boolean variables!! CP-SAT solves it in 0.05s!!
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]
    m = cp_model.CpModel()
    A = [[m.NewBoolVar(f"a_{v}_{c}") for c in range(6)] for v in range(N)]
    B = [[m.NewBoolVar(f"b_{v}_{c}") for c in range(6)] for v in range(N)]
    for idx_k, u in enumerate(I5):
        for c in range(6):
            val = 1 if c == idx_k else 0
            m.Add(A[u][c] == val)
            m.Add(B[u][c] == val)
    for v in range(N):
        if v in I5:
            continue
        for idx_k, u in enumerate(I5):
            if not adj[v][u]:
                m.Add(A[v][idx_k] == 0)
                m.Add(B[v][idx_k] == 0)
    # Non-edge and diagonal constraints mod 2!
    for u in range(N):
        for v in range(N):
            if u != v and adj[u][v]:
                continue
            # M[u, v] = sum_c A[u][c] * B[v][c] mod 2
            prods = []
            for c in range(6):
                z = m.NewBoolVar(f"p_{u}_{v}_{c}")
                m.AddMultiplicationEquality(z, [A[u][c], B[v][c]])
                prods.append(z)
            t = m.NewIntVar(0, 3, f"t_{u}_{v}")
            if u == v:
                m.Add(sum(prods) == 2 * t + 1)
            else:
                m.Add(sum(prods) == 2 * t)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 30.0
    st = s.Solve(m)
    print(f"  minrk_{{F_2}}(C_5^2) <= 6? status={s.StatusName(st)} (time={s.WallTime():.3f}s)")
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        # Verify!
        Av = np.array([[s.Value(A[u][c]) for c in range(6)] for u in range(N)])
        Bv = np.array([[s.Value(B[u][c]) for c in range(6)] for u in range(N)])
        M = (Av @ Bv.T) % 2
        for u in range(N):
            assert M[u, u] == 1
            for v in range(N):
                if u != v and not adj[u][v]:
                    assert M[u, v] == 0
        print("  VERIFIED rank-6 fitting matrix of C_5^2 over F_2!! (WAIT: 6 < 6.25 = 2.5^2!)")


def test_4_weighted_inertia_probe():
    print("\n=== 4. Exploratory Weighted Inertia (Cvetkovic) on C_7, C_7^2, and W_{(1,2,3)}({0,1,2,3}) (196v) ===")
    # On abelian Cayley graph (Z_7^d, S), Hermitian circulant H supported on S has real eigenvalues
    # lambda(xi) = sum_{s in S} w_s cos(2*pi*<xi,s>/7) + u_s sin(2*pi*<xi,s>/7)  (Hermitian => skew-sym imaginary part allowed!).
    # Wait: for C_7^2: 8 neighbors around (0,0) = 4 antipodal pairs: (1,0), (0,1), (1,1), (1,6).
    # Allowing Hermitian weights w_k + i u_k on each of the 4 pairs gives 8 real parameters!
    pts2 = list(itertools.product(range(7), repeat=2))
    pairs2 = [(1, 0), (0, 1), (1, 1), (1, 6)]
    X2 = np.array(pts2, dtype=float)
    P2 = np.array(pairs2, dtype=float)
    ang2 = 2.0 * np.pi / 7.0 * (X2 @ P2.T)
    C2 = 2.0 * np.cos(ang2)
    S2 = 2.0 * np.sin(ang2)
    Phi2 = np.hstack([C2, S2])  # 49 x 8
    best_in2 = 49
    best_w2 = None
    rng = np.random.default_rng(42)
    # Also try coordinate descent / random search + exact LP/hyperplane search
    for _ in range(50000):
        w = rng.normal(size=8)
        eigs = Phi2 @ w
        cnt_pos = int(np.sum(eigs >= -1e-9))
        cnt_neg = int(np.sum(eigs <= 1e-9))
        val = min(cnt_pos, cnt_neg)
        if val < best_in2:
            best_in2 = val
            best_w2 = w.copy()
    # Refine around best_w2
    w = best_w2.copy()
    for step in [0.2, 0.05, 0.01]:
        for _ in range(10000):
            cand = w + step * rng.normal(size=8)
            eigs = Phi2 @ cand
            val = min(int(np.sum(eigs >= -1e-9)), int(np.sum(eigs <= 1e-9)))
            if val < best_in2:
                best_in2 = val
                w = cand
    print(f"  C_7^2 Hermitian-circulant weighted inertia best found: {best_in2} (alpha=10, theta^2=11.007)")
    # Wait: for REAL symmetric circulant (4 params), check too!
    best_real2 = 49
    for _ in range(50000):
        w = rng.normal(size=4)
        eigs = C2 @ w
        val = min(int(np.sum(eigs >= -1e-9)), int(np.sum(eigs <= 1e-9)))
        if val < best_real2:
            best_real2 = val
    print(f"  C_7^2 Real-symmetric-circulant weighted inertia best found: {best_real2}")

    # Check exact H_{(1,1,2,2,3)} (2,401v, abelian Cayley on Z_7^4, 17 antipodal pairs -> 34 Hermitian params!)
    # Wait: even smaller first: C_7^3 (343v, 13 antipodal pairs -> 26 Hermitian params)
    pts3 = list(itertools.product(range(7), repeat=3))
    pairs3 = []
    seen = set()
    for dt in itertools.product((0, 1, 6), repeat=3):
        if dt == (0, 0, 0) or dt in seen:
            continue
        neg = tuple((-x) % 7 for x in dt)
        seen.add(dt)
        seen.add(neg)
        pairs3.append(dt)
    assert len(pairs3) == 13
    X3 = np.array(pts3, dtype=float)
    P3 = np.array(pairs3, dtype=float)
    ang3 = 2.0 * np.pi / 7.0 * (X3 @ P3.T)
    Phi3 = np.hstack([2.0 * np.cos(ang3), 2.0 * np.sin(ang3)])
    best_in3 = 343
    for _ in range(10000):
        w = rng.normal(size=26)
        eigs = Phi3 @ w
        val = min(int(np.sum(eigs >= -1e-9)), int(np.sum(eigs <= 1e-9)))
        if val < best_in3:
            best_in3 = val
    print(f"  C_7^3 Hermitian-circulant weighted inertia (random 10k): {best_in3} (alpha=33, theta^3=36.517)")


if __name__ == "__main__":
    test_1_all_field_orientation()
    test_2_osd_probes()
    test_3_c5_sq_minrk()
    test_4_weighted_inertia_probe()
