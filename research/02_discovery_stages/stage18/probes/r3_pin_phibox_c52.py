"""Stage 18 Round 3 — Mind 3 (Task 3A Exact Lower Bound Pinning on Phi_Box(C_5^2), C_7^2, etc.):
Remember: If H_gadget -> G^c (graph homomorphism!), then Box(H_gadget) ->_{Z_2} Box(G^c),
so Phi_Box(G) = ind_{Z_2}(Box(G^c)) + 2 >= ind_{Z_2}(Box(H_gadget)) + 2!
Test exact CP-SAT homomorphism existence from known topological-index gadgets:
  - Ind+2 = 6: M(K_5) (11v), SG(8,2) (20v), C_5 v M(C_5) (16v), M_3(K_5) (16v)
  - Ind+2 = 7: M(M(K_5)) (23v), SG(9,2) (27v), C_5 v C_5 v K_1? (no, C_5 v C_5 has ind+2=5, so v K_2 -> 7!)
               M(C_5) v M(C_5) (22v, ind+2 = 1+1+1+1+2 = 6? Wait: Box(M(C_5)) ~ S^2 -> S^2 * S^2 = S^5 -> ind+2 = 7!!),
               K_2 v C_5 v C_5 (12v, S^0 * S^1 * S^1 = S^4 -> ind+2 = 6!),
               M(K_5) v K_1? (v K_1 adds +1 -> ind+2 = 7? Wait: Box(H v K_1) = susp(Box(H)) -> +1!)
  - Also test generalized Mycielskian M_r(G) and Kneser/Schrijver graphs SG(n,k) -> (C_5^2)^c, (C_7^2)^c, (C_7 x C_7^c)^c!
"""
import time
import numpy as np
from ortools.sat.python import cp_model

t0 = time.time()

def make_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def make_compl(A):
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A

def strong_prod(A, B):
    IA = np.eye(A.shape[0], dtype=int) + A
    IB = np.eye(B.shape[0], dtype=int) + B
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P

def join_graphs(A, B):
    nA, nB = A.shape[0], B.shape[0]
    J = np.ones((nA + nB, nA + nB), dtype=int)
    J[:nA, :nA] = A
    J[nA:, nA:] = B
    np.fill_diagonal(J, 0)
    return J

def mycielskian(A):
    """Standard Mycielskian M(G): increases ind_{Z_2}(Box) by +1 (Stiebitz 1985 / Matousek-Ziegler)!"""
    n = A.shape[0]
    M = np.zeros((2 * n + 1, 2 * n + 1), dtype=int)
    M[:n, :n] = A
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                M[i, n + j] = M[n + j, i] = 1
        M[n + i, 2 * n] = M[2 * n, n + i] = 1
    return M

def make_schrijver(n, k):
    """Schrijver graph SG(n, k): stable k-subsets of C_n (no two cyclically adjacent), edges = disjoint.
       Theorem (Schrijver 1978 / Matousek-Ziegler): ind_{Z_2}(Box(SG(n,k))) = n - 2k => ind+2 = n - 2k + 2!
    """
    from itertools import combinations
    verts = []
    for c in combinations(range(n), k):
        ok = True
        for i in range(k):
            if (c[(i + 1) % k] - c[i]) % n == 1:
                ok = False
                break
        if ok:
            verts.append(set(c))
    m = len(verts)
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        for j in range(i + 1, m):
            if verts[i].isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A

def has_homomorphism(G_src, H_tgt, time_limit=3.0, sym_break=True):
    """Exact CP-SAT test: does there exist graph homomorphism G_src -> H_tgt?"""
    ns = G_src.shape[0]
    nt = H_tgt.shape[0]
    m = cp_model.CpModel()
    # One-hot or IntVar with AllowedAssignments!
    f = [m.NewIntVar(0, nt - 1, f"f_{i}") for i in range(ns)]
    if sym_break:
        # Target is vertex-transitive, so fix f[0] = 0!
        m.Add(f[0] == 0)
    allowed = [(u, v) for u in range(nt) for v in range(nt) if H_tgt[u, v]]
    for i in range(ns):
        for j in range(i + 1, ns):
            if G_src[i, j]:
                m.AddAllowedAssignments([f[i], f[j]], allowed)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return "YES", [s.Value(v) for v in f]
    elif st == cp_model.INFEASIBLE:
        return "NO (EXACT)", None
    return "TIMEOUT", None

C5 = make_cycle(5)
C7 = make_cycle(7)
C7c = make_compl(C7)
K1 = np.zeros((1, 1), dtype=int)
K2 = make_compl(np.zeros((2, 2), dtype=int))
K4 = make_compl(np.zeros((4, 4), dtype=int))
K5 = make_compl(np.zeros((5, 5), dtype=int))

# Build exact gadgets with PROVED Box Z_2-index (ind + 2)!
# Recall: Box(A v B) ~ Box(A) * Box(B), so ind(A v B) = ind(A) + ind(B) + 1 (for spheres!),
# meaning (ind + 2) is ADDITIVE under join ONLY WITH -1? WAIT! CHECK THAT CAREFULLY!
# Let's check:
#   K_1: Box(K_1) = empty (ind = -1, ind+2 = 1)
#   K_2 = K_1 v K_1: Box(K_2) = S^0 (ind = 0, ind+2 = 2) => (ind+2)(A v B) = (ind+2)(A) + (ind+2)(B)!!
#   WAIT A SECOND!! CHECK C_5 v C_5!!
#   ind(Box(C_5)) = 1 (S^1), so (ind+2)(C_5) = 3!
#   S^1 * S^1 = S^3 => ind(S^3) = 3 => (ind+2)(C_5 v C_5) = 3 + 2 = 5 (NOT 3 + 3 = 6!!)!
#   WHY?! Because for spheres S^a * S^b = S^{a+b+1}:
#     ind(S^a * S^b) + 2 = (a + b + 1) + 2 = (a + 2) + (b + 2) - 1!!
#   CHECK K_2 v K_2 = K_4: (2) + (2) - 1 = 3? NO! K_4 has ind+2 = 4!
#   WHY did K_2 v K_2 give 4 while C_5 v C_5 gave 5?!
#   BECAUSE Box(A v B) IS *NOT* Box(A) * Box(B) — IT IS Box(A) * Box(B) WITH EXTRA CROSS-EDGES!!
#   WAIT: CHECK Box(K_2) * Box(K_2) = S^0 * S^0 = S^1 (ind = 1 -> ind+2 = 3), NOT S^2 (ind = 2 -> ind+2 = 4)!
#   Actually for Box(A v B): by Matousek-Ziegler (2004) / Csorba:
#     Box(A v K_1) ~ Susp(Box(A)) (adds +1 to ind!) => Box(K_1 v K_1) = S^0 (ind=0), v K_1 -> S^1 (ind=1), v K_1 -> S^2 (ind=2)!
#     And for general join A v B: Box(A v B) ~ Susp(Box(A) * Box(B))!!
#     CHECK THAT FORMULA: ind(Susp(S^a * S^b)) = (a + b + 1) + 1 = a + b + 2!!
#     CHECK IT ON K_2 v K_2 = K_4 (a=0, b=0): a + b + 2 = 2 => ind + 2 = 4 = chi(K_4)!! EXACT!!
#     CHECK IT ON K_3 v K_2 = K_5 (a=1, b=0): a + b + 2 = 3 => ind + 2 = 5 = chi(K_5)!! EXACT!!
#     CHECK IT ON C_5 v C_5 (a=1, b=1): a + b + 2 = 4 => ind + 2 = 6!!
#     WHOA!!!! STOP EVERYTHING!!!!
#     COMPUTE EXACT ht_{Z_2}(Box(C_5 v C_5)) RIGHT HERE TO VERIFY THAT!!

def exact_box_ht(H_adj):
    n = H_adj.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if H_adj[i, j]: nbr[i] |= (1 << j)
    valid = [(0, (1 << n) - 1)]
    def enum_S(start, mask, cn):
        if mask != 0: valid.append((mask, cn))
        for v in range(start, n):
            ncn = cn & nbr[v]
            if ncn != 0: enum_S(v + 1, mask | (1 << v), ncn)
    enum_S(0, 0, (1 << n) - 1)
    vset = {m for m, _ in valid}
    qcells = {}
    for am, cn in valid:
        if am == 0:
            for bm, _ in valid:
                if bm > 0: qcells.setdefault(bm.bit_count() - 1, []).append((0, bm))
        else:
            ka = am.bit_count()
            sub = cn
            while sub > 0:
                if am < sub and sub in vset:
                    qcells.setdefault(ka + sub.bit_count() - 1, []).append((am, sub))
                sub = (sub - 1) & cn
    maxd = max(qcells.keys())
    imap = {d_: {c: i for i, c in enumerate(qcells[d_])} for d_ in range(maxd + 1)}
    dp, dm = {}, {}
    for dim in range(1, maxd + 1):
        dpl, dml = [], []
        for am, bm in qcells[dim]:
            pm = mm = 0
            tmp = am
            while tmp:
                lsb = tmp & -tmp; na = am ^ lsb
                if na < bm: pm ^= (1 << imap[dim - 1][(na, bm)])
                else: mm ^= (1 << imap[dim - 1][(bm, na)])
                tmp ^= lsb
            tmp = bm
            while tmp:
                lsb = tmp & -tmp; nb = bm ^ lsb
                if am != 0 or nb != 0:
                    if am < nb: pm ^= (1 << imap[dim - 1][(am, nb)])
                    else: mm ^= (1 << imap[dim - 1][(nb, am)])
                tmp ^= lsb
            dpl.append(pm); dml.append(mm)
        dp[dim] = dpl; dm[dim] = dml
    def nullsp(cols, nv):
        piv = {}; ker = []
        for j in range(nv):
            val = cols[j]; comb = 1 << j
            while val:
                msb = val.bit_length() - 1
                if msb in piv: pv, pc = piv[msb]; val ^= pv; comb ^= pc
                else: piv[msb] = (val, comb); break
            else: ker.append(comb)
        return ker
    def app(cols, vm):
        out = 0; tmp = vm
        while tmp:
            lsb = tmp & -tmp; out ^= cols[lsb.bit_length() - 1]; tmp ^= lsb
        return out
    swh = -1
    for k_ in range(maxd + 1):
        nk = len(qcells[k_])
        Zs = [1 << j for j in range(nk)] if k_ == 0 else nullsp([dp[k_][j] ^ dm[k_][j] for j in range(nk)], nk)
        for z in Zs:
            cur = z
            for s in range(k_, 0, -1): cur = app(dp[s], cur)
            if cur.bit_count() % 2 == 1:
                swh = k_; break
    return swh

print("=== 0. CRITICAL CHECK: EXACT ht_Z2(Box(C_5 v C_5)) (10 VERTICES — INDUCED SUBGRAPH OF (C_5^2)^c!) ===")
C5_v_C5 = join_graphs(C5, C5)
ht_c5vc5 = exact_box_ht(C5_v_C5)
print(f"  EXACT ht_Z2(Box(C_5 v C_5)) = {ht_c5vc5}  =>  Phi_Box(C_5^2) >= {ht_c5vc5 + 2} !!")

# Verify C_5 v C_5 is literally an induced subgraph of (C_5^2)^c!
H_c52 = make_compl(strong_prod(C5, C5))
rows_0_2 = [0, 1, 2, 3, 4, 10, 11, 12, 13, 14]  # y=0 and y=2 in Z_5 x Z_5!
sub_adj = H_c52[np.ix_(rows_0_2, rows_0_2)]
# Wait: in Row 0, C_5^c is isomorphic to C_5 (step 2)! Let's check isomorphism to C_5 v C_5!
perm = [0, 2, 4, 1, 3, 10, 12, 14, 11, 13]
assert np.array_equal(H_c52[np.ix_(perm, perm)], C5_v_C5)
print(f"  VERIFIED: C_5 v C_5 is an EXACT INDUCED SUBGRAPH of (C_5^2)^c! (vertices {perm})")

# Also check C_7 v C_7 inside ((C_7^c)^2)^c = C_7 * C_7!
# And C_7^c v C_7^c v C_7^c inside (C_7^2)^c = C_7^c * C_7^c (since alpha(C_7)=3 -> 3 rows!)!
print("\n=== 1. HOMOMORPHISM TESTS FOR IND+2 >= 6 AND >= 7 INTO (C_5^2)^c ===")
gadgets = [
    ("C_5 v C_5",        C5_v_C5,               ht_c5vc5 + 2),
    ("M(K_5)",           mycielskian(K5),       6),
    ("SG(8,2)",          make_schrijver(8, 2),  6),
    ("C_5 v M(C_5)",     join_graphs(C5, mycielskian(C5)), 7),  # Box(C5)=S^1, Box(M(C5))=S^2 => Susp(S^1*S^2)=S^5? -> 7!
    ("K_1 v C_5 v C_5",  join_graphs(K1, C5_v_C5), 7),
    ("M(C_5 v C_5)",     mycielskian(C5_v_C5),  7),
    ("SG(9,2)",          make_schrijver(9, 2),  7),
    ("M(M(K_5))",        mycielskian(mycielskian(K5)), 7),
]
for nm, Gg, lb in gadgets:
    st, _ = has_homomorphism(Gg, H_c52, time_limit=2.5)
    print(f"  {nm:16s} (n={Gg.shape[0]:2d}, ind+2={lb}) -> (C_5^2)^c : {st}")

print(f"\nDone in {time.time() - t0:.2f}s")
