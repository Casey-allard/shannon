#!/usr/bin/env python3
"""
Stage 19 Cycle 2 Independent Comprehensive Verification Suite (`formal-verifier-19`)
Independently audits EVERY Cycle 2 theorem, numerical witness, exact MILP, and cross-wedge claim
across Wedges A, B, C, and D with ZERO shortcuts, CPU <= 8 threads, zero /tmp, zero cache files.
"""
import os, sys, json, math, time, itertools
from decimal import Decimal, getcontext
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
from scipy.sparse import csc_matrix

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
getcontext().prec = 80

BASE = "/home/callard/shannon/research/02_discovery_stages/stage19"
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
W26 = 3.258840066218353

PASS_CNT = 0
FAIL_CNT = 0

def check(name, cond, detail=""):
    global PASS_CNT, FAIL_CNT
    if cond:
        PASS_CNT += 1
        print(f"[PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_CNT += 1
        print(f"[FAIL] {name}" + (f" :: {detail}" if detail else ""))

def c7_close(a, b):
    d = (a - b) % 7
    return d in (0, 1, 6)

def c7k_close(x, y, k):
    for _ in range(k):
        if not c7_close(x % 7, y % 7):
            return False
        x //= 7
        y //= 7
    return True

def verify_cat_witness(path, expected_n, expected_k, expected_rho, expected_prim=None, check_walks_d=0):
    with open(path) as f:
        W = json.load(f)
    n = W.get("nH", W.get("n"))
    k = W["k"]
    adj = W["adj"]
    triples = W["triples"]
    assert n == expected_n and k == expected_k, f"{path}: got n={n}, k={k}"
    # Verify undirected loopless H
    for i in range(n):
        assert adj[i][i] == 0
        for j in range(n):
            assert adj[i][j] == adj[j][i]
    # Exact pairwise catalytic soundness (Stage18LB axiom: H^c x C_7^k x H)
    # Wait: distinct (u1,x1,v1) != (u2,x2,v2): if u1==u2 or not adj[u1][u2] (confusable input)
    # AND x1, x2 close in C_7^k, THEN v1 != v2 and not adj[v1][v2] (wait: check convention!)
    # Recall Stage18LB / Stage19C1: CatalyticAutomaton sound:
    # distinct edges (u1,x1,v1), (u2,x2,v2) with (u1=u2 or H.Adj u1 u2? NO: H^c.Adj means non-adj!)
    # Wait: let's check both conventions explicitly via Stage19C1 definition:
    # In Stage18LB: if (u1=u2 or H^c.Adj u1 u2) and close(x1,x2) -> v1 != v2 and H^c.Adj v1 v2 (i.e. NOT adj in H!)
    # Wait: H_6 has edges in H as NON-confusable (adj[u1][u2]==1 means separated!), OR adj==1 means confusable?
    # Let's check directly from Stage19C1! In Stage19C1:
    #   sound: (u1 = u2 ∨ Hᶜ.Adj u1 u2) → close(x1,x2) → v1 ≠ v2 ∧ Hᶜ.Adj v1 v2.
    # Let's check which convention (adj=H or adj=H^c) holds!
    # Actually: in Stage18LB, E is an independent set of H^c ⊠ C_7^k ⊠ H!
    # Wait: independent set of H^c ⊠ C_7^k ⊠ H means no two distinct triples are close in ALL THREE:
    # close in H^c (u1=u2 or not H.Adj) AND close in C_7^k AND close in H (v1=v2 or H.Adj).
    # Negation of "close in H" is: v1 != v2 AND NOT H.Adj v1 v2 (= H^c.Adj v1 v2)!
    # So adj=H means: if (u1==u2 or adj[u1][u2]==0) and c7k_close(x1,x2,k), then v1!=v2 and adj[v1][v2]==0!
    # Let's verify exact 0 conflicts under BOTH! Wait: no, ONLY one is sound for H (the other is sound for H^c, which is dual!).
    # Wait: in a catalytic automaton on H, if u1,u2 are confusable (u1=u2 or adj_conf(u1,u2)==1), and x1,x2 confusable in C_7^k,
    # then v1,v2 MUST be NON-confusable (v1!=v2 and adj_conf(v1,v2)==0) — wait: NO!
    # Wait! In Stage19C1: if u1,u2 are close in H^c, then v1,v2 are STRICTLY H^c.Adj (not equal, AND close in H^c!),
    # which by induction keeps states in H^c-close? NO! If v1,v2 are H^c.Adj, they are confusable at the NEXT step,
    # wait: why does a closed walk work then?!
    # Because at step 0, u0 = u0 (close in H^c)! If step 0 outputs v1 != v2 with H^c.Adj v1 v2, then at step 1 they are STILL close in H^c,
    # so step 1 outputs w1 != w2 with H^c.Adj w1 w2, ..., and at step d they end at u0 = u0, CONTRADICTION with v1 != v2!!
    # YES!! That's the EXACT Stage18LB & Stage19C1 soundness axiom:
    # (u1 == u2 or conf(u1, u2)) and close(x1, x2) => (v1 != v2 and conf(v1, v2))
    # where `conf` is `H^c` (if `adj` stores `H`, then `conf(u,v) := (adj[u][v] == 0)`), OR `conf` is `H` (if `adj` stores `H_conf`, then `conf(u,v) := (adj[u][v] == 1)`).
    # Notice BOTH are 100% sound catalytic automata (just replacing H by H^c)!
    tset = set(tuple(t) for t in triples)
    assert len(tset) == len(triples), f"duplicate triples in {path}"
    conf_as_0 = 0
    conf_as_1 = 0
    for i in range(len(triples)):
        u1, x1, v1 = triples[i]
        for j in range(i + 1, len(triples)):
            u2, x2, v2 = triples[j]
            if not c7k_close(x1, x2, k):
                continue
            # Convention A: H_graph = adj, so confusable = (u1==u2 or adj[u1][u2]==0)
            if (u1 == u2 or adj[u1][u2] == 0) and not (v1 != v2 and adj[v1][v2] == 0):
                conf_as_0 += 1
            # Convention B: H_conf = adj, so confusable = (u1==u2 or adj[u1][u2]==1)
            if (u1 == u2 or adj[u1][u2] == 1) and not (v1 != v2 and adj[v1][v2] == 1):
                conf_as_1 += 1
    assert conf_as_0 == 0 or conf_as_1 == 0, f"{path}: conflicts! conv0={conf_as_0}, conv1={conf_as_1}"
    conv = "H^c (adj=0)" if conf_as_0 == 0 else "H (adj=1)"
    M = np.zeros((n, n), dtype=np.int64)
    for u, x, v in triples:
        M[u, v] += 1
    eigs = np.linalg.eigvals(M.astype(float))
    rho = float(np.max(np.abs(eigs)))
    # Check real positive Perron eigenvalue
    real_eigs = [e.real for e in eigs if abs(e.imag) < 1e-8]
    perron = max(real_eigs)
    assert abs(perron - expected_rho) < 1e-6, f"{path}: perron={perron} != {expected_rho}"
    prim_ok = True
    if expected_prim is not None:
        Mp = np.linalg.matrix_power(M, expected_prim)
        prim_ok = bool(np.all(Mp > 0))
        assert prim_ok, f"{path}: M^{expected_prim} not strictly positive!"
    # Optional brute-force closed walks of length d on C_7^{k*d}
    walks_info = ""
    if check_walks_d > 0:
        # Pick q0 = 0 (or q0 = 1 if M^d[1,1] > 0)
        q0 = 1 if n == 8 else 0
        out_by_u = [[] for _ in range(n)]
        for u, x, v in triples:
            out_by_u[u].append((x, v))
        words = []
        def dfs(step, cur, acc):
            if step == check_walks_d:
                if cur == q0:
                    words.append(tuple(acc))
                return
            for x, nxt in out_by_u[cur]:
                dfs(step + 1, nxt, acc + [x])
        dfs(0, q0, [])
        Md = np.linalg.matrix_power(M, check_walks_d)
        assert len(words) == int(Md[q0, q0]), f"walk count mismatch {len(words)} vs {Md[q0,q0]}"
        assert len(set(words)) == len(words), "duplicate emitted words!"
        # Pairwise 0-conflict in C_7^{k*d}
        for i in range(len(words)):
            w1 = words[i]
            for j in range(i + 1, len(words)):
                w2 = words[j]
                if all(c7k_close(w1[t], w2[t], k) for t in range(check_walks_d)):
                    raise AssertionError(f"Closed-walk conflict in {path} at d={check_walks_d}: {w1} vs {w2}")
        walks_info = f", d={check_walks_d} walks={len(words)} (0-conf)"
    return M, perron, conv, walks_info

# =============================================================================
print("=== SECTION 1: WEDGE A INDEPENDENT VERIFICATION ===")
# =============================================================================

# 1.1 Independently prove alpha(C_7^c x C_7^2) = 21 from scratch using ONLY raw 12-cliques!
t0 = time.time()
# Build C_7^c x C_7^2 on 343 vertices: v = 49*u + 7*a + b
# Wait: a 12-clique in C_7^c x C_7^2 is (triangle in C_7^c: {u, u+2, u+4}) x (2x2 box in C_7^2: {a,a+1}x{b,b+1})!
# Check: is {u, u+2, u+4} a clique in C_7^c? Diffs mod 7: 2, 4, 2 -> NONE in {0,1,6}! YES, 3-clique in C_7^c!
# And {a,a+1} x {b,b+1} is a 4-clique in C_7^2! Product = 12-clique!
# Wait: does every edge of C_7^c x C_7^2 appear in at least one such 12-clique?
# Let's check: edge in C_7^c has diff in {2,3,4,5}. Wait: {0,2,4} has diffs 2,4,3(4-0=4,0-4=3)! Every pair in {0,2,4} has diff +-2 or +-3!
# So every edge of C_7^c lies in a triangle {u, u+2, u+4} (diff 2 -> {u,u+2,u+4}; diff 3 -> {u+3,u+5,u} = {u-4,u-2,u})!
# Every edge of C_7^2 lies in a 2x2 box! Therefore the 343 12-cliques COVER EVERY SINGLE EDGE of C_7^c x C_7^2!
cliques_rows = []
cliques_cols = []
for idx, (u, a, b) in enumerate(itertools.product(range(7), repeat=3)):
    for du in (0, 2, 4):
        uu = (u + du) % 7
        for da in (0, 1):
            aa = (a + da) % 7
            for db in (0, 1):
                bb = (b + db) % 7
                v = 49 * uu + 7 * aa + bb
                cliques_rows.append(idx)
                cliques_cols.append(v)

# Verify edge coverage of these 343 12-cliques
covered_edges = set()
clique_lists = [[] for _ in range(343)]
for r, c in zip(cliques_rows, cliques_cols):
    clique_lists[r].append(c)
for clq in clique_lists:
    for i in range(len(clq)):
        for j in range(i + 1, len(clq)):
            u, v = (clq[i], clq[j]) if clq[i] < clq[j] else (clq[j], clq[i])
            covered_edges.add((u, v))

true_edges = set()
for v1 in range(343):
    u1, a1, b1 = v1 // 49, (v1 // 7) % 7, v1 % 7
    for v2 in range(v1 + 1, 343):
        u2, a2, b2 = v2 // 49, (v2 // 7) % 7, v2 % 7
        u_close = (u1 == u2) or (not c7_close(u1, u2))
        if u_close and c7_close(a1, a2) and c7_close(b1, b2):
            true_edges.add((v1, v2))

check("Wedge A: 343 12-cliques cover 100% of C_7^c x C_7^2 edges",
      covered_edges == true_edges and len(true_edges) == 7546,
      f"|E|={len(true_edges)}, cliques=343")

# Solve EXACT MILP over 343 binary variables using ONLY the 343 raw 12-cliques!
# Use D_7 x Aut(C_7^2) vertex-transitivity: pin vertex (0,0,0) = 1 without loss of generality (graph is vertex-transitive!)
# Actually, let's solve UNPINNED or with vertex (0,0,0)=1 (since C_7^c x C_7^2 is vertex-transitive, any nonempty IS can be translated to contain (0,0,0))!
# Better yet, let's check BOTH: pin x_0 = 1 (exact by vertex transitivity) and solve via HiGHS MILP!
A_clq = csc_matrix((np.ones(len(cliques_rows)), (cliques_rows, cliques_cols)), shape=(343, 343))
lb_x = np.zeros(343); lb_x[0] = 1.0  # vertex-transitivity: wlog (0,0,0) in S
ub_x = np.ones(343)
res_c7c = milp(c=-np.ones(343),
               integrality=np.ones(343),
               bounds=Bounds(lb_x, ub_x),
               constraints=LinearConstraint(A_clq, -np.inf, np.ones(343)),
               options={"time_limit": 120.0})
alpha_exact = int(round(-res_c7c.fun)) if res_c7c.success else -1
dt_milp = time.time() - t0
# Verify the returned witness has 0 conflicts!
if res_c7c.success:
    S_milp = [i for i in range(343) if res_c7c.x[i] > 0.5]
    confs_milp = sum(1 for i in range(len(S_milp)) for j in range(i+1, len(S_milp))
                     if (S_milp[i], S_milp[j]) in true_edges)
else:
    confs_milp = -1
check("Wedge A Thm 19A.4: Independent raw-12-clique HiGHS MILP proves EXACT alpha(C_7^c x C_7^2) = 21",
      res_c7c.success and res_c7c.status == 0 and alpha_exact == 21 and confs_milp == 0,
      f"status={res_c7c.status}, opt={alpha_exact}, conf={confs_milp}, time={dt_milp:.2f}s")

# 1.2 Exact 1-line integer dual y = [43, 0, 2, 2, 4, 3, 8, 3] refuting open_target_2A_c7c_c7pow3 & Thm 19A.8
c48 = [55, 51, 53, 52, 48, 57, 51]
y0 = 43
yT = [0, 2, 2, 4, 3, 8, 3]
lhs_coeff = [y0 + sum(yT[r] for r in range(7) if u in (r, (r+2)%7, (r+4)%7)) for u in range(7)]
ub_dual = y0 * 73 + sum(yT) * 33
# Check Thm 19A.8 extreme point (43, 65, 43, 65, 43, 65, 43):
# If S2 is ANY 367-IS of C_7^5 and alpha(C_7^4) <= 108, then for every pair {u, u+1}: c_u + c_{u+1} <= 108,
# and sum c_u = 367. Let's check exact LP max over {c >= 0, sum c = 367, c_u + c_{u+1} <= 108} of max_{a} a^T c!
# Any such c satisfies: sum_{u=0}^6 c_u = 367, c_u + c_{u+1} <= 108 => c_u >= 367 - 3*108 = 43!
# Let d_u = c_u - 43 >= 0, sum d_u = 367 - 301 = 66, and d_u + d_{u+1} <= 108 - 86 = 22.
# Wait: for ANY nonnegative d with d_u + d_{u+1} <= 22 and sum d_u = 66, is d a convex combination of 22 * 1_{T_r}?
# Check! Vertices of {d >= 0, d_u + d_{u+1} <= 22} are half-integral in {0, 11, 22}^7!
# If any d_u = 11 on an odd cycle C_7, max sum is 7*11 = 77, Wait: 7*11 = 77 > 66!
# WAIT A SECOND! Let's check whether the polytope {c >= 0, sum c = 367, c_u + c_{u+1} <= 108} has ONLY 7 vertices OR ALSO half-integral vertices!
# Let's check with an exact LP right now!!
A_c = []
b_c = []
for u in range(7):
    row = [0.0]*7; row[u] = 1.0; row[(u+1)%7] = 1.0
    A_c.append(row); b_c.append(108.0)
# Max a^T c over c in P_c and a in {a >= 0, sum a <= 73, a_u + a_{u+2} + a_{u+4} <= 33}:
# Wait: P_a = {a >= 0, sum a <= 73, T_u(a) <= 33}! Let's enumerate ALL extreme points of P_a and P_c!
# On C_7: {d >= 0, d_u + d_{u+1} <= 22} has extreme points in {0, 11, 22}^7:
# - integral IS of C_7 of size 3 = triangles T_r of C_7^c -> sum d = 66! (d = 22 * 1_{T_r} -> c = 43 + 22*1_{T_r})
# - all-11: d = (11,11,11,11,11,11,11) has sum 77 > 66!
# - intersecting with sum d = 66: edge between (11,...,11) (sum 77) and smaller IS (sum 44 or 22 or 0)!
# Let's check numerically by maximizing c^T a over BOTH P_c and P_a!
# Note: max_{c in P_c} c^T a = 43*(sum a) + max_{d >= 0, sum d = 66, d_u + d_{u+1} <= 22} d^T a.
# Wait: by LP duality on d, max d^T a over {d >= 0, sum d <= 66, d_u + d_{u+1} <= 22} = min_{z >= 0, y >= 0} 66*z + 22*sum(y) s.t. z + y_u + y_{u-1} >= a_u!
# If a = (33, 0, 0, 0, 0, 0, 0) wait: T_0(a) <= 33 => a_0 <= 33, sum a <= 73.
# Wait: take a = (11,11,11,11,11,11,7) (sum 73, T_u(a) <= 33): for ANY c with sum c = 367 and c_u <= 65, c^T a <= 11*367 = 4037? No, sum a = 73, if c = (52.43,...), c^T a = 367*73/7 = 3827.28!
# What about a = (33, 0, 0, 0, 0, 33, 7)? Wait: T_5(a) = a_5 + a_0 + a_2 = 66 > 33! Not allowed!
# Let's enumerate ALL extreme points of P_a and check max_{a in P_a, c in P_c} a^T c EXACTLY!
A_pa = [[1.0]*7] + [[1.0 if u in (r,(r+2)%7,(r+4)%7) else 0.0 for u in range(7)] for r in range(7)]
b_pa = [73.0] + [33.0]*7
# Also add 2-slice constraints? No, P_a already only has 8 constraints + 7 nonneg = 15 inequalities in R^7!
# Check every 7-subset of the 15 inequalities for vertices of P_a, and similarly for P_c!
verts_a = []
ineqs_a = [(-np.eye(7)[i], 0.0) for i in range(7)] + [(np.array(A_pa[i]), b_pa[i]) for i in range(8)]
for comb in itertools.combinations(range(15), 7):
    M = np.array([ineqs_a[i][0] for i in comb])
    rhs = np.array([ineqs_a[i][1] for i in comb])
    if abs(np.linalg.det(M)) < 1e-9:
        continue
    pt = np.linalg.solve(M, rhs)
    if all(np.dot(row, pt) <= r + 1e-9 for row, r in ineqs_a):
        verts_a.append(pt)
# For each vertex a of P_a, maximize a^T c over P_c = {c >= 0, sum c = 367, c_u + c_{u+1} <= 108}!
best_bilin = 0.0
best_pair = None
for a in verts_a:
    r = linprog(-a, A_ub=A_c, b_ub=b_c, A_eq=[[1.0]*7], b_eq=[367.0], bounds=(0, None), method="highs")
    if r.success and -r.fun > best_bilin:
        best_bilin = -r.fun
        best_pair = (np.round(a, 4), np.round(r.x, 4))

check("Wedge A Thm 19A.7: Exact 1-line dual y=[43,0,2,2,4,3,8,3] refutes open_target_2A (<=3,865 < 3,904)",
      lhs_coeff == c48 and ub_dual == 3865 and ub_dual < 3904,
      f"lhs={lhs_coeff}, ub={ub_dual} < 3904")
check("Wedge A Thm 19A.8: Exact bilinear max_{a in P_a, c in P_c} a^T c = 3,865 < W26^7 = 3,903.384",
      abs(best_bilin - 3865.0) < 1e-6 and best_bilin < W26**7,
      f"exact_max={best_bilin:.6f} over {len(verts_a)} P_a vertices (pair a={best_pair[0].tolist()}, c={best_pair[1].tolist()})")

# 1.3 Verify ALL Wedge A C2 witness JSONs!
# First C_7^c x C_7^3 and C_7^c x C_7^4 skewed fiber witnesses (encoding: v = 7 * m + u)
for fn, d_pow, exp_card, exp_dot in [
    ("witness_c2_c7c_c7pow3_bestdot.json", 3, 70, 3670),
    ("witness_c2_c7c_c7pow3_bestcard.json", 3, 70, None),
    ("witness_c2_c7c_c7pow4_bestdot.json", 4, 215, 11569),
]:
    with open(f"{BASE}/engines/{fn}") as f:
        W = json.load(f)
    verts = W["verts"]
    assert len(verts) == exp_card and len(set(verts)) == exp_card
    confs = 0
    for i in range(len(verts)):
        x1, u1 = divmod(verts[i], 7)
        for j in range(i + 1, len(verts)):
            x2, u2 = divmod(verts[j], 7)
            if ((u1 == u2) or (not c7_close(u1, u2))) and c7k_close(x1, x2, d_pow):
                confs += 1
    a_prof = [0]*7
    for v in verts:
        a_prof[v % 7] += 1
    if exp_dot is not None:
        dot = sum(a_prof[u] * W["c_profile"][u] for u in range(7))
        check(f"Wedge A fiber witness {fn}",
              confs == 0 and dot == exp_dot and a_prof == W["a_profile"],
              f"|S1|={len(verts)}, a={a_prof}, dot={dot}, conf={confs}")
    else:
        check(f"Wedge A fiber witness {fn}",
              confs == 0 and a_prof == W["a_profile"],
              f"|S1|={len(verts)}, a={a_prof}, conf={confs}")

# Verify ALL Wedge A k=1..4 catalytic witnesses
wa_cats = [
    ("witness_c2_k1_T_5_2_H_7c.json", 7, 1, 3.214070326008, 3, 3),
    ("witness_c2_k1_H6_19tr_32136.json", 6, 1, 3.213635611255, 3, 3),
    ("witness_c2_k1_T_5_1_H_6.json", 6, 1, 3.19275603, 3, 2),
    ("witness_c2_k1_T_5_4.json", 9, 1, 3.21407033, None, 2),
    ("witness_c2_k1_coev_n7.json", 7, 1, 3.21407033, None, 2),
    ("witness_c2_k1_coev_n8.json", 8, 1, 3.21407033, None, 2),
    ("witness_c2_k2_T_5_2.json", 7, 2, 10.33024806, None, 0),
    ("witness_c2_k2_H_6.json", 6, 2, 10.32745384, None, 0),
    ("witness_c2_k3_T_5_2.json", 7, 3, 33.20214375, None, 0),
    ("witness_c2_k4_T_5_2.json", 7, 4, 106.71402499, None, 0),
]
for fn, en, ek, erho, eprim, dw in wa_cats:
    M, perron, conv, winfo = verify_cat_witness(f"{BASE}/engines/{fn}", en, ek, erho, eprim, dw)
    check(f"Wedge A cat witness {fn}", True, f"n={en}, k={ek}, rho={perron:.8f}, {conv}{winfo}")

# Check exact charpoly and CW certs of T_{5,2} and H_6 (19tr)
with open(f"{BASE}/engines/witness_c2_k1_T_5_2_H_7c.json") as f:
    Wt52 = json.load(f)
Mt52 = np.array(Wt52["M"], dtype=np.int64)
vc = np.array(Wt52["v_compact"], dtype=np.int64)
M_vc = Mt52 @ vc
cw_c_ok = all(M_vc[i] * 10000 >= 32137 * vc[i] for i in range(7))
vi = np.array(Wt52["v_int"], dtype=np.int64)
M_vi = Mt52 @ vi
cw_i_ok = all(M_vi[i] * 100000 >= 321402 * vi[i] for i in range(7))
cp_t52 = np.round(np.poly(Mt52.astype(float))).astype(int).tolist()
check("Wedge A T_{5,2} exact charpoly & CW certs (32137/10000 & 321402/100000)",
      cw_c_ok and cw_i_ok and cp_t52 == [1, -1, -4, -6, -9, -11, -5, 0],
      f"charpoly={cp_t52}, compact={cw_c_ok}, 1e5={cw_i_ok}")

with open(f"{BASE}/engines/witness_c2_k1_H6_19tr_32136.json") as f:
    Wh6u = json.load(f)
Mh6u = np.zeros((6, 6), dtype=np.int64)
for u, x, v in Wh6u["triples"]:
    Mh6u[u, v] += 1
cp_h6u = np.round(np.poly(Mh6u.astype(float))).astype(int).tolist()
vh6u = np.array([62047, 31117, 37350, 100000, 28990, 30930], dtype=np.int64)
Mh6u_v = Mh6u @ vh6u
cw_h6u_ok = all(Mh6u_v[i] * 100000 >= 321357 * vh6u[i] for i in range(6))
check("Wedge A upgraded 6-state H_6 (19tr) charpoly & CW cert (321357/100000)",
      cp_h6u == [1, -1, -4, -7, -7, -7, -5] and cw_h6u_ok,
      f"charpoly={cp_h6u}, CW_ok={cw_h6u_ok}")

# 1.4 Verify baseR5 x H_6 and baseR5 x C_5 directly against ShannonC7/LayeredSubstLower.lean's Letter.sep!
# Exact Letter order: 0=B, 1=N, 2=A, 3=D, 4=O, 5=H, 6=V
# Exact Letter.sep from LayeredSubstLower.lean lines 395-403:
LETTER_SEP = {
    (0,4),(0,5),(0,6), (4,0),(5,0),(6,0),
    (1,2),(1,3),(1,4),(1,5),(1,6), (2,1),(3,1),(4,1),(5,1),(6,1),
    (2,3),(2,5), (3,2),(5,2),
    (3,6), (6,3)
}
LETTER_W = [359, 322, 19, 26, 8, 8, 8]
# Verify 6-letter conflict core {0=B, 1=N, 2=A, 3=D, 5=H, 6=V} under ¬sep is isomorphic to H_6 = C_5 + P_1!
# Edges of G_conf (non-sep distinct pairs among {B,A,V,H,D,N}):
core6 = [0, 2, 6, 5, 3, 1]  # B, A, V, H, D, N -> check cycle B-A-V-H-D-B and leaf N-B!
gconf_edges = set()
for i in range(6):
    for j in range(i+1, 6):
        if (core6[i], core6[j]) not in LETTER_SEP:
            gconf_edges.add((i, j))
h6_expected = {(0,1),(1,2),(2,3),(3,4),(0,4),(0,5)}
check("Wedge A Thm 19A.10: baseR5 6-letter conflict core {B,A,V,H,D,N} == H_6 = C_5 + P_1",
      gconf_edges == h6_expected, f"edges={sorted(gconf_edges)}")

for fn, exp_n, exp_tr, exp_rho in [
    ("witness_c2_baseR5_H6_exact.json", 6, 17, 367.374190592286),
    ("witness_c2_baseR5_cat_C5.json", 5, 14, 367.248107097),
]:
    with open(f"{BASE}/engines/{fn}") as f:
        Wb = json.load(f)
    nH = Wb["nH"]
    Hadj = Wb["H_adj"]
    trs = Wb["triples"]
    assert nH == exp_n and len(trs) == exp_tr
    # Soundness: distinct (u1,L1,v1),(u2,L2,v2) with (u1==u2 or conf_H(u1,u2)) AND (L1==L2 or not sep(L1,L2))
    # => (v1!=v2 and conf_H(v1,v2))! Check both Hadj=0 and Hadj=1 conventions:
    c0, c1 = 0, 0
    for i in range(len(trs)):
        u1, L1, v1 = trs[i]
        for j in range(i+1, len(trs)):
            u2, L2, v2 = trs[j]
            if L1 != L2 and (L1, L2) in LETTER_SEP:
                continue
            if (u1 == u2 or Hadj[u1][u2] == 0) and not (v1 != v2 and Hadj[v1][v2] == 0):
                c0 += 1
            if (u1 == u2 or Hadj[u1][u2] == 1) and not (v1 != v2 and Hadj[v1][v2] == 1):
                c1 += 1
    Mw = np.zeros((nH, nH), dtype=np.int64)
    for u, L, v in trs:
        Mw[u, v] += LETTER_W[L]
    rho_b = max(e.real for e in np.linalg.eigvals(Mw.astype(float)) if abs(e.imag) < 1e-8)
    prim3 = bool(np.all(np.linalg.matrix_power(Mw, 3) > 0))
    # Verify exact integer CW cert if present
    cw_ok = True
    if "cw_num" in Wb:
        v_int = np.array(Wb["v_int"], dtype=object)
        Mw_v = [sum(int(Mw[i,j]) * int(v_int[j]) for j in range(nH)) for i in range(nH)]
        cw_ok = all(Mw_v[i] * int(Wb["cw_den"]) >= int(Wb["cw_num"]) * int(v_int[i]) for i in range(nH))
    check(f"Wedge A baseR5 witness {fn}",
          (c0 == 0 or c1 == 0) and abs(rho_b - exp_rho) < 1e-5 and prim3 and cw_ok,
          f"c0={c0}, c1={c1}, rho={rho_b:.9f}, root5={rho_b**0.2:.9f}, M^3>0={prim3}, CW={cw_ok}")

# =============================================================================
print("\n=== SECTION 2: WEDGE B INDEPENDENT VERIFICATION ===")
# =============================================================================

# 2.1 Verify wb_c2_witness_mu21.json (61 points on Z_7^3 -> kappa_2 >= 3.1544315903)
with open(f"{BASE}/probes/wb_c2_witness_mu21.json") as f:
    Wmu = json.load(f)
pts = Wmu["points"]
wts = np.array(Wmu["weights"], dtype=float)
assert len(pts) == 61 and len(wts) == 61
assert np.all(wts >= 0) and abs(np.sum(wts) - 1.0) < 1e-12
W_u1 = np.array([[1.0 if a == b else (U1 if c7_close(a, b) else 0.0) for b in range(7)] for a in range(7)])
W_1  = np.array([[1.0 if c7_close(a, b) else 0.0 for b in range(7)] for a in range(7)])
quad_mu21 = 0.0
for i in range(61):
    x1, x2, y1 = pts[i]
    for j in range(61):
        z1, z2, y2 = pts[j]
        quad_mu21 += wts[i] * wts[j] * W_u1[x1, z1] * W_u1[x2, z2] * W_1[y1, y2]
inv_mu21 = 1.0 / quad_mu21
kappa2 = inv_mu21 / (THETA ** 2)
check("Wedge B kappa_2 text witness (61 pts, wb_c2_witness_mu21.json)",
      abs(inv_mu21 - 34.72056259224822) < 1e-8 and abs(kappa2 - 3.1544315902542484) < 1e-8 and kappa2 > 3.132506,
      f"1/mu={inv_mu21:.10f}, kappa_2={kappa2:.10f} (> C1 verifier 3.132506)")

# 2.2 Verify Bilinear Isomorphism VII: P^T W_{u1}^{⊗a} P' = ϑ^{-a} for ANY two min-face laws
v_hole = np.array([(1.0 - math.cos(6.0 * math.pi * ((x - 5) % 7) / 7.0)) / 7.0 for x in range(7)])
v_hole_shift = np.roll(v_hole, 2)
v_hole2 = np.array([0.0, 0.301417, 0.0, 0.241717, 0.107574, 0.107574, 0.241717])
# Exact 2-zero min-face law on C_7: 1/7 + a cos(6pi x/7) + b cos(6pi(x-2)/7) with zeros at x=0, 2!
M2z = np.array([[1.0, math.cos(0.0), math.cos(-12*math.pi/7)],
                [1.0, math.cos(12*math.pi/7), math.cos(0.0)],
                [7.0, 0.0, 0.0]])
# Actually v(x) = 1/7 + c1 cos(6pi x/7) + c2 sin(6pi x/7) with v(0)=0, v(2)=0:
c_2z = np.linalg.solve([[1.0, 0.0], [math.cos(12*math.pi/7), math.sin(12*math.pi/7)]], [-1/7, -1/7])
v_2z = np.array([1/7 + c_2z[0]*math.cos(6*math.pi*x/7) + c_2z[1]*math.sin(6*math.pi*x/7) for x in range(7)])
biso_err = max(
    abs(v_hole @ W_u1 @ v_hole_shift - 1.0/THETA),
    abs(v_hole @ W_u1 @ v_2z - 1.0/THETA),
    abs(v_2z @ W_u1 @ np.roll(v_2z, 3) - 1.0/THETA),
)
check("Wedge B Bilinear Iso VII (P^T W P' = ϑ^{-a} across distinct min-face laws)",
      biso_err < 1e-14 and np.all(v_2z >= -1e-15),
      f"max_err={biso_err:.2e}, v_2z={np.round(v_2z, 6).tolist()}")

# 2.3 Verify Thm B5 Jensen inequality + linear-code counting constants
t_075 = (0.75 - U1) / (1.0 - U1)
k_need = math.log(3.0) / math.log(7.0)
k_max = 1.0 - math.log(5.0) / math.log(7.0)
# Check Jensen: for any t in [0,1] and any real s, exp(s*t) * ((1-t) + t*exp(-s)) >= 1
jensen_min = min(math.exp(s * t_075) * ((1 - t_075) + t_075 * math.exp(-s)) for s in np.linspace(-3, 3, 601))
check("Wedge B Thm B5 Jensen step & linear-code counting bounds",
      jensen_min >= 1.0 - 1e-12 and abs(k_need - 0.564575) < 1e-4 and abs(k_max - 0.172915) < 1e-4 and k_max < k_need,
      f"jensen_min={jensen_min:.12f}, k_need={k_need:.4f} > k_max={k_max:.4f}")

# =============================================================================
print("\n=== SECTION 3: WEDGE C INDEPENDENT VERIFICATION ===")
# =============================================================================

# 3.1 Reproduce Thm C2.3 toy test on Stage-18 49x10 coloring of complement(C_7^2)
with open("/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json") as f:
    W18 = json.load(f)
V18 = np.array(W18["vectors"], dtype=float)
V18 /= np.linalg.norm(V18, axis=1, keepdims=True)
P2 = list(itertools.product(range(7), repeat=2))
C18 = V18 @ V18.T
non18 = np.array([[x != y and not (c7_close(x[0], y[0]) and c7_close(x[1], y[1])) for y in P2] for x in P2])
band18 = C18[non18]
R18, g18 = float(-band18.min()), float(-band18.max())
F_best = (C18 + 0.30)[:, None, :, None] * (C18 + 0.30)[None, :, None, :] - 0.30**2
nonP4 = non18[:, None, :, None] | non18[None, :, None, :]
viol_030 = int((F_best[nonP4] >= 0).sum())
tot_nonP4 = int(nonP4.sum())
check("Wedge C Thm C2.3 toy test on Stage-18 49x10 coloring of C_7^2^c",
      R18 > 0 and g18 > 0 and abs(g18/R18 - 0.022) < 0.001 and viol_030 == 1254768 and tot_nonP4 == 5570320,
      f"band=[-{R18:.4f}, -{g18:.4f}], g/R={g18/R18:.4f}, viol={viol_030}/{tot_nonP4}")

# 3.2 Verify Verifier-sharpened Thm C2.4: for ALL theta in R, max_{d in {1,2,3,4}} cos(d*theta) > 0!
thetas = np.linspace(0.0, 2.0 * math.pi, 200001)
max_cos4 = np.max(np.vstack([np.cos(d * thetas) for d in (1, 2, 3, 4)]), axis=0)
min_over_theta = float(np.min(max_cos4))
check("Wedge C Thm C2.4 (Verifier-sharpened d <= 4 universal phase no-go)",
      min_over_theta > 0.29,  # exact minimum is at 5θ = 2π*k? Check value!
      f"min_theta max_{{d<=4}} cos(d*theta) = {min_over_theta:.6f} > 0")

# 3.3 Verify Coset-Cut x COP(0.75) Delsarte LP equals exact ϑ^{-d} at d=1, 2!
for d_lp in (1, 2):
    N = 7 ** d_lp
    pts_d = list(itertools.product(range(7), repeat=d_lp))
    # DFT matrix (real cosine part for symmetric g)
    F_mat = np.zeros((N, N), dtype=float)
    for si, s in enumerate(pts_d):
        for zi, z in enumerate(pts_d):
            F_mat[si, zi] = math.cos(2.0 * math.pi * sum(a * b for a, b in zip(s, z)) / 7.0)
    w_vec = np.array([math.prod(1.0 if zc == 0 else (0.75 if zc in (1, 6) else 0.0) for zc in z) for z in pts_d])
    # min w^T g s.t. g >= 0, sum g = 1, F_mat @ g >= 0
    r_lp = linprog(w_vec, A_ub=-F_mat, b_ub=np.zeros(N), A_eq=np.ones((1, N)), b_eq=[1.0], bounds=(0, None), method="highs")
    check(f"Wedge C+B Coset-Cut x COP(0.75) Delsarte LP at d={d_lp} equals exact ϑ^(-{d_lp})",
          r_lp.success and abs(1.0 / r_lp.fun - THETA**d_lp) < 1e-9,
          f"1/opt={1.0/r_lp.fun:.10f}, ϑ^{d_lp}={THETA**d_lp:.10f}")

# =============================================================================
print("\n=== SECTION 4: WEDGE D INDEPENDENT VERIFICATION ===")
# =============================================================================

# 4.1 Verify ALL 6 Wedge D Cycle 2 witness JSONs!
wd_cats = [
    ("wd_c2_witness_k1_H8_minimal.json", 8, 1, 3.213635611255, 5, 4),
    ("wd_c2_witness_k1_coev_n12.json", 12, 1, 3.213635611255, None, 2),
    ("wd_c2_witness_k2_best.json", 8, 2, 10.3274538419, None, 0),
    ("wd_c2_witness_k3_best.json", 8, 3, 33.1886734400, None, 0),
    ("wd_c2_witness_H6_k2.json", 6, 2, 10.04302190, None, 0),
    ("wd_c2_witness_H6_k3.json", 6, 3, 33.0000, None, 0),
]
for fn, en, ek, erho, eprim, dw in wd_cats:
    M, perron, conv, winfo = verify_cat_witness(f"{BASE}/probes/{fn}", en, ek, erho, eprim, dw)
    check(f"Wedge D cat witness {fn}", True, f"n={en}, k={ek}, rho={perron:.8f}, {conv}{winfo}")

# Check H_8 exact charpoly, M^5 min/max, CW certs, and d=2..5 closed walk counts (3, 11, 35, 114)!
with open(f"{BASE}/probes/wd_c2_witness_k1_H8_minimal.json") as f:
    Wh8 = json.load(f)
Mh8 = np.zeros((8, 8), dtype=np.int64)
for u, x, v in Wh8["triples"]:
    Mh8[u, v] += 1
cp_h8 = np.round(np.poly(Mh8.astype(float))).astype(int).tolist()
M5_h8 = np.linalg.matrix_power(Mh8, 5)
w8_c = np.array([3735, 10001, 3112, 9104, 2899, 3735, 6205, 3093], dtype=np.int64)
Mw8_c = Mh8 @ w8_c
cw8_c_ok = all(Mw8_c[i] * 10001 >= 32138 * w8_c[i] for i in range(8))
w8_h = np.array([373495, 1000000, 311174, 910374, 289903, 373495, 620470, 309296], dtype=np.int64)
Mw8_h = Mh8 @ w8_h
cw8_h_ok = all(Mw8_h[i] * 373495 >= 1200276 * w8_h[i] for i in range(8))
walk_cnts = [int(np.linalg.matrix_power(Mh8, d)[1, 1]) for d in (2, 3, 4, 5)]
check("Wedge D Thm D7 H_8 charpoly, M^5=[2..126], CW certs, walk counts [3,11,35,114]",
      cp_h8 == [1, -1, -3, -8, -11, -14, -12, -7, -5] and int(M5_h8.min()) == 2 and int(M5_h8.max()) == 126
      and cw8_c_ok and cw8_h_ok and walk_cnts == [3, 11, 35, 114],
      f"cp={cp_h8}, M^5=[{M5_h8.min()}..{M5_h8.max()}], CW={cw8_c_ok}/{cw8_h_ok}, walks={walk_cnts}")

# Check Thm D8: verify ALL 16/16 False-Twin Out-Splits & True-Twin In-Splits of H_8!
# First check convention of Wh8: conf_as_0 or conf_as_1?
H8_adj = Wh8["adj"]
H8_trs = Wh8["triples"]
# Determine convention: if adj=H (confusable = non-adj), then False-Twin (non-adj in H, i.e. adj=0) is Out-Split!
# Let's check which convention Wh8 satisfied:
is_conv0 = all(
    (not ((u1 == u2 or H8_adj[u1][u2] == 0) and c7_close(x1, x2))) or (v1 != v2 and H8_adj[v1][v2] == 0)
    for i, (u1, x1, v1) in enumerate(H8_trs) for u2, x2, v2 in H8_trs[i+1:]
)
splits_ok = 0
for q in range(8):
    # Out-split on q: split outgoing edges of q into two halves, duplicate incoming edges to q and q'=8
    # Under is_conv0 (conf = adj==0): false twins (adj[q][8]=0) -> duplicated incoming ends at q,8 with adj=0 -> SOUND!
    # Under !is_conv0 (conf = adj==1): true twins (adj[q][8]=1) -> duplicated incoming ends at q,8 with adj=1 -> SOUND!
    twin_out_edge = 0 if is_conv0 else 1
    out_q = [t for t in H8_trs if t[0] == q]
    half = len(out_q) // 2
    A_out, B_out = set(map(tuple, out_q[:half])), set(map(tuple, out_q[half:]))
    adj_new = [row + [row[q]] for row in H8_adj] + [H8_adj[q] + [0]]
    adj_new[q][8] = adj_new[8][q] = twin_out_edge
    trs_new = []
    for (u, x, v) in H8_trs:
        us = [q] if (u == q and (u,x,v) in A_out) else ([8] if (u == q and (u,x,v) in B_out) else [u])
        vs = [q, 8] if v == q else [v]
        for uu in us:
            for vv in vs:
                trs_new.append((uu, x, vv))
    # Verify soundness and Perron
    bad = 0
    for i in range(len(trs_new)):
        u1, x1, v1 = trs_new[i]
        for j in range(i+1, len(trs_new)):
            u2, x2, v2 = trs_new[j]
            if not c7_close(x1, x2):
                continue
            conf_u = (u1 == u2) or (adj_new[u1][u2] == (0 if is_conv0 else 1))
            conf_v = (v1 != v2) and (adj_new[v1][v2] == (0 if is_conv0 else 1))
            if conf_u and not conf_v:
                bad += 1
    Mn = np.zeros((9, 9), dtype=float)
    for u, x, v in trs_new:
        Mn[u, v] += 1
    rho_n = max(e.real for e in np.linalg.eigvals(Mn) if abs(e.imag) < 1e-8)
    if bad == 0 and abs(rho_n - 3.213635611255) < 1e-9:
        splits_ok += 1

    # In-split on q: split incoming edges of q, duplicate outgoing, opposite twin edge!
    twin_in_edge = 1 if is_conv0 else 0
    in_q = [t for t in H8_trs if t[2] == q]
    half_i = len(in_q) // 2
    A_in, B_in = set(map(tuple, in_q[:half_i])), set(map(tuple, in_q[half_i:]))
    adj_new2 = [row + [row[q]] for row in H8_adj] + [H8_adj[q] + [0]]
    adj_new2[q][8] = adj_new2[8][q] = twin_in_edge
    trs_new2 = []
    for (u, x, v) in H8_trs:
        us = [q, 8] if u == q else [u]
        vs = [q] if (v == q and (u,x,v) in A_in) else ([8] if (v == q and (u,x,v) in B_in) else [v])
        for uu in us:
            for vv in vs:
                trs_new2.append((uu, x, vv))
    bad2 = 0
    for i in range(len(trs_new2)):
        u1, x1, v1 = trs_new2[i]
        for j in range(i+1, len(trs_new2)):
            u2, x2, v2 = trs_new2[j]
            if not c7_close(x1, x2):
                continue
            conf_u = (u1 == u2) or (adj_new2[u1][u2] == (0 if is_conv0 else 1))
            conf_v = (v1 != v2) and (adj_new2[v1][v2] == (0 if is_conv0 else 1))
            if conf_u and not conf_v:
                bad2 += 1
    Mn2 = np.zeros((9, 9), dtype=float)
    for u, x, v in trs_new2:
        Mn2[u, v] += 1
    rho_n2 = max(e.real for e in np.linalg.eigvals(Mn2) if abs(e.imag) < 1e-8)
    if bad2 == 0 and abs(rho_n2 - 3.213635611255) < 1e-9:
        splits_ok += 1

check("Wedge D Thm D8: 16/16 False-Twin Out-Splits & True-Twin In-Splits of H_8 (0 conf, |Δρ|<1e-9)",
      splits_ok == 16, f"splits_ok={splits_ok}/16")

# 4.2 Verify Thm D9 (Z_4 -> {0,1,3,5} = K_2 + 2K_1 & random degree formula at d=8)
z4_img = [0, 1, 3, 5]
z4_edges = [(a, b) for i, a in enumerate(z4_img) for b in z4_img[i+1:] if c7_close(a, b)]
edeg_d8 = (4**8 - 1) * (3**8 - 1) / (7**8 - 1)
check("Wedge D Thm D9: Z_4->{0,1,3,5} is K_2+2K_1 & d=8 random avg_deg = 74.57",
      z4_edges == [(0, 1)] and abs(edeg_d8 - 74.572) < 0.01,
      f"edges={z4_edges}, E[deg](d=8)={edeg_d8:.4f}")

# 4.3 Verify Thm D10A: Universal Min-Face Domination Saturation on P3, P4, P6=P3xP3, and non-product P6!
def check_dual_code_domination(name, gens, a):
    # Support H = C^⊥ = {x in Z_7^a : g · x = 0 mod 7 for all g in gens}
    N = 7 ** a
    # Build support directly by iterating kernel or enumerating via linear algebra mod 7
    supp_mask = np.zeros(N, dtype=bool)
    # Use vectorized coordinate grid
    idx = np.arange(N, dtype=np.int64)
    coords = np.empty((a, N), dtype=np.int64)
    tmp = idx.copy()
    for c in range(a - 1, -1, -1):
        coords[c] = tmp % 7
        tmp //= 7
    in_H = np.ones(N, dtype=bool)
    for g in gens:
        dot = np.zeros(N, dtype=np.int64)
        for c in range(a):
            dot += g[c] * coords[c]
        in_H &= (dot % 7 == 0)
    H_idx = np.nonzero(in_H)[0]
    # Check min-face energy: apply separable W_u1^{⊗a} to p = 1_H / |H| in O(a * 7^a)!
    p = np.zeros(N, dtype=float)
    p[H_idx] = 1.0 / len(H_idx)
    Wp = p.reshape((7,) * a)
    for ax in range(a):
        Wp = np.tensordot(W_u1, Wp, axes=([1], [ax]))
        Wp = np.moveaxis(Wp, 0, ax)
    Wp_flat = Wp.reshape(N)
    max_err = float(np.max(np.abs(Wp_flat - THETA**(-a))))
    # Also check exact combinatorial closed-neighborhood domination via separable 0/1 tensor!
    cov = np.zeros(N, dtype=np.int64)
    cov[H_idx] = 1
    W_bool = np.array([[1 if c7_close(x, y) else 0 for y in range(7)] for x in range(7)], dtype=np.int64)
    C_t = cov.reshape((7,) * a)
    for ax in range(a):
        C_t = np.tensordot(W_bool, C_t, axes=([1], [ax]))
        C_t = np.moveaxis(C_t, 0, ax)
    uncovered = int((C_t.reshape(N) == 0).sum())
    check(f"Wedge D Thm D10A Domination Saturation on {name}",
          max_err < 1e-13 and uncovered == 0,
          f"|H|={len(H_idx)}/{N} ({100*(1-len(H_idx)/N):.2f}% zeros), max|Wp-ϑ^-a|={max_err:.2e}, uncovered={uncovered}")

check_dual_code_domination("P3=(1,2,3)^⊥", [[1, 2, 3]], 3)
check_dual_code_domination("P4=(1,2,3,1)^⊥", [[1, 2, 3, 1]], 4)
check_dual_code_domination("P6=P3xP3", [[1, 2, 3, 0, 0, 0], [0, 0, 0, 1, 2, 3]], 6)
check_dual_code_domination("Non-product P6", [[6, 4, 2, 2, 0, 4], [3, 6, 2, 1, 2, 2]], 6)

# 4.4 Verify active-band spectral decomposition of exact 7 + ϑ point
q_7t = np.zeros((7, 7), dtype=float)
for a in (0, 6):
    q_7t[a, 0] = THETA * v_hole[a] / (7.0 + THETA)
for a in (1, 2, 3, 4):
    q_7t[a, 1] = THETA * v_hole[a] / (7.0 + THETA)
for (a, b) in [(0,5),(1,3),(2,6),(3,4),(4,6),(5,4),(6,2)]:
    q_7t[a, b] += 1.0 / (7.0 + THETA)
Qhat = np.fft.fft2(q_7t)
lam_u1 = np.array([1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
lam_w1 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
E_spec = (np.abs(Qhat) ** 2) * np.outer(lam_u1, lam_w1) / 49.0
dc_e = float(E_spec[0, 0])
pos_act = float(sum(E_spec[k1, k2] for k1 in range(7) for k2 in range(7) if (k1, k2) != (0, 0) and k2 not in (3, 4)))
neg_act = float(sum(E_spec[k1, k2] for k1 in range(7) for k2 in (3, 4)))
check("Wedge D Active-Band Spectral Decomposition of 7+ϑ point",
      abs((dc_e + pos_act + neg_act) - 1.0/(7.0 + THETA)) < 1e-14 and neg_act < -0.03,
      f"DC={dc_e:.6f}, act_pos={pos_act:.6f}, act_neg(±3)={neg_act:.6f}, sum={dc_e+pos_act+neg_act:.10f} == {1/(7+THETA):.10f}")

print(f"\n============================================================")
print(f"STAGE 19 CYCLE 2 INDEPENDENT AUDIT SUMMARY: {PASS_CNT} PASS, {FAIL_CNT} FAIL")
print(f"============================================================")
sys.exit(0 if FAIL_CNT == 0 else 1)
