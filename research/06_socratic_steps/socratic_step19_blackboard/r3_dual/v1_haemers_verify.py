"""v1: zero-shared-code verification of Theorem D1 (fractional Haemers = fractional clique cover on the
baseR5 letter graphs and on G678 / G710), plus calibration of the dimension lemma.

(a) Exact-rational two-line certificates  t >= |w|/2  for Q, H6, R, merged pentagon, and C5[q] in general.
(b) Exact upper bounds: explicit integral clique covers (edges/vertices) of the same total.
(c) Independent re-implementation of the full dimension-lemma LP with cvxpy+CLARABEL (bitmask enumeration),
    calibrated on C5 (2.5), C7 (3.5 = H_f(C7), Lean fracHaemers_oddCycle), Haemers G27 (must be <= 7).
(d) G710 atoms from the raw baseR5 letter sets: atoms independent, non-adjacent atoms edge-free,
    merge to R = pent(327,26,8,8,19)+pendant 290, so R[w] <= G678 (G678 is a spanning subgraph of R[w]);
    perfect matching of G678 (clique cover 339) via HiGHS matching MILP.
"""
import itertools, json, sys
from fractions import Fraction as Fr
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

# ---------------------------------------------------------------- (a) + (b)
def cert(name, letters, edges, w, uA, IA, uV, IV, apex, cover):
    adj = {frozenset(e) for e in edges}
    nb = lambda x: {y for y in letters if frozenset((x, y)) in adj}
    ind = lambda S: all(frozenset((a, b)) not in adj for a, b in itertools.combinations(S, 2))
    # inequality 1: u=uA, independent IA, IA cap N(uA) = {apex}; inequality 2 likewise for uV
    assert ind(IA) and ind(IV) and uA not in IA and uV not in IV
    assert set(IA) & nb(uA) == {apex} and set(IV) & nb(uV) == {apex}
    # cap at apex: uA, uV are non-adjacent neighbours of apex
    assert uA in nb(apex) and uV in nb(apex) and frozenset((uA, uV)) not in adj
    lhs = Fr(w[uA] + sum(w[v] for v in IA) + w[uV] + sum(w[v] for v in IV) - w[apex], 2)
    tot = Fr(sum(w.values()), 2)
    # (b) integral clique cover: dict edge/vertex -> multiplicity, must cover every letter w times
    cov = {x: 0 for x in letters}
    for cl, m in cover.items():
        assert len(cl) == 1 or frozenset(cl) in adj
        for x in cl:
            cov[x] += m
    assert all(cov[x] >= w[x] for x in letters), cov
    ub = sum(cover.values())
    print(f"  {name}: certificate gives H_f >= {lhs}  (=|w|/2 = {tot});  integral clique cover = {ub}")
    assert lhs == tot == ub
    return lhs

print("(a)+(b) exact certificates")
L5 = ["B", "A", "V", "H", "D"]; P5 = [("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B")]
cert("Q", L5, P5, dict(B=37, A=19, V=8, H=8, D=26), "B", ["A", "H"], "V", ["A", "D"], "A",
     {("B", "A"): 15, ("A", "V"): 4, ("V", "H"): 4, ("H", "D"): 4, ("D", "B"): 22})
L6 = L5 + ["N"]; P6 = P5 + [("B", "N")]
cert("H6", L6, P6, dict(B=359, A=19, V=8, H=8, D=26, N=322), "B", ["A", "H"], "V", ["A", "D", "N"], "A",
     {("B", "N"): 322, ("B", "A"): 15, ("A", "V"): 4, ("V", "H"): 4, ("H", "D"): 4, ("D", "B"): 22})
cert("R", L6, P6, dict(B=327, A=26, V=8, H=8, D=19, N=290), "B", ["A", "H"], "V", ["A", "D", "N"], "A",
     {("B", "N"): 290, ("B", "A"): 22, ("A", "V"): 4, ("V", "H"): 4, ("H", "D"): 4, ("D", "B"): 15})
cert("merged C5[359,19,8,8,348]", L5, P5, dict(B=359, A=19, V=8, H=8, D=348), "B", ["A", "H"], "V", ["A", "D"], "A",
     {("B", "A"): 15, ("A", "V"): 4, ("V", "H"): 4, ("H", "D"): 4, ("D", "B"): 344})
# general weighted C5 (symbolic): ineq1 (u=B,I={A,H}) + ineq2 (u=V,I={A,D}) - cap_A gives 2t >= |q|
print("  general C5[q]: 2t >= (qB+qA+qH) + (qV+qA+qD) - qA = |q|  => H_f^F(C5[q]) >= |q|/2 (identity)")

# ---------------------------------------------------------------- (c) independent LP
def lemma_lp(n, E, q):
    nbm = [0] * n
    for a, b in E:
        nbm[a] |= 1 << b; nbm[b] |= 1 << a
    def indep(m):
        x = m
        while x:
            v = (x & -x).bit_length() - 1
            if nbm[v] & m:
                return False
            x &= x - 1
        return True
    def subsets(m):
        s = m
        while True:
            yield s
            if s == 0:
                break
            s = (s - 1) & m
    wt = lambda m: sum(q[v] for v in range(n) if m >> v & 1)
    if n <= 22:
        IS = [m for m in range(1, 1 << n) if indep(m)]
    else:  # grow independent sets (fine for G27)
        IS, frontier = [], [1 << v for v in range(n)]
        seen = set(frontier)
        while frontier:
            IS += frontier; nxt = []
            for m in frontier:
                top = m.bit_length()
                for v in range(top, n):
                    if not (nbm[v] & m):
                        mm = m | 1 << v
                        if mm not in seen:
                            seen.add(mm); nxt.append(mm)
            frontier = nxt
    keys = [(u, J) for u in range(n) for J in subsets(nbm[u]) if J and indep(J)]
    kid = {k: i for i, k in enumerate(keys)}
    x = cp.Variable(len(keys)); t = cp.Variable()
    cons = [x >= 0]
    for (u, J), i in kid.items():
        cons += [x[i] <= min(q[u], wt(J))]
        bits = [v for v in range(n) if J >> v & 1]
        if len(bits) > 1:
            cons += [x[i] >= sum(x[kid[(u, 1 << v)]] for v in bits)]
            cons += [x[kid[(u, J & ~(1 << v))]] <= x[i] for v in bits]
    for (u, J), i in kid.items():
        if J & (J - 1) == 0:
            v = J.bit_length() - 1
            if u < v:
                cons += [x[i] == x[kid[(v, 1 << u)]]]
    rows = []
    for I in IS:
        cons.append(t >= wt(I))
        for u in range(n):
            if I >> u & 1:
                continue
            J = I & nbm[u]
            base = q[u] + wt(I)
            cons.append(t >= base - x[kid[(u, J)]] if J else t >= base)
    pr = cp.Problem(cp.Minimize(t), cons)
    pr.solve(solver=cp.CLARABEL)
    return pr.value

print("(c) independent LP (cvxpy/CLARABEL) and calibration")
cyc = lambda k: [(i, (i + 1) % k) for i in range(k)]
print(f"  C5         : {lemma_lp(5, cyc(5), [1]*5):.6f}   (known H_f = 2.5)")
print(f"  C7         : {lemma_lp(7, cyc(7), [1]*7):.6f}   (Lean fracHaemers_oddCycle: 3.5)")
print(f"  Q          : {lemma_lp(5, cyc(5), [37,19,8,8,26]):.6f}")
p6 = cyc(5) + [(0, 5)]
print(f"  H6         : {lemma_lp(6, p6, [359,19,8,8,26,322]):.6f}")
print(f"  R          : {lemma_lp(6, p6, [327,26,8,8,19,290]):.6f}")
sys.path.insert(0, "/home/callard/shannon/scripts")
from calibration_suite import build_g27  # graph builder only
_, G27 = build_g27()
E27 = [(i, j) for i in range(27) for j in range(i + 1, 27) if G27[i, j]]
L27 = lemma_lp(27, E27, [1] * 27)
print(f"  Haemers G27: {L27:.6f}   (must be <= minrk = 7 < 9 = vartheta; alpha = 6)")
assert L27 <= 7 + 1e-6

# ---------------------------------------------------------------- (d) G710 atoms -> R <= G678
print("(d) G710 atom partition from raw baseR5 letters")
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as fh:
    dat = json.load(fh)
LET = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
def word(i):
    out = []
    for _ in range(5):
        out.append(i % 7); i //= 7
    return tuple(out)
letset = {k: {word(int(i)) for i in dat[k]} for k in LET}
U = set().union(*letset.values())
with open("/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt") as fh:
    g710 = {tuple(int(t) for t in L.split()) for L in fh if L.strip()}
print(f"  |union of letters| = {len(U)};  equals Step-18 g710 vertex set: {U == g710}")
assert U == g710
conf = lambda a, b: a != b and all((x - y) % 7 in (0, 1, 6) for x, y in zip(a, b))
atoms = {}
for v in U:
    atoms.setdefault(frozenset(k for k in LET if v in letset[k]), set()).add(v)
alist = sorted(atoms.items(), key=lambda kv: -len(kv[1]))
for sig, vs in alist:
    assert not any(conf(a, b) for a, b in itertools.combinations(vs, 2))
A = len(alist)
aadj = [[any(conf(a, b) for a in alist[i][1] for b in alist[j][1]) if i != j else False for j in range(A)] for i in range(A)]
for i, (sig, vs) in enumerate(alist):
    print(f"   atom {i}: {'+'.join(sorted(sig))} size {len(vs)} nbrs {[j for j in range(A) if aadj[i][j]]}")
iso = [i for i in range(A) if not any(aadj[i])]
assert [len(alist[i][1]) for i in iso] == [32]
# merge into R letters: B=327 atom, N=290 atom, A=26 atom, D=19 atom, V = (5-atom adj to 26) + (3-atom adj to 26),
# H = the other two small atoms.  Determine by adjacency, then check the R pattern exactly.
sz = {i: len(alist[i][1]) for i in range(A)}
iB = next(i for i in range(A) if sz[i] == 327); iN = next(i for i in range(A) if sz[i] == 290)
iA = next(i for i in range(A) if sz[i] == 26); iD = next(i for i in range(A) if sz[i] == 19)
small = [i for i in range(A) if sz[i] in (5, 3)]
Vset = [i for i in small if aadj[i][iA]]; Hset = [i for i in small if aadj[i][iD]]
assert sorted(Vset + Hset) == sorted(small) and not set(Vset) & set(Hset)
cls = {"B": [iB], "A": [iA], "V": Vset, "H": Hset, "D": [iD], "N": [iN]}
for c, ats in cls.items():  # merged classes independent
    for i, j in itertools.combinations(ats, 2):
        assert not aadj[i][j]
Radj = {frozenset(e) for e in P6}
for c1, c2 in itertools.combinations(cls, 2):
    has = any(aadj[i][j] for i in cls[c1] for j in cls[c2])
    if frozenset((c1, c2)) not in Radj:
        assert not has, (c1, c2)
wR = {c: sum(sz[i] for i in ats) for c, ats in cls.items()}
print(f"  R-classes weights {wR}: classes independent, every non-adjacent R-pair edge-free in G678 => R[w] <= G678")
assert wR == dict(B=327, A=26, V=8, H=8, D=19, N=290)
# perfect matching of G678 (339 edges) => clique cover 339 => H_f(G678) <= 339
core = sorted(v for v in U if any(conf(v, u) for u in U))
ix = {v: k for k, v in enumerate(core)}
E = [(ix[a], ix[b]) for a, b in itertools.combinations(core, 2) if conf(a, b)]
r = [v for e in E for v in e]; c = [k for k in range(len(E)) for _ in (0, 1)]
M = coo_matrix((np.ones(len(r)), (r, c)), shape=(len(core), len(E))).tocsr()
res = milp(-np.ones(len(E)), constraints=LinearConstraint(M, -np.inf, 1), integrality=np.ones(len(E)),
           bounds=Bounds(0, 1), options={"mip_rel_gap": 0.0})
nu = round(-res.fun)
print(f"  |core| = {len(core)}, edges = {len(E)}, max matching = {nu}  => clique cover {len(core)-nu}")
assert len(core) == 678 and nu == 339
print("VERDICT: H_f^F(G678) = 339 and H_f^F(G710) = 371 for every field F (= chi-bar_f); minrk_F(G678) = 339.")
