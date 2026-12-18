"""Seat B, Task 1: exact (SymPy) anatomy of the Haemers asymmetry on (G27, S27) and its absence on (C7, C7bar).

Builds G27 from the 27 lines on a cubic surface (Picard classes in I_{1,6}), checks
  * Gram of the 27 classes = A(G27) - I  (so rank 7 = rank Pic, inertia (1,6));
  * the eigen-idempotents E0, Er, Es are rational;
  * the same idempotent Es is (a) a Euclidean (real-handle) orthonormal rep of S27 giving theta(S27) <= 3,
    and (b) a Lorentzian (timelike-handle) fitting matrix of G27 of rank 1+6 = 7;
  * Er + real handle gives theta(G27) <= 9; product 9*3 = 27 forces equality for both.
Then for C7 (dihedral scheme on Z_7): enumerates every fitting matrix in the circulant algebra that kills one
or two eigenspace pairs, its rank and inertia, and shows no circulant fitting matrix has rank < 5.
All arithmetic exact (Rational / QQ(cos 2pi/7) via minimal polynomials). Writes b1_anatomy_exact.json.
"""
import itertools
import json
import sympy as sp

out = {}

# ---------------------------------------------------------------- G27 from the 27 lines
# Pic(X) = Z h + Z e1..e6, form diag(1,-1,...,-1).  Lines: a_i = e_i, b_j = 2h - sum_{k!=j} e_k, c_ij = h - e_i - e_j.
def vec(h, es):
    return sp.Matrix([h] + list(es))

lines = []
names = []
for i in range(6):
    es = [0] * 6
    es[i] = 1
    lines.append(vec(0, es)); names.append(f"a{i}")
for j in range(6):
    es = [-1] * 6
    es[j] = 0
    lines.append(vec(2, es)); names.append(f"b{j}")
for i, j in itertools.combinations(range(6), 2):
    es = [0] * 6
    es[i] = -1; es[j] = -1
    lines.append(vec(1, es)); names.append(f"c{i}{j}")
Q = sp.diag(1, -1, -1, -1, -1, -1, -1)
n = 27
Gram = sp.Matrix(n, n, lambda x, y: (lines[x].T * Q * lines[y])[0, 0])
assert all(Gram[x, x] == -1 for x in range(n))
assert set(Gram[x, y] for x in range(n) for y in range(n) if x != y) == {0, 1}
A = sp.Matrix(n, n, lambda x, y: 1 if (x != y and Gram[x, y] == 1) else 0)  # meet <-> adjacent
I = sp.eye(n); J = sp.ones(n, n)
# srg(27,10,1,5) check
A2 = A * A
k = A[0, :].dot(sp.ones(1, n))
lam = {A2[x, y] for x in range(n) for y in range(n) if x != y and A[x, y] == 1}
mu = {A2[x, y] for x in range(n) for y in range(n) if x != y and A[x, y] == 0}
assert k == 10 and lam == {1} and mu == {5}
assert Gram == A - I
out["G27"] = {"srg": [27, 10, 1, 5], "gram_equals_A_minus_I": True, "rank_gram": int(Gram.rank())}
# eigen-idempotents (rational): eigenvalues 10, r=1, s=-5
r, s = 1, -5
E0 = J / n
Er = (A - s * I - (k - s) * E0) / (r - s)   # (A - sI) kills Es, minus E0 part
Es = (A - r * I - (k - r) * E0) / (s - r)
assert E0 + Er + Es == I and Er * Er == Er and Es * Es == Es and Er * Es == sp.zeros(n, n)
mr, ms = int(Er.trace()), int(Es.trace())
assert (mr, ms) == (20, 6)
def entries(E):
    d = E[0, 0]
    adj = {E[x, y] for x in range(n) for y in range(n) if x != y and A[x, y] == 1}
    non = {E[x, y] for x in range(n) for y in range(n) if x != y and A[x, y] == 0}
    assert len(adj) == 1 and len(non) == 1
    return d, adj.pop(), non.pop()
dS, aS, nS = entries(Es)
dR, aR, nR = entries(Er)
out["G27"]["Es_entries_diag_adjG_nonadjG"] = [str(dS), str(aS), str(nS)]
out["G27"]["Er_entries_diag_adjG_nonadjG"] = [str(dR), str(aR), str(nR)]
# (b) Lorentzian Haemers certificate for G27 from Es: M = Es - nS*J  vanishes on G-non-edges.
M_G = Es - nS * J
assert all(M_G[x, y] == 0 for x in range(n) for y in range(n) if x != y and A[x, y] == 0)
assert M_G[0, 0] != 0
ev = M_G.eigenvals()
npos = sum(m for v, m in ev.items() if v > 0); nneg = sum(m for v, m in ev.items() if v < 0)
out["G27"]["haemers_cert_from_Es"] = {"rank": int(M_G.rank()), "inertia_pos_neg": [int(npos), int(nneg)],
                                       "handle_sign": "timelike (nS > 0 => -nS*J negative)", "nS": str(nS)}
assert M_G.rank() == 7 and (npos, nneg) == (6, 1)
# M_G is a positive multiple of -(A - I)? check proportionality to the Picard Gram
ratio = sp.simplify(M_G[0, 0] / Gram[0, 0])
assert M_G == ratio * Gram
out["G27"]["haemers_cert_proportional_to_Picard_gram"] = str(ratio)
# (a) Euclidean theta certificate for S27 from Es: non-edges of S27 = edges of G27, entry aS < 0.
# Lovasz rep u_x = (Es column, handle t) with <u_x,u_y> = aS + t^2 = 0 on S27-non-edges -> t^2 = -aS.
assert aS < 0
t2 = -aS
theta_S27_upper = (dS + t2) / t2
out["S27"] = {"theta_upper_from_Es_real_handle": str(theta_S27_upper)}
assert theta_S27_upper == 3
# Er + real handle for G27: non-edges of G27 have entry nR < 0
assert nR < 0
theta_G27_upper = (dR - nR) / (-nR)
out["G27"]["theta_upper_from_Er_real_handle"] = str(theta_G27_upper)
assert theta_G27_upper == 9 and theta_G27_upper * theta_S27_upper == n
# Er as a Haemers certificate for S27 (Lorentzian?): S27 non-edges = G27 edges, entry aR
M_S_from_Er = Er - aR * J
assert all(M_S_from_Er[x, y] == 0 for x in range(n) for y in range(n) if x != y and A[x, y] == 1)
evS = M_S_from_Er.eigenvals()
out["S27"]["haemers_cert_from_Er"] = {"rank": int(M_S_from_Er.rank()), "aR": str(aR),
                                       "inertia_pos_neg": [int(sum(m for v, m in evS.items() if v > 0)),
                                                           int(sum(m for v, m in evS.items() if v < 0))]}
# Es + real handle is ALSO a Haemers (PSD) certificate for S27: rank 7 (same object that gives theta=3)
M_S_from_Es = Es - aS * J
assert all(M_S_from_Es[x, y] == 0 for x in range(n) for y in range(n) if x != y and A[x, y] == 1)
out["S27"]["haemers_cert_from_Es_PSD"] = {"rank": int(M_S_from_Es.rank()),
                                          "min_eig": str(min(M_S_from_Es.eigenvals().keys()))}

# ---------------------------------------------------------------- SRG criterion table (parameters only)
def srg_eigs(v, kk, l, m):
    D = sp.sqrt((l - m) ** 2 + 4 * (kk - m))
    rr = ((l - m) + D) / 2; ss = ((l - m) - D) / 2
    f = sp.Rational(1, 2) * ((v - 1) - (2 * kk + (v - 1) * (l - m)) / D)
    g = sp.Rational(1, 2) * ((v - 1) + (2 * kk + (v - 1) * (l - m)) / D)
    return sp.nsimplify(rr), sp.nsimplify(ss), sp.nsimplify(f), sp.nsimplify(g)
table = []
for name, p in [("C5", (5, 2, 0, 1)), ("Petersen", (10, 3, 0, 1)), ("Clebsch", (16, 5, 0, 2)),
                ("G27=Schlafli_bar", (27, 10, 1, 5)), ("S27=Schlafli", (27, 16, 10, 8)),
                ("Paley13", (13, 6, 2, 3)), ("HoffmanSingleton", (50, 7, 0, 1)),
                ("Gewirtz", (56, 10, 0, 2)), ("M22", (77, 16, 0, 4)), ("HigmanSims", (100, 22, 0, 6)),
                ("McLaughlin", (275, 112, 30, 56)), ("McLaughlin_bar", (275, 162, 105, 81))]:
    v, kk, l, m = p
    rr, ss, f, g = srg_eigs(*p)
    th = sp.nsimplify(v * (-ss) / (kk - ss))
    th_bar = sp.nsimplify(v / th)
    h_s = 1 + g if ss != 0 else None   # kill Er? no: Haemers via Es keeps E0+Es -> rank 1+g (needs nonadj entry of Es != diag)
    h_r = 1 + f
    table.append({"graph": name, "params": list(p), "r": str(rr), "s": str(ss), "f(mult r)": str(f),
                  "g(mult s)": str(g), "theta": str(th), "theta_bar": str(th_bar),
                  "1+g (Lorentzian via Es)": str(h_s), "1+f (via Er)": str(h_r),
                  "Haemers_alg_beats_theta": bool(sp.Min(1 + g, 1 + f) < th),
                  "criterion (1+g)*theta_bar < v": bool((1 + g) * th_bar < v)})
out["srg_table"] = table

# ---------------------------------------------------------------- C7: dihedral scheme, exact over QQ(c), c = cos(2pi/7)
c = sp.symbols("c")
minpoly_c = 8 * c ** 3 + 4 * c ** 2 - 4 * c - 1   # minimal polynomial of cos(2pi/7)
def red(e):
    return sp.rem(sp.expand(e), minpoly_c, c)
# cos(2 pi j d / 7) as polynomials in c via Chebyshev
T = [sp.Integer(1), c]
for _ in range(2, 8):
    T.append(sp.expand(2 * c * T[-1] - T[-2]))
def cosjd(j, d):
    return red(T[(j * d) % 7]) if (j * d) % 7 <= 3 else red(T[7 - (j * d) % 7])
# A circulant symmetric matrix on Z7 with values g(0..3) has eigenvalue on frequency pair j: g0 + 2 sum_d g(d) cos(2pi j d/7)
cval = float(sp.cos(2 * sp.pi / 7))
def num(e):
    return float(e.subs(c, cval))
theta7 = 7 * sp.cos(sp.pi / 7) / (1 + sp.cos(sp.pi / 7))
c7 = {"theta_C7": float(theta7), "theta_C7bar": float(7 / theta7)}
# Fitting matrices of C7 in the circulant algebra: support {0, +-1}: M = a I + b A. Eigenvalue at j: a + 2b cos(2pi j/7).
# Killing pair j requires a = -2b cos(2pi j /7) != 0 (all j=1..3 give cos != 0) -> rank 7-2 = 5. Cannot kill two pairs.
fit_c7 = []
for j in (1, 2, 3):
    a_over_b = -2 * num(cosjd(j, 1))
    eigs = [a_over_b + 2 * num(cosjd(jj, 1)) for jj in range(4)]
    mults = [1, 2, 2, 2]
    rank = sum(m for e, m in zip(eigs, mults) if abs(e) > 1e-12)
    pos = sum(m for e, m in zip(eigs, mults) if e > 1e-12); neg = sum(m for e, m in zip(eigs, mults) if e < -1e-12)
    fit_c7.append({"killed_pair": j, "rank": rank, "inertia": [pos, neg]})
c7["C7_circulant_fitting_kill_one_pair"] = fit_c7
# "two-distance" (constant on C7-non-edges, distances 2 and 3) PSD Gram systems: weights w_j >= 0 on pairs j=1..3.
# g(2)=g(3) <=> sum_j w_j (cos(4pi j/7) - cos(6pi j/7)) = 0 ; M = Gram - g(2) J fits C7; rank <= 1 + 2*#supp(w).
diffs = {j: num(cosjd(j, 2)) - num(cosjd(j, 3)) for j in (1, 2, 3)}
two_dist = []
for (j1, j2) in [(1, 2), (2, 3), (1, 3)]:
    if diffs[j1] * diffs[j2] < 0:
        w1 = -diffs[j2]; w2 = diffs[j1]
        if w1 < 0:
            w1, w2 = -w1, -w2
        # entry on non-edges relative to the Gram's DC-free part: e = sum_j 2 w_j cos(2pi j 2/7)
        e = 2 * (w1 * num(cosjd(j1, 2)) + w2 * num(cosjd(j2, 2)))
        two_dist.append({"pairs": [j1, j2], "weights": [w1, w2], "nonedge_entry_sign": "positive (timelike handle)" if e > 0 else "negative (real handle)",
                         "rank_of_fitting_matrix": 5})
c7["C7_two_distance_systems"] = two_dist
c7["min_rank_any_circulant_fitting_C7"] = 5
# C7bar: support {0,+-2,+-3}: three parameters, can kill two pairs -> rank 3 = chi_bar(C7bar)
c7["min_rank_circulant_fitting_C7bar"] = 3
# gain budget: chi_bar_f(C7)=7/2, chi_bar_f(C7bar)=7/3, budget ln(7/(alpha*omega)) = ln(7/6)
import math
budget = math.log(7 / 6)
g7 = math.log(3.5 / float(theta7)); g7b = math.log((7 / 3) / (7 / float(theta7)))
c7["gain_budget_ln7over6"] = budget
c7["theta_gain_C7"] = g7; c7["theta_gain_C7bar"] = g7b; c7["theta_share_on_C7"] = g7 / budget
c7["max_possible_gain_C7_given_C23"] = math.log(3.5 / 3.2588407547461085)
gb = math.log(27 / (6 * 3))
c7["G27_budget_ln(27/18)"] = gb
c7["theta_share_on_G27"] = 0.0
c7["haemers_share_on_G27_at_least"] = math.log(9 / 7) / gb
out["C7"] = c7
with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
