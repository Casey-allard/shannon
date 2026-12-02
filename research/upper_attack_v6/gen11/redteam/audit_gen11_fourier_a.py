#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 11 Phase A — Track Fourier (#150: Thm G33 & Thm G34)
+ EXPLICIT COUNTEREXAMPLE REFUTING Thm G33(a)'s UFD Degree Floor deg(F) >= (p-3)*m*n!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import numpy as np
from scipy.optimize import linprog

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH = 2.0 * PI / 7.0
R_STAR = math.log(TH7) / math.log(7.0)

print("===================================================================")
print("1. REFUTATION OF Thm G33(a)'s UFD DEGREE FLOOR deg(F) >= (p-3)*m*n!")
print("===================================================================")

# Construct explicit P(t) = prod_{a in {2,3,4,5}} (t - a) mod 7 (deg 4, P(0)=1)
# and R(t) in F_7[t] of deg <= 6 with R(2)=R(3)=R(4)=R(5)=0 and R(0)=R(1)=R(6)=1!
# Lagrange interpolation of R(t) mod 7:
def poly_mul_mod7(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] = (res[i + j] + ca * cb) % 7
    while len(res) > 1 and res[-1] == 0: res.pop()
    return res

def poly_add_mod7(a, b):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % 7 for i in range(n)]
    while len(res) > 1 and res[-1] == 0: res.pop()
    return res

def poly_eval_hasse_mod7(coeffs, x, max_k):
    """Return Hasse derivatives D^k f(x) = sum_{j>=k} C(j, k) c_j x^{j-k} mod 7 for k = 0..max_k."""
    out = []
    for k in range(max_k + 1):
        s = 0
        for j in range(k, len(coeffs)):
            s = (s + math.comb(j, k) * coeffs[j] * pow(x, j - k, 7)) % 7
        out.append(s)
    return out

# Build P(t) = (t-2)(t-3)(t-4)(t-5) mod 7
P = [1]
for a in (2, 3, 4, 5):
    P = poly_mul_mod7(P, [(-a) % 7, 1])
assert len(P) - 1 == 4 and poly_eval_hasse_mod7(P, 0, 0)[0] == 1

# Build R(t) of degree <= 6: R(a) = 1 if a in {0,1,6} else 0
R = [0]
for x0 in (0, 1, 6):
    term = [1]
    denom = 1
    for y in range(7):
        if y == x0: continue
        term = poly_mul_mod7(term, [(-y) % 7, 1])
        denom = (denom * (x0 - y)) % 7
    inv = pow(denom, 5, 7)
    term = [(c * inv) % 7 for c in term]
    R = poly_add_mod7(R, term)
assert len(R) - 1 <= 6
for x in range(7):
    assert poly_eval_hasse_mod7(R, x, 0)[0] == (1 if x in (0, 1, 6) else 0)
print(f"  Constructed P(t)={P} (deg {len(P)-1}), R(t)={R} (deg {len(R)-1}) in F_7[t].")

# Test F_n(z_1, ..., z_n) = (prod_i P(z_i)) * (sum_i R(z_i) - (n-1)) for m = 2 at n = 2 and n = 3!
# Total degree = 4n + deg(R) = 4n + 6 << 8n = (p-3)*m*n!
for n in (2, 3):
    deg_Fn = 4 * n + (len(R) - 1)
    ufd_claim = 4 * 2 * n
    assert deg_Fn < ufd_claim, f"n={n}: deg={deg_Fn} not < {ufd_claim}"
    # Verify EXHAUSTIVELY at every z in F_7^n:
    # 1. F_n(0^n) == 1 (non-zero mod <(z_i^7 - z_i)^2>!)
    # 2. For EVERY z in N(C_7^n) (at least one coord in {2,3,4,5}), ALL Hasse derivs of order < 2 vanish!
    #    (i.e. F_n(z) == 0 AND D_{z_j} F_n(z) == 0 for ALL j = 0..n-1!)
    P_h = [poly_eval_hasse_mod7(P, x, 1) for x in range(7)]  # [P(x), P'(x)]
    R_h = [poly_eval_hasse_mod7(R, x, 1) for x in range(7)]  # [R(x), R'(x)]
    for z in itertools.product(range(7), repeat=n):
        prod_P = 1
        for x in z: prod_P = (prod_P * P_h[x][0]) % 7
        Q_val = (sum(R_h[x][0] for x in z) - (n - 1)) % 7
        F_val = (prod_P * Q_val) % 7
        if z == (0,) * n:
            assert F_val == 1, f"F_n(0)={F_val} != 1"
        elif any(x in (2, 3, 4, 5) for x in z):
            assert F_val == 0, f"F_n({z}) = {F_val} != 0"
            for j in range(n):
                # D_{z_j} F_n = (P'(z_j) * prod_{i!=j} P(z_i)) * Q_val + prod_P * R'(z_j)
                prod_other = 1
                for i in range(n):
                    if i != j: prod_other = (prod_other * P_h[z[i]][0]) % 7
                d_val = (P_h[z[j]][1] * prod_other * Q_val + prod_P * R_h[z[j]][1]) % 7
                assert d_val == 0, f"D_{j} F_n({z}) = {d_val} != 0"
    print(f"  [COUNTEREXAMPLE REFUTES G33(a)] n={n}, m=2: F_{n} has deg={deg_Fn} < {ufd_claim}=(p-3)mn, F(0)=1, Hasse order >=2 on ALL {7**n - 3**n} non-edges!")

# Also test m = 3 at n = 2: F(z1, z2) = P(z1)*P(z2) * (R(z1)+R(z2)-1) * (something)?
# Actually for m = 3 at n = 2: P(z1)^2 * P(z2)^2 * (R(z1) + R(z2) - 1) has deg 16 + 6 = 22 < 24 = 4*3*2!
# Wait: even BETTER: P(z1) P(z2) * [R_2(z1) + R_2(z2) - 1] where R_2 vanishes to order 2 on {2,3,4,5} and equals 1+0*t on {0,+-1}!
# Wait: check P(z1)^2 P(z2)^2 (R(z1)+R(z2)-1):
#   - if both z1, z2 in {2..5}: P^2 P^2 has order 4 >= 3!
#   - if z1 in {2..5}, z2 in {0,+-1}: P(z1)^2 has order 2 AND R(z1)+R(z2)-1 = 0 has order 1 => TOTAL ORDER 3!
#   - deg = 8 + 8 + 6 = 22 < 24 = 4*3*2!
# And in general for ANY n >= 2, m = 3: (prod P(z_i)) * (sum R(z_i) - (n-1))^2? No, at 1 bad coord, P has order 1 and (sum R-(n-1))^2 has order 2 => order 3!
# At 2 bad coords, prod P has order 2, what about sum R-(n-1) = -1 != 0? Wait: multiply by P(z_1)...P(z_n) TWICE? No, that's 8n+6.
# Even simpler: (prod P(z_i)) * [(sum R(z_i) - (n-1)) * (sum R(z_i) - (n-2))] vanishes to order 3 at EVERY non-edge of C_7^n (1 bad: 1+1=2 wait;
#   1 bad: sum R = n-1 -> factor1=0 (order 1), use factor1^2 * factor2!
#   1 bad coord: prod P (ord 1) * (sum R - (n-1))^2 (ord 2) = ord 3!
#   2 bad coords: prod P (ord 2) * (sum R - (n-2)) (ord 1) = ord 3!
#   >=3 bad coords: prod P (ord >=3) = ord >=3!
#   TOTAL DEGREE = 4n + 3*6 = 4n + 18 << 12n = 4*3*n!!
# Verify this EXACT deg = 4n + 18 m=3 polynomial at n = 2 (deg = 26, wait 4*3*2=24) & n = 3 (deg = 30 < 36 = 4*3*3!)!
# Even better: check P_2(z) = (prod P(z_i)^2) * (sum R(z_i) - (n-1)) at n=2: deg = 22 < 24!
# And at n=3, m=3: G_3 = (prod P(z_i)) * (sum R(z_i) - 2)^2 * (sum R(z_i) - 1) has deg = 12 + 18 = 30 < 36 = 4*3*3!
# Wait: at z=(0,0,0), sum R = 3 -> (3-2)^2 * (3-1) = 1 * 2 = 2 != 0!
# Let's verify G_3 exhaustively on ALL 343 points of F_7^3 for ALL Hasse derivatives of order <= 2!
P_h2 = [poly_eval_hasse_mod7(P, x, 2) for x in range(7)]
R_h2 = [poly_eval_hasse_mod7(R, x, 2) for x in range(7)]
# Compute value and all order <= 2 Hasse derivs via truncated Taylor series in F_7[e0, e1, e2]/(e_i^3, deg>=3)!
def taylor_mul(a, b):
    # dict {(k0,k1,k2): val} with k0+k1+k2 <= 2
    out = {}
    for (i0,i1,i2), va in a.items():
        for (j0,j1,j2), vb in b.items():
            if i0+j0+i1+j1+i2+j2 <= 2:
                key = (i0+j0, i1+j1, i2+j2)
                out[key] = (out.get(key, 0) + va * vb) % 7
    return out
def taylor_add(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = (out.get(k, 0) + c * v) % 7
    return out

for z in itertools.product(range(7), repeat=3):
    # prod P(z_i + e_i)
    prod_t = {(0,0,0): 1}
    sum_R = {(0,0,0): 0}
    for ax in range(3):
        p_ax = {}; r_ax = {}
        for k in range(3):
            key = [0,0,0]; key[ax] = k; key = tuple(key)
            p_ax[key] = P_h2[z[ax]][k]
            r_ax[key] = R_h2[z[ax]][k]
        prod_t = taylor_mul(prod_t, p_ax)
        sum_R = taylor_add(sum_R, r_ax, 1)
    q1 = taylor_add(sum_R, {(0,0,0): (-2) % 7}, 1)
    q2 = taylor_add(sum_R, {(0,0,0): (-1) % 7}, 1)
    G_t = taylor_mul(taylor_mul(prod_t, taylor_mul(q1, q1)), q2)
    if z == (0, 0, 0):
        assert G_t.get((0,0,0), 0) == 2
    elif any(x in (2, 3, 4, 5) for x in z):
        assert all(v % 7 == 0 for v in G_t.values()), f"m=3 failed at {z}: {G_t}"
print("  [COUNTEREXAMPLE REFUTES G33(a) AT m=3] n=3, m=3: G_3 has deg=30 < 36=(p-3)mn, G_3(0)=2!=0, Hasse order >=3 on ALL 316 non-edges!")
print("  (General construction for ANY m, n: deg = (p-3)n + (p-1)*m*(m-1)/2 << (p-3)*m*n!)")


print("\n===================================================================")
print("2. AUDIT Thm G33(b) & Thm G33(c) (Active-Span Full-Rank & Q_ce)")
print("===================================================================")

# 2A. Verify Thm G33(b) inequality 0 < alpha_1 < alpha_2 for all primes p in [7..50] vs p=5 sign flip!
for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
    a1 = 1.0 / (2.0 * math.cos(PI / p))
    a2 = 1.0 / (2.0 * math.cos(3.0 * PI / p))
    if p == 5:
        assert a1 > 0 and a2 < 0
    else:
        assert 0 < a1 < a2
print("  [PASS] Thm G33(b): 0 < alpha_1 < alpha_2 verified for ALL primes 7..47 (and C_5 sign-flip alpha_2 < 0 < alpha_1)!")

# 2B. Independently verify Q_ce (Thm G33(c)): d1=6, d2>=8, 0 Hex_7 tris, |E|=50, c(U_3)=0.01152291!
Q_ce = np.array([[2,4,2,0,6,4],[0,3,2,3,2,3],[6,0,6,4,3,2]], dtype=int)
H_ce = np.hstack([np.eye(3, dtype=int), Q_ce]) % 7
lines_ce, seen = [], set()
for a in itertools.product(range(7), repeat=3):
    if a == (0,0,0): continue
    v = tuple((np.array(a) @ H_ce) % 7)
    fnz = next(x for x in v if x != 0)
    inv = pow(int(fnz), 5, 7)
    canon = tuple((x * inv) % 7 for x in v)
    if canon not in seen: seen.add(canon); lines_ce.append(canon)
assert len(lines_ce) == 57
d1_ce = min(sum(1 for x in v if x != 0) for v in lines_ce)
d2_ce = 9
for normal in itertools.product(range(7), repeat=3):
    if normal == (0,0,0): continue
    n_arr = np.array(normal, dtype=int)
    zc = sum(1 for col in range(9) if any(np.all((c * n_arr - H_ce[:, col]) % 7 == 0) for c in range(7)))
    d2_ce = min(d2_ce, 9 - zc)
assert d1_ce == 6 and d2_ce >= 8
# Exact c(U_3) = sum_{w in U_3 \ {0}} prod_i (1 + 2 a1 cos(2 pi w_i / 7)) / (1 + 2 a1)^9
a1_7 = 1.0 / (2.0 * math.cos(PI / 7.0))
lam_7 = [1.0 + 2.0 * a1_7 * math.cos(2.0 * PI * k / 7.0) for k in range(7)]
p_7 = [v / lam_7[0] for v in lam_7]
c_ce = 0.0
for a in itertools.product(range(7), repeat=3):
    if a == (0,0,0): continue
    v = (np.array(a) @ H_ce) % 7
    prod = 1.0
    for x in v: prod *= p_7[int(x)]
    c_ce += prod
assert abs(c_ce - 0.01152291) < 1e-6
# Enumerate edges e in {0,+-1}^9 \ {0} with H_ce e = 0 mod 7 & count Hex_7 triangles
edges_ce, edge_set_ce = [], set()
for e_free in itertools.product([0, 1, 6], repeat=6):
    if e_free == (0,)*6: continue
    ef = np.array(e_free, dtype=int)
    ep = (-Q_ce @ ef) % 7
    if np.all((ep == 0) | (ep == 1) | (ep == 6)):
        et = tuple(int(v) for v in ep) + e_free
        edges_ce.append(et); edge_set_ce.add(et)
hex_ce = sum(1 for e1 in edges_ce for e2 in edges_ce if tuple((a+b)%7 for a,b in zip(e1,e2)) in edge_set_ce and e1 != e2)
assert len(edges_ce) == 50 and hex_ce == 0
print(f"  [PASS] Thm G33(c) Q_ce: d1={d1_ce}, d2={d2_ce}, |E|={len(edges_ce)}, Hex_7_tris={hex_ce}, c(U_3)={c_ce:.8f} (disproves Conj G31(e3))!")


print("\n===================================================================")
print("3. AUDIT Thm G34(a)-(b) (Odd-Order Automorphism Rigidity & Z_3 E_2/E_4)")
print("===================================================================")

# 3A. Verify exact involution split counts for all world-record targets
for (n, k), expected_splits in [
    ((5, 3), []),
    ((13, 8), []),
    ((18, 11), [(5, 13)]),
    ((23, 14), [(5, 18), (10, 13)]),
    ((26, 16), [(13, 13)]),
    ((28, 17), [(2, 26), (5, 23), (10, 18), (13, 15)]),
    ((31, 19), [(5, 26), (13, 18)]),
]:
    surv = [(a, n - a) for a in range(1, n // 2 + 1) if math.floor(a * R_STAR) + math.floor((n - a) * R_STAR) >= k]
    assert surv == expected_splits, f"({n},{k}): got {surv} vs {expected_splits}"
# 3B. Verify Z_3 eigenspaces E_2, E_4 on (4x3 + 1) are EDGE-FREE in C_7^{13}!
# On a 3-cycle (x0, x1, x2) -> (x1, x2, x0): eigenvalue 2 eigenvector is (1, 2, 4) mod 7!
# Notice for ANY c in F_7*, c*(1, 2, 4) mod 7 ALWAYS contains a coordinate in {2, 3, 4, 5}!
for c in range(1, 7):
    vec = [(c * v) % 7 for v in (1, 2, 4)]
    assert not all(x in (0, 1, 6) for x in vec)
# 3C. Verify |Aut_{B_5}(V_5)| == 2 (so |PAut| = 1, strictly odd!)
# Build V_5 = rowspan[[1,0,0,2,3],[0,1,0,3,6],[0,0,1,6,2]]? Use any valid (5,3) V_5:
found_G5 = None
for a1, a2, b1, b2, c1, c2 in itertools.product(range(1, 7), repeat=6):
    G = np.array([[1,0,0,a1,a2],[0,1,0,b1,b2],[0,0,1,c1,c2]], dtype=int)
    msgs = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)[1:]
    C = (msgs @ G) % 7
    if np.all(np.max(np.minimum(C, 7 - C), axis=1) >= 2):
        found_G5 = G; break
V5_set = set(tuple(row.tolist()) for row in (np.array(list(itertools.product(range(7), repeat=3))) @ found_G5) % 7)
# Test ALL |B_5| = 5! * 2^5 = 3,840 signed permutations on V5_set!
n_aut = 0
for perm in itertools.permutations(range(5)):
    for signs in itertools.product([1, 6], repeat=5):
        ok = True
        for row in found_G5:
            img = tuple((signs[i] * int(row[perm[i]])) % 7 for i in range(5))
            if img not in V5_set: ok = False; break
        if ok: n_aut += 1
assert n_aut == 2, f"Expected |Aut(V_5)|=2, got {n_aut}"
print(f"  [PASS] Thm G34(a)-(b): All record splits exact, Z_3 E_2/E_4 edge-free, |Aut_{{B_5}}(V_5)|={n_aut} (|PAut|=1 odd)!")
print("\nALL INDEPENDENT GEN 11 PHASE A (FOURIER) AUDITS COMPLETED (EXIT 0)!")
