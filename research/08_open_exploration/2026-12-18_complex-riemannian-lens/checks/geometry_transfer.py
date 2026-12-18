#!/usr/bin/env python3
"""GEOMETRY seat, items 2 and 4: the transfer-matrix ("time along a run") picture, the path ladder, the pins, and the
{p,3} curvature trichotomy test.

1. det(I + s A(P_k)) = s^k U_k(1/(2s)) (Chebyshev U) and det(I + s A(C_n)) = 2 s^n (T_n(1/(2s)) - (-1)^n), exactly.
2. Smallest positive root of det(I + s A(P_k)) is s_k = 1/(2cos(pi/(k+1))); s_k = u1(C_{k+1}) for even k.
3. Normalised transfer matrix N(s) = T(s)/s in SL(2,R), T = [[1,-s^2],[1,0]]: trace 1/s; elliptic iff s > 1/2; its
   fixed point in the upper half-plane is z(s) = s e^{i theta(s)}, cos theta = 1/(2s), and it rotates H^2 by 2 theta;
   N(s_k)^(k+1) = -I exactly (k = 2..6).
4. The formal {p,3} map p(s) = pi/theta(s): curvature sign of the (2,3,p) triangle = sign(s - 1/sqrt3) (a tautology);
   status of C_p versus curvature (C8, C10: hyperbolic but perfect); only C5 is self-complementary among cycles.
5. (2,3,7) test: N(1) has order 3 and N(u1) order 7 in PSL(2,R), but N(u1) N(1)^{-1} and N(u1) N(1) are not of order 2,
   and the fixed points are not at the (2,3,7) side length: no triangle-group configuration.
6. Angles: Lovasz umbrella angles versus dodecahedral/icosahedral and {7,3} invariants (field coincidences only).
7. Signed representation at s = 3/5: seven unit space-like vectors in R^{5,2} with Minkowski-type Gram I + sA.
"""
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

OUT = Path(__file__).with_suffix('.json')
res = {}
s, x = sp.symbols('s x')

# 1. determinants
ok_path, ok_cyc = [], []
for k in range(1, 13):
    M = sp.Matrix(k, k, lambda i, j: 1 if i == j else (s if abs(i - j) == 1 else 0))
    ok_path.append(sp.expand(M.det() - sp.expand(s ** k * sp.chebyshevu(k, 1 / (2 * s)))) == 0)
for n in range(3, 12):
    M = sp.Matrix(n, n, lambda i, j: 1 if i == j else (s if (i - j) % n in (1, n - 1) else 0))
    ok_cyc.append(sp.expand(M.det() - sp.expand(2 * s ** n * (sp.chebyshevt(n, 1 / (2 * s)) - (-1) ** n))) == 0)
res['det_path_equals_s^k_U_k(1/2s)_k=1..12'] = all(ok_path)
res['det_cycle_equals_2s^n(T_n(1/2s)-(-1)^n)_n=3..11'] = all(ok_cyc)
print('det(I+sA(P_k)) = s^k U_k(1/(2s)) for k=1..12:', all(ok_path), '| det(I+sA(C_n)) = 2 s^n (T_n(1/(2s)) - (-1)^n) for n=3..11:', all(ok_cyc))
assert all(ok_path) and all(ok_cyc)

# 2. thresholds
ladder = []
for k in range(2, 11):
    D = sp.Poly(sp.expand(s ** k * sp.chebyshevu(k, 1 / (2 * s))), s)
    pos = sorted(float(r) for r in sp.Poly(D, s).nroots(n=30) if abs(sp.im(r)) < 1e-20 and sp.re(r) > 0)
    sk = 1 / (2 * math.cos(math.pi / (k + 1)))
    ladder.append({'k': k, 's_k': sk, 'smallest_positive_root': pos[0], 'even': k % 2 == 0,
                   'equals_u1_of_C%d' % (k + 1) if k % 2 == 0 else 'odd': True})
    assert abs(pos[0] - sk) < 1e-12
for k in range(2, 7):   # exact: D_k(s_k) = 0
    sk = 1 / (2 * sp.cos(sp.pi / (k + 1)))
    assert sp.minimal_polynomial(sp.expand(sk ** k * sp.chebyshevu(k, 1 / (2 * sk))), x) == x
res['ladder'] = ladder
print('path ladder s_k = 1/(2cos(pi/(k+1))):', ['P%d %.6f%s' % (r['k'], r['s_k'], ' (=u1 of C%d)' % (r['k'] + 1) if r['even'] else '') for r in ladder])

# 3. SL(2,R) transfer
def N(t):
    return sp.Matrix([[1 / t, -t], [1 / t, 0]])


orders = []
for k in range(2, 7):
    sk = 1 / (2 * sp.cos(sp.pi / (k + 1)))
    P = N(sk) ** (k + 1)
    is_minus_I = all(sp.minimal_polynomial(sp.simplify(e), x) == x for e in (P + sp.eye(2)))
    lower = [all(sp.minimal_polynomial(sp.simplify(e), x) == x for e in (N(sk) ** j + sp.eye(2))) for j in range(1, k + 1)]
    orders.append({'k': k, 'N(s_k)^(k+1) == -I': is_minus_I, 'no smaller power is -I': not any(lower)})
    assert is_minus_I and not any(lower)
res['transfer_orders'] = orders
print('N(s_k)^(k+1) = -I exactly (order k+1 in PSL(2,R)) for k=2..6:', all(o['N(s_k)^(k+1) == -I'] for o in orders))
fp = []
for sv in (0.6, 1 / (2 * math.cos(math.pi / 7)), 0.5 * (5 ** 0.5 - 1), 1.0, 2.0):
    a, b, c, d = 1 / sv, -sv, 1 / sv, 0.0
    z = complex(0.5, math.sqrt(4 * sv * sv - 1) / 2)
    mob = (a * z + b) / (c * z + d)
    th = math.acos(1 / (2 * sv))
    fp.append({'s': sv, 'trace': a + d, 'fixed_point': [z.real, z.imag], 'mobius_residual': abs(mob - z),
               'z_equals_s_e^{i theta}': abs(z - sv * complex(math.cos(th), math.sin(th))), 'rotation_angle_deg': math.degrees(2 * th),
               'max_run_L(s)': math.floor(math.pi / th + 1e-12) - 1})
    print('s=%.6f: tr N = %.6f (elliptic), fixed point z = %.6f + %.6f i = s e^{i theta} (err %.1e), rotation of H^2 by %.4f deg, '
          'max allowed run floor(pi/theta)-1 = %d' % (sv, a + d, z.real, z.imag, abs(z - sv * complex(math.cos(th), math.sin(th))),
                                                       math.degrees(2 * th), fp[-1]['max_run_L(s)']))
    assert abs(mob - z) < 1e-12
res['fixed_points'] = fp

# 4. {p,3} map and the status table
tri = []
for p in range(3, 12):
    sp_ = 1 / (2 * math.cos(math.pi / p))
    curv = 1 / 2 + 1 / 3 + 1 / p - 1
    kind = 'spherical' if curv > 1e-15 else ('Euclidean' if abs(curv) < 1e-15 else 'hyperbolic')
    status = {3: 'Theta=1 (trivial)', 4: 'perfect, Theta=2', 5: 'Theta=sqrt5 (Lovasz)', 6: 'perfect, Theta=3', 7: 'OPEN',
              8: 'perfect, Theta=4', 9: 'OPEN', 10: 'perfect, Theta=5', 11: 'OPEN'}[p]
    selfc = (p == p * (p - 3) // 2)
    tri.append({'p': p, 's_p=u1(C_p)': sp_, '{p,3}': kind, 'sign(s_p - 1/sqrt3)': (sp_ > 3 ** -0.5) - (sp_ < 3 ** -0.5),
                'C_p status': status, 'self-complementary': selfc})
    print('C%-2d u1(C_p)=%.6f  {%d,3} %-10s  sign(s_p - 1/sqrt3)=%+d  status: %-22s self-complementary: %s' %
          (p, sp_, p, kind, tri[-1]['sign(s_p - 1/sqrt3)'], status, selfc))
res['trichotomy_table'] = tri

# 5. (2,3,7) test
u1 = 1 / (2 * math.cos(math.pi / 7))
Nn = lambda t: np.array([[1 / t, -t], [1 / t, 0.0]])
b3, c7 = Nn(1.0), Nn(u1)
assert np.allclose(np.linalg.matrix_power(b3, 3), -np.eye(2)) and np.allclose(np.linalg.matrix_power(c7, 7), -np.eye(2))
traces = {'tr(N(u1) N(1)^-1)': float(np.trace(c7 @ np.linalg.inv(b3))), 'tr(N(u1) N(1))': float(np.trace(c7 @ b3)),
          'tr(N(u1)^-1 N(1))': float(np.trace(np.linalg.inv(c7) @ b3)), 'tr(N(1) N(u1))': float(np.trace(b3 @ c7))}
d_fixed = math.log((math.sqrt(3) / 2) / (math.sqrt(4 * u1 * u1 - 1) / 2))
d_237 = math.acosh(1 / math.tan(math.pi / 3) / math.tan(math.pi / 7))
res['237_test'] = {'traces_of_products (order 2 needs 0)': traces, 'hyperbolic_distance_z(1)_z(u1)': d_fixed,
                   '(2,3,7)_side_between_order3_and_order7_vertices': d_237}
print('(2,3,7) test: traces of products', {k: round(v, 6) for k, v in traces.items()}, '(order-2 elements have trace 0);',
      'd_H(z(1), z(u1)) = ln(sqrt3/tan(pi/7)) = %.12f vs (2,3,7) side %.12f' % (d_fixed, d_237))
assert all(abs(v) > 0.1 for v in traces.values())

# 6. angles
th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
ang = {'C5 umbrella handle angle (R^3)': math.degrees(math.acos(5 ** -0.25)),
       'C7 Lovasz handle angle (R^5, s=u1)': math.degrees(math.acos(math.sqrt(1 / th7))),
       'C7bar umbrella half-angle (R^3, Stage 35 H3)': math.degrees(math.acos(math.sqrt(math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))))),
       'adjacent ribs C5 umbrella (arccos 1/phi)': math.degrees(math.acos(0.5 * (5 ** 0.5 - 1))),
       'adjacent ribs C7 at u1 (arccos u1)': math.degrees(math.acos(u1)),
       'dodecahedron dihedral': math.degrees(math.acos(-5 ** -0.5)), 'icosahedron central (adjacent vertices)': math.degrees(math.acos(5 ** -0.5)),
       'Euclidean heptagon interior': 180 * 5 / 7, '{7,3} vertex angle': 120.0, 'Euclidean pentagon interior': 108.0}
hyp = {'{7,3} cosh R (centre-vertex)': 1 / math.tan(math.pi / 7) / math.tan(math.pi / 3),
       '{7,3} cosh r (centre-edge)': math.cos(math.pi / 3) / math.sin(math.pi / 7),
       '{7,3} cosh(l/2) (half edge)': math.cos(math.pi / 7) / math.sin(math.pi / 3)}
theta_nums = {'theta(C7)': th7, 'theta(C7bar)=1+2u1': 1 + 2 * u1, 'u1': u1, '1/theta': 1 / th7, '2cos(pi/7)': 2 * math.cos(math.pi / 7)}
close = []
POLY = ('dodecahedron dihedral', 'icosahedron central (adjacent vertices)', 'Euclidean heptagon interior', '{7,3} vertex angle',
        'Euclidean pentagon interior')     # angles defined independently of theta (the Lovasz angles are excluded: self-matches)
for a, va in list(hyp.items()) + [(k, math.cos(math.radians(ang[k]))) for k in POLY]:
    for b, vb in theta_nums.items():
        if abs(va - vb) < 1e-6:
            close.append((a, b))
res['angles_deg'] = ang
res['hyperbolic_{7,3}'] = hyp
res['exact_numerical_matches_{7,3}_or_angle_cosines_vs_theta_numbers'] = close
res['note_C5'] = 'cos^2(C5 umbrella angle) = 1/sqrt5 = cos(icosahedral central angle): both are 1/sqrt5 in Q(sqrt5); field coincidence'
print('angles (deg):', {k: round(v, 4) for k, v in ang.items()})
print('{7,3} invariants:', {k: round(v, 6) for k, v in hyp.items()}, '; matches with theta-numbers:', close)

# 7. signed orthonormal representation in R^{5,2} at s = 3/5
sv = 0.6
lam = 1 + 2 * sv * np.cos(2 * np.pi * np.arange(7) / 7)
U = np.array([[math.sqrt(lam[0] / 7), math.sqrt(2 * lam[1] / 7) * math.cos(2 * math.pi * j / 7), math.sqrt(2 * lam[1] / 7) * math.sin(2 * math.pi * j / 7),
               math.sqrt(2 * lam[2] / 7) * math.cos(4 * math.pi * j / 7), math.sqrt(2 * lam[2] / 7) * math.sin(4 * math.pi * j / 7),
               math.sqrt(-2 * lam[3] / 7) * math.cos(6 * math.pi * j / 7), math.sqrt(-2 * lam[3] / 7) * math.sin(6 * math.pi * j / 7)] for j in range(7)])
eta = np.diag([1, 1, 1, 1, 1, -1, -1])
G = U @ eta @ U.T
A = np.zeros((7, 7))
for i in range(7):
    A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
err = np.abs(G - (np.eye(7) + sv * A)).max()
res['signed_ONR_R52_at_0.6'] = {'gram_error': float(err), 'time_like_plane': 'span of Re/Im of chi_3 (Fourier mode 3)'}
print('s=3/5: seven unit space-like vectors in R^{5,2} (time-like plane = chi_3 complex line) with Q-Gram = I + sA: error %.1e' % err)
assert err < 1e-14
OUT.write_text(json.dumps(res, indent=1, default=lambda o: o.item() if isinstance(o, (np.integer, np.floating, np.bool_)) else str(o)) + '\n')
print('wrote', OUT.name)
