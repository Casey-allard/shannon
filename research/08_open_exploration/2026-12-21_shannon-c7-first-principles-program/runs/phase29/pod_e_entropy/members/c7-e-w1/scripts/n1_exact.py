#!/usr/bin/env python3
"""Exact n=1 classification of m_1(s) and entropy statistics.

For C7, W_s = I + s A(C7), s in (u1, 1], the global minimiser of p^T W_s p on Delta_7
is unique up to the dihedral/cyclic symmetry, with two explicit rational branches:

  Branch A (support 5, valid on (u1, s_A], s_A = (sqrt(5)-1)/2 = 0.6180339887...):
      S = {0,1,2,3,5}, p = (a,b,b,a,0,c,0),  a=1/(5-s-s^2), b=(1-s)/(5-s-s^2), c=(1+s-s^2)/(5-s-s^2),
      m_A(s) = c = (1+s-s^2)/(5-s-s^2).
  Branch B (support 4, valid on [s_A, 1]):
      S = {0,1,3,5}, p = (a,a,0,b,0,b,0), a=1/(2(2+s)), b=(1+s)/(2(2+s)), m_B(s)=b=(1+s)/(2(2+s)).

At s=1 the uniform laws on the seven maximum independent sets (size 3) are global minimisers
with Delta_1(1)=0; Branch B also gives a KKT minimiser at s=1 with Delta>0 (W_SS singular at s=1).
At s=u1 the exact minimiser face is the 3-dimensional polytope M_1 = Delta ∩ ker(A_1);
the lowest-entropy vertices are the 7 cyclic shifts of p1 = Branch A(u1), giving Delta_1(u1).
"""
import sys, os, math, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import (U1, THETA, solve_frac, W1_frac, W1_float, features, OUT, REPO, states)

S_A = [0, 1, 2, 3, 5]
S_B = [0, 1, 3, 5]

def branch_A(s):
    s = F(s)
    den = 5 - s - s * s
    return dict(m=(1 + s - s * s) / den, S=S_A,
                p={0: 1 / den, 1: (1 - s) / den, 2: (1 - s) / den, 3: 1 / den, 5: (1 + s - s * s) / den})

def branch_B(s):
    s = F(s)
    den = 2 * (2 + s)
    a = 1 / den; b = (1 + s) / den
    return dict(m=b, S=S_B, p={0: a, 1: a, 3: b, 5: b})

def analyze_exact(s):
    """Enumerate all supports, solve KKT over Q, return valid KKT candidates sorted by m."""
    s = F(s)
    W = W1_frac(s)
    out = []
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            k = len(S)
            A = [[W[i][j] for j in S] + [F(-1)] for i in S] + [[F(1)] * k + [F(0)]]
            sol = solve_frac(A, [F(0)] * k + [F(1)])
            if sol is None:
                continue
            p = {S[i]: sol[i] for i in range(k)}; m = sol[k]
            if any(v <= 0 for v in p.values()):
                continue
            Wp = [sum((W[i][j] * p.get(j, F(0)) for j in range(7)), F(0)) for i in range(7)]
            if any(Wp[i] < m for i in range(7) if i not in S):
                continue
            out.append((m, S, p))
    out.sort(key=lambda t: t[0])
    return out

def pvec(pdict):
    p = np.zeros(7)
    for i, v in pdict.items():
        p[i] = float(v)
    return p

# ---------- exact arithmetic in Q[x]/(x^3-x^2-2x+1), x = 2 cos(pi/7) ----------
def qx_add(a, b): return tuple(a[i] + b[i] for i in range(3))
def qx_sub(a, b): return tuple(a[i] - b[i] for i in range(3))
def qx_mul(a, b):
    c = [F(0)] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    # reduce x^4 = x^3 -? from x^3=x^2+2x-1
    # x^4 = x*x^3 = x^3+2x^2-x = (x^2+2x-1)+2x^2-x = 3x^2+x-1
    # reduce degree 4,3
    out = [c[0], c[1], c[2]]
    out[0] += -c[3] + (-1) * c[4]
    out[1] += 2 * c[3] + 1 * c[4]
    out[2] += 1 * c[3] + 3 * c[4]
    return tuple(out)
def qx_neg(a): return tuple(-v for v in a)
def qx_inv(a):
    # solve multiplication matrix M [q]=1
    cols = []
    for e in [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))]:
        cols.append(qx_mul(a, e))
    M = [[cols[j][i] for j in range(3)] for i in range(3)]
    sol = solve_frac(M, [F(1), F(0), F(0)])
    assert sol is not None, 'not invertible in Q(x)'
    return tuple(sol)

def algebraic_checks():
    x = (F(0), F(1), F(0))
    one = (F(1), F(0), F(0))
    # u1 = 1/x = -x^2 + x + 2
    invx = (F(2), F(1), F(-1))
    assert qx_mul(x, invx) == one
    u = invx
    # theta = 7x/(2+x); 1/theta = u*(2+x)/7
    two_plus_x = (F(2), F(1), F(0))
    invtheta = qx_mul(u, two_plus_x)
    invtheta = tuple(v / 7 for v in invtheta)
    # m_A(u) = (1+u-u^2)/(5-u-u^2)
    u2 = qx_mul(u, u)
    num = qx_sub(qx_add(one, u), u2)
    den = qx_sub(qx_sub((F(5), F(0), F(0)), u), u2)
    mA = qx_mul(num, qx_inv(den))
    # theta*u = 7/(2+x)
    theta_u = tuple(v / 7 for v in qx_mul(one, two_plus_x))  # not used
    return dict(
        minimal_polynomial='x^3 - x^2 - 2x + 1 = 0, x=2cos(pi/7)',
        u1_representation='-x^2 + x + 2',
        inv_theta_representation='(%s) + (%s)x + (%s)x^2' % tuple(str(v) for v in invtheta),
        m_A_u1_representation='(%s) + (%s)x + (%s)x^2' % tuple(str(v) for v in mA),
        m_A_u1_equals_inv_theta=bool(mA == invtheta),
        u1_float=float(U1),
    )

def main():
    out = dict(
        u1=U1, theta=THETA, inv_theta=1.0 / THETA,
        branch_A=dict(support=S_A, weights='a=1/(5-s-s^2) on 0,3; b=(1-s)/(5-s-s^2) on 1,2; c=(1+s-s^2)/(5-s-s^2) on 5',
                      m='(1+s-s^2)/(5-s-s^2)', valid='(u1, s_A]'),
        branch_B=dict(support=S_B, weights='a=1/(2(2+s)) on 0,1; b=(1+s)/(2(2+s)) on 3,5',
                      m='(1+s)/(2(2+s))', valid='[s_A, 1]'),
        transition_s_A=float((math.sqrt(5) - 1) / 2),
        transition_s_A_exact='(sqrt(5)-1)/2',
        transition_m=float((math.sqrt(5) - 1) / 4),
        algebraic=algebraic_checks(),
        rational_grid=[],
        features_u1={}, features_s1={},
    )
    # verify the two branch formulas coincide at s_A numerically: both m = s_A/2
    sA = (math.sqrt(5) - 1) / 2
    out['transition_check'] = dict(
        m_A_at_sA=float(branch_A(F(6180339887, 10000000000))['m']),
        m_B_at_sA=float(branch_B(F(6180339887, 10000000000))['m']),
        sA_over_2=sA / 2)
    grid = [F(14, 25), F(29, 50), F(3, 5), F(5, 8), F(13, 20), F(7, 10), F(4, 5), F(9, 10), F(1)]
    for s in grid:
        cands = analyze_exact(s)
        m0 = cands[0][0]
        glob = [c for c in cands if c[0] == m0]
        # select lowest-entropy minimizer among distinguished support types; at s=1 the uniform
        # 3-code has Delta=0 (detected by entropy-energy equality H=-ln m and support size 3).
        best = None; bestH = None
        for m, S, pd in glob:
            H = -sum((float(v) * math.log(float(v)) for v in pd.values()), 0.0)
            key = (len(S), S)
            if best is None or H < bestH - 1e-15:
                best = (m, S, pd); bestH = H
        # at s=1, make sure the size-3 independent-set minimizer is used
        if s == 1:
            chosen = None
            for m, S, pd in glob:
                if len(S) == 3:
                    chosen = (m, S, pd); break
            if chosen is not None: best = chosen
        m, S, pd = best
        p = pvec(pd)
        f = features(p, float(s), 1)
        # exact weight dict as numerator/denominator
        rec = dict(s_exact=str(s), s=float(s), m_num=int(m.numerator), m_den=int(m.denominator), m=float(m),
                   support=list(S), weights={str(i): [int(v.numerator), int(v.denominator)] for i, v in pd.items()},
                   n_global_candidates=len(glob), H=float(f['H']), Delta=float(f['Delta']), Lambda=float(f['Lambda']),
                   E=float(f['E']), Vh=float(f['Vh']), Vara=float(f['Vara']), Varr=float(f['Varr']),
                   Theta=float(f['Theta']), C1=float(f['C1']), Phi=float(f['Phi']), Iq=float(f['Iq']),
                   HYX=float(f['HYX']), qx=float(f['qx']), IXa=float(f['IXa']), Ha=float(f['Ha']))
        # compare against branch formulas
        if s <= F(6180339887, 10000000000):
            ba = branch_A(s)
            rec['branch_formula_match'] = dict(A=bool(ba['m'] == m and tuple(ba['S']) == tuple(S)),
                                               B=bool(branch_B(s)['m'] == m and tuple(branch_B(s)['S']) == tuple(S)))
        else:
            bb = branch_B(s)
            rec['branch_formula_match'] = dict(B=bool(bb['m'] == m and tuple(bb['S']) == tuple(S)))
        out['rational_grid'].append(rec)
    # u1 features at p1 = branch A(u1) (numeric vector from branch formula at high-precision float)
    s = U1
    den = 5 - s - s * s
    p_u1 = np.zeros(7)
    p_u1[0] = 1 / den; p_u1[1] = (1 - s) / den; p_u1[2] = (1 - s) / den; p_u1[3] = 1 / den; p_u1[5] = (1 + s - s * s) / den
    # cyclic shift to {1,2,3,4,6} to match saved p1: shift +1 mod 7
    p_u1s = np.roll(p_u1, 1)
    f = features(p_u1s, U1, 1)
    out['features_u1'] = {k: (float(f[k]) if isinstance(f[k], (int, float, np.floating)) else f[k]) for k in
                          ['m','H','Delta','Lambda','E','Vh','Vara','Varr','Kuu','Theta','C1','Phi','Iq','HYX','IXa','Ha','qx','supp_size']}
    out['features_u1']['W_p_minus_m1_maxabs'] = float(np.max(np.abs(W1_float(U1) @ p_u1s - (1.0 / THETA))))
    # s=1 code uniform on {0,2,4}
    p1c = np.zeros(7); p1c[[0, 2, 4]] = 1.0 / 3.0
    f = features(p1c, 1.0, 1)
    out['features_s1'] = {k: (float(f[k]) if isinstance(f[k], (int, float, np.floating)) else f[k]) for k in
                         ['m','H','Delta','Lambda','E','Vh','Vara','Varr','Kuu','Theta','C1','Phi','Iq','HYX','IXa','Ha','qx','supp_size']}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'n1_exact.json').write_text(json.dumps(out, indent=1) + '\n')
    # concise stdout
    print('algebraic:', out['algebraic'])
    print('transition:', out['transition_check'])
    print('features u1:', {k: round(out['features_u1'][k], 8) for k in ['m','H','Delta','Lambda','Iq','C1','Phi','Theta']})
    for r in out['rational_grid']:
        print(f"s={r['s_exact']:>5} m={r['m_num']}/{r['m_den']} ({r['m']:.10f}) supp={r['support']} D={r['Delta']:.6f} Iq={r['Iq']:.6f} ratio={r['Delta']/max(r['Iq'],1e-300):.5f} match={r['branch_formula_match']}")
    print('wrote', OUT / 'n1_exact.json')

if __name__ == '__main__':
    main()
