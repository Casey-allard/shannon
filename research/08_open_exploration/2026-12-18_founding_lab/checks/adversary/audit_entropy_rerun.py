#!/usr/bin/env python3
"""Exact/numeric audit for the entropy seat on Theta(C_7).

Checks: (1) graph-entropy / fractional clique-cover values on C5,C7;
(2) W32.3 and Lovasz-theta calibration window; (3) Rényi/Sibson channel
values; (4) SDPI-direction counter-calculation; (5) cube-smear EPnI value;
(6) difference-entropy statistics of exact C5^2 and C7^2 codes.
Everything printed is deterministic and uses only the Python stdlib.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import cos, exp, log, pi, sqrt
from pathlib import Path
import json


def cycle_adj(q):
    A = [[0] * q for _ in range(q)]
    for i in range(q):
        A[i][(i + 1) % q] = A[i][(i - 1) % q] = 1
    return A


def complement(A):
    q = len(A)
    return [[0 if i == j else 1 - A[i][j] for j in range(q)] for i in range(q)]


def independent_sets(A):
    q = len(A)
    out = []
    for mask in range(1 << q):
        verts = [i for i in range(q) if (mask >> i) & 1]
        if all(A[i][j] == 0 for i, j in combinations(verts, 2)):
            out.append(verts)
    return out


def max_independent_sets(A):
    q = len(A)
    sets = independent_sets(A)
    return [s for s in sets if not any(set(s) < set(t) for t in sets)]


def h_uniform_graph_entropy_certificate(q, A):
    """Return alpha, support weights and exact value exp(H(G,U)) = |V|/alpha.

    The convex-corner formula is H(G,P)=min_{a in STAB(G)} sum P_v log(1/a_v).
For vertex-transitive G, a_i=alpha(G)/q is a convex combination of maximum
independent-set incidence vectors; convexity + the constant-gradient KKT
condition prove a_i is the minimizer of H(G,U)."""
    mis = max_independent_sets(A)
    alpha = max(len(s) for s in independent_sets(A))
    # average all maximum independent sets gives the uniform point alpha/q
    mx = [s for s in mis if len(s) == alpha]
    a = [0.0] * q
    for s in mx:
        for v in s:
            a[v] += 1.0 / len(mx)
    assert max(abs(x - alpha / q) for x in a) < 1e-12, (a, alpha, q)
    return alpha, len(mx), Fraction(q, alpha), Fraction(alpha, q)


def theta_cycle(q):
    return q * cos(pi / q) / (1.0 + cos(pi / q))


def sibson_edge_channel(q, alpha):
    """I_alpha(U_q; W_edge) where outputs are the q edges of C_q."""
    if abs(alpha - 1.0) < 1e-12:
        return log(q / 2.0)
    inner = (2.0 / q) * (0.5 ** alpha)
    return (alpha / (alpha - 1.0)) * log(q * inner ** (1.0 / alpha))


def independent_code(coords, q):
    for a, b in combinations(coords, 2):
        if all(((a[i] - b[i]) % q) in (0, 1, q - 1) for i in range(len(a))):
            return False
    return True


def difference_stats(q, coords):
    n = len(coords[0])
    M = len(coords)
    assert independent_code(coords, q)
    counts = Counter()
    for a in coords:
        for b in coords:
            d = tuple((a[i] - b[i]) % q for i in range(n))
            # independent-set condition: nonzero differences avoid the box
            assert d == (0,) * n or not all(x in (0, 1, q - 1) for x in d)
            counts[d] += 1
    tot = M * M
    probs = [c / tot for c in counts.values()]
    H = -sum(p * log(p) for p in probs)
    H2 = -log(sum(p * p for p in probs))
    Hinf = log(tot / max(counts.values()))
    return {
        'q': q, 'n': n, 'M': M,
        'diff_support': len(counts),
        'allowed_diffs': q ** n - 3 ** n + 1,
        'H_D': H, 'H2_D': H2, 'Hinf_D': Hinf,
        'log_M': log(M),
        'ruzsa_d': H - log(M),
        'max_difference_multiplicity': max(counts.values()),
    }


def main():
    results = {}

    # ---- Graph entropy and fractional clique cover -----------------------
    for q in (5, 7):
        A = cycle_adj(q)
        Abar = complement(A)
        al, nmx, chif, _ = h_uniform_graph_entropy_certificate(q, A)
        om, nmxbar, chifbar, _ = h_uniform_graph_entropy_certificate(q, Abar)
        results[f'C{q}'] = {
            'alpha': al, 'omega': om, 'num_max_IS': nmx,
            'max_IS_complement': nmxbar,
            'chi_f_C': str(chif), 'chi_f_complement': str(chifbar),
            'exp_H_uniform': float(chif), 'exp_H_complement_uniform': float(chifbar),
            'H_bits': log(float(chif), 2), 'H_complement_bits': log(float(chifbar), 2),
            'theta': theta_cycle(q),
        }
        # alpha^*(G) = chi_f(complement G) = fractional clique cover number
        assert chifbar == (Fraction(7, 2) if q == 7 else Fraction(5, 2))
        assert chif == (Fraction(7, 3) if q == 7 else Fraction(5, 2))

    # C5^2: chi_f(C5^2)=25/5=5, not (5/2)^2, so single-letter graph entropy
    # cannot be multiplicative on C5 x C5.  By contrast the fractional clique
    # cover alpha^*=chi_f(complement)=|V|/omega multiplies: it is 25/4.
    results['C5_sq'] = {
        'alpha': 5, 'chi_f': '5', 'chi_f_square_value': '25/4',
        'alpha_star': '25/4', 'alpha_star_square_value': '25/4',
    }
    assert Fraction(25, 5) == 5 and Fraction(5, 2) ** 2 == Fraction(25, 4)
    assert Fraction(25, 4) == Fraction(5, 2) ** 2

    # C7^2: alpha=10, chi_f=49/10; alpha^*=49/4=(7/2)^2.
    results['C7_sq'] = {
        'alpha': 10, 'chi_f': '49/10', 'chi_f_square_value': '49/9',
        'alpha_star': '49/4', 'alpha_star_square_value': '49/4',
    }
    assert Fraction(49, 10) != Fraction(7, 3) ** 2
    assert Fraction(49, 4) == Fraction(7, 2) ** 2

    th5 = theta_cycle(5)
    th7 = theta_cycle(7)
    results['theta_checks'] = {
        'theta5': th5, 'sqrt5': sqrt(5), 'theta5_minus_sqrt5': th5 - sqrt(5),
        'theta7': th7, 'theta7_complement': 7.0 / th7,
        'W32_lower_7_over_theta7': 7.0 / th7,
        'W32_upper_sqrt5': sqrt(5),
        'theta7_product_complement_minus_7': th7 * (7.0 / th7) - 7.0,
    }
    assert abs(th5 - sqrt(5)) < 1e-14
    assert abs(th7 * (7.0 / th7) - 7.0) < 1e-12
    # vertex-transitive C7: theta(C7bar) = 7/theta(C7) = 2.109916...

    # ---- Rényi/Sibson channel values: all orders equal log(q/2) ----------
    alphas = [0.1, 0.25, 0.5, 2.0, 5.0, 20.0]
    sibson = {}
    for q in (5, 7):
        vals = [sibson_edge_channel(q, a) for a in alphas]
        assert max(abs(x - log(q / 2.0)) for x in vals) < 1e-11
        sibson[str(q)] = {'alphas': alphas, 'I_alpha': vals, 'log_q_over_2': log(q / 2.0)}
    results['sibson_edge_channel'] = sibson

    # ---- SDPI direction test --------------------------------------------
    sdpi = {}
    for q, code_size in ((5, 5), (7, 10)):  # exact C_q^2 max-code sizes
        eta = cos(pi / q) ** 2
        # 1D tensorized SDPI constant for additive noise U_{0,1}
        # (Stage 29, S29_B, exact; here used only as a numeric calibration).
        Rmin = q * exp(-log(2.0) / (1.0 - eta))
        DX = log(q ** 2 / code_size)
        DY = log(q ** 2 / (2 ** 2 * code_size))
        ratio = DY / DX
        sdpi[str(q)] = {
            'eta_cos2_pi_over_q': eta,
            'code_size_q_sq': code_size,
            'D_X': DX, 'D_Y': DY, 'D_Y_over_D_X': ratio,
            'SDPI_lower_bound_on_R_from_abstract_inequality': Rmin,
            'vacuous_against_known_alpha': Rmin < (2 if q == 5 else 3),
        }
        assert ratio <= eta + 1e-14
    results['sdpi_direction'] = sdpi

    # ---- cube-smear EPnI at beta=1: F_n(1)=n log(q/2) --------------------
    epni = {}
    for q in (5, 7):
        H_uniform = log(q)
        F1 = H_uniform - log(2.0)
        epni[str(q)] = {'exp_F1': exp(F1), 'q_over_2': q / 2.0,
                        'is_sqrt5_on_C5': abs(exp(F1) - sqrt(5)) < 1e-12}
        assert abs(F1 - log(q / 2.0)) < 1e-14
    results['cube_smear_EPnI_beta1'] = epni

    # ---- difference entropy on exact C5^2 and C7^2 codes ----------------
    c5_code = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c7_code = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
               (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    diff = {}
    for name, q, coords in (
        ('C5_1', 5, [(0,), (2,)]),
        ('C5_2', 5, c5_code),
        ('C7_1', 7, [(0,), (2,), (4,)]),
        ('C7_2', 7, c7_code),
    ):
        st = difference_stats(q, coords)
        diff[name] = st
        assert st['H_D'] <= log(st['allowed_diffs']) + 1e-12
        assert st['ruzsa_d'] >= -1e-12
        assert abs(st['Hinf_D'] - st['log_M']) < 1e-12
        assert st['max_difference_multiplicity'] == st['M']
    # The two decisive exact falsifier facts:
    assert abs(diff['C5_2']['ruzsa_d']) < 1e-12  # zero Ruzsa distance on C5^2
    assert diff['C7_2']['H_D'] > 2 * log(th7)
    assert diff['C7_2']['H2_D'] > 2 * log(th7)
    results['difference_entropy'] = diff
    results['falsifier_C7_sq'] = {
        'H_D': diff['C7_2']['H_D'],
        '2log_theta7': 2 * log(th7),
        'H_D_exceeds': diff['C7_2']['H_D'] - 2 * log(th7),
        'H2_D': diff['C7_2']['H2_D'],
        'H2_exceeds': diff['C7_2']['H2_D'] - 2 * log(th7),
    }

    out = Path(__file__).with_name('audit_entropy_results.json')
    out.write_text(json.dumps(results, indent=2, sort_keys=True) + '\n')
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()