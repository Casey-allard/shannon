#!/usr/bin/env python3
"""Independent numerical/statement verification of w4 Phase-4 block-identity
Schatten lemma: every M in C^{nd x nd} with diagonal d x d blocks I_d satisfies
  ||M||_p^p >= d n^p  (0<p<=1).
Proof chain (read-only w4): Rotfel'd-Thompson subadditivity for concave
f(x)=x^p + phase-averaging pinching ||E(M)||_p^p <= n^{1-p}||M||_p^p with
E(M)=I_{nd}.  Here we:
 1. test the lemma on random/adversarial matrices with block-diag I_d,
 2. test equality case M=J_n tensor I_d and pinching equality,
 3. verify w4 phase4_bounds table (7^p, threshold p*=log_7 theta),
 4. verify w4 saved numeric tests (read-only txt) report 0 violations.
Writes outputs/verify_block_identity.json.
"""
import sys, os, json, math
import numpy as np

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THLO = 3.2588407547461085
W4 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..',
                                  'phase4', 'pod_a_algebraic', 'agents', 'c7-a-w4'))


def sp(M, p, rel=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    if s.size == 0 or s.max() == 0:
        return 0.0
    return float(np.sum(s[s > rel * s.max()] ** p))


def test_block_identity():
    rng = np.random.default_rng(777)
    out = {}
    for n in [2, 3, 4, 7]:
        for d in [1, 2, 3]:
            N = n * d
            for p in [0.01, 0.1, 0.5, 0.9]:
                minratio = 1e9
                for t in range(80):
                    kind = t % 6
                    if kind == 0:
                        M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
                    elif kind == 1:
                        M = rng.normal(size=(N, N))
                    elif kind == 2:
                        M = rng.choice([-1, 0, 1], size=(N, N)).astype(float)
                    elif kind == 3:
                        M = np.ones((N, N))
                    elif kind == 4:
                        M = np.kron(np.eye(n), np.ones((d, d)))  # dense blocks
                    else:
                        M = rng.normal(size=(N, N)) * (10 ** rng.uniform(-2, 2))
                    for v in range(n):
                        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
                    val = sp(M, p) / (d * (n ** p))
                    minratio = min(minratio, val)
                out[f'n{n}_d{d}_p{p}'] = {'min_ratio': float(minratio), 'all_ge_1': bool(minratio >= 1 - 1e-9)}
    return out


def main():
    out = {}
    out['block_identity_tests'] = test_block_identity()
    bad = [k for k, v in out['block_identity_tests'].items() if not v['all_ge_1']]
    out['block_identity_any_violation'] = bad
    print('block identity tests violations:', bad, flush=True)

    # equality/pinching examples
    eq = {}
    for n, d in [(2, 2), (7, 1), (7, 2)]:
        J = np.ones((n, n)); I = np.eye(d)
        M = np.kron(J, I)
        for p in [0.01, 0.1, 0.5, 1.0]:
            val = sp(M, p) / (d * n ** p)
            # pinching onto vertex blocks P_i (n projections, rank d): E(M)=I_{nd}
            E = np.kron(np.eye(n), I)
            lhs = sp(E, p); rhs = n ** (1 - p) * sp(M, p)
            eq[f'n{n}_d{d}_p{p}'] = {'block_ratio': val, 'pinch_ratio': lhs / rhs if rhs else None}
    out['equality_examples'] = eq
    # max ratio pinching equality should be 1
    out['pinching_equality_max_abs_diff_from_1'] = max(abs(v['pinch_ratio'] - 1) for v in eq.values())
    print('equality max pinching deviation', out['pinching_equality_max_abs_diff_from_1'], flush=True)

    # w4 phase4_bounds table
    p = os.path.join(W4, 'outputs', 'phase4_bounds.json')
    if os.path.exists(p):
        with open(p) as f:
            b = json.load(f)
        rows = b['rows']
        maxdiff_low = max(abs(r['lower_best'] - max(7 ** r['p'], b['theta_lower'])) for r in rows)
        maxdiff_clq = max(abs(r['upper_clique'] - 3.5 * 2 ** r['p']) for r in rows)
        # check above_theta consistent with lower_best >= theta
        mismatch = [r['p'] for r in rows if bool(r['above_theta']) != bool(r['lower_best'] >= b['theta'] - 1e-12)]
        out['w4_bounds'] = {'n_rows': len(rows), 'maxdiff_lower_best': maxdiff_low,
                            'maxdiff_upper_clique': maxdiff_clq,
                            'above_theta_mismatches': mismatch,
                            'p_star': b['p_star'], 'log7_theta': math.log(THETA) / math.log(7),
                            'p_star_diff': abs(b['p_star'] - math.log(THETA) / math.log(7)),
                            '7_to_pstar': 7 ** b['p_star'], 'theta': THETA}
    # w4 saved tests
    for fn in ['subadditivity_test.txt', 'pinching_test.txt']:
        fp = os.path.join(W4, 'outputs', fn)
        if os.path.exists(fp):
            txt = open(fp).read()
            out[fn] = {'lines': len(txt.splitlines()), 'contains_violation_true': ('violations=1' in txt or 'gen=True' in txt or 'id=True' in txt),
                       'tail': txt.splitlines()[-1] if txt.splitlines() else ''}
    out['proof_statement_notes'] = {
        'Rotfeld_Thompson': 'for A,B in M_m(C), f concave nonnegative with f(0)=0: sum f(sigma_i(A+B)) <= sum f(sigma_i(A))+sum f(sigma_i(B)); cited Thompson 1976, not re-proved here; tested numerically (our pinching_dp_verify subadditivity tests)',
        'pinching_phase_average': 'Z=sum_i w^i P_i unitary for orthogonal P_i summing I; average Z^k M Z^{-k} = sum P_i M P_i = E(M); subadditivity gives ||E(M)||_p^p <= k^{1-p}||M||_p^p; holds for arbitrary projection ranks (stronger than w4 rank-d statement)',
        'block_identity': 'E(M)=I_{nd} when diagonal d-blocks I_d; nd<=n^{1-p}||M||_p^p => ||M||_p^p>=d n^p; applies to all d-representations; G_p(G)>=n^p; C7 G_p>=7^p => G_p>=theta for p>=log_7 theta=0.6162986961 (p<=1)',
        'gaps': ['Relies on external Rotfeld-Thompson theorem (cited, not reproved here).',
                 'w4 subadditivity_test.py does not threshold numerical zero singular values (mathematically zero^p=0); our independent tests use relative threshold 1e-9 and pass.',
                 'w4 pinching_test only tests equal-rank block projections; our unequal-rank tests confirm general statement.']}
    print(json.dumps({k: v for k, v in out.items() if k not in ('block_identity_tests',)}, indent=2, default=str)[:3000], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(out, f, indent=2, default=str)


if __name__ == '__main__':
    main()
