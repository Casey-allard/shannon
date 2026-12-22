#!/usr/bin/env python3
"""Phase 27: verify hitting-plane crystal K, P6 membership, exact values, theory numbers."""
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
import sparse6_lib as S6
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7; N = 7 ** 6; U1 = S6.U1; TH = S6.TH; T6 = TH ** (-6)
v1 = (1, 1, 2, 4, 6, 4); v2 = (5, 3, 2, 1, 5, 6)


def main():
    out = {'u1': U1, 'theta': TH, 'T6': T6}
    K = sorted({tuple((a * v1[j] + b * v2[j]) % P for j in range(6)) for a in range(7) for b in range(7)})
    bad = [k for k in K if k != (0,) * 6 and not any(c in (3, 4) for c in k)]
    D6 = list(itertools.product((0, 1, 6), repeat=6))
    Kset = set(K)
    d6bad = [d for d in D6 if d != (0,) * 6 and d in Kset]
    B6 = list(itertools.product((0, 1, 2, 5, 6), repeat=6))
    b6bad = [d for d in B6 if d != (0,) * 6 and d in Kset]
    H = [y for y in itertools.product(range(7), repeat=6)
         if sum(v1[j] * y[j] for j in range(6)) % P == 0 and sum(v2[j] * y[j] for j in range(6)) % P == 0]
    out['K'] = {'size': len(K), 'basis': [list(v1), list(v2)], 'nonzero_not_hitting_34': len(bad),
                'K_intersect_D6_nonzero': len(d6bad), 'K_intersect_B6_nonzero': len(b6bad),
                'all_nonzero_hit_34': len(bad) == 0, 'K_subset_A6': len(bad) == 0}
    out['Kperp'] = {'size': len(H), 'expected': 7 ** 4}
    p = np.zeros(N)
    idx = {y: i for i, y in enumerate(itertools.product(range(7), repeat=6))}
    for y in H: p[idx[y]] = 1.0 / len(H)
    # direct difference enumeration over H=Kperp
    cnt = {}; Z = 0.0; Za = 0.0; Z2 = 0.0; ZW = 0.0
    for d in H:
        if all(c in (0, 1, 6) for c in d):
            a = sum(1 for c in d if c != 0)
            w = U1 ** a
            cnt[a] = cnt.get(a, 0) + 1
            Z += w; Za += a * w; Z2 += w * w
    Ea = Za / Z
    target = Ea * math.log(1 / U1)
    Cfull = Z2 * (TH ** 12) / (len(H) ** 2)
    Rfull = -math.log(Cfull) - target
    out['direct'] = {'H_size': len(H), 'Z': Z, 'Z_expected_2401theta^-6': len(H) * T6,
                     'Z_residual': Z - len(H) * T6, 'weight_counts_D6_in_H': {str(k): v for k, v in sorted(cnt.items())},
                     'E_a': Ea, 'target': target, 'C_full': Cfull, 'R_full': Rfull,
                     'Wp_constant_value': Z / len(H), 'Wp_minus_T6': Z / len(H) - T6}
    # verify Wp for all y in a few cosets by direct sum over coset? do all y via Fourier claim: sample random y
    rng = np.random.default_rng(27)
    wpres = []
    for _ in range(20):
        y = tuple(rng.integers(7, size=6))
        s = sum(U1 ** sum(1 for j in range(6) if ((y[j] - x[j]) % P) in (1, 6))
                for x in H if all(((y[j] - x[j]) % P) in (0, 1, 6) for j in range(6)))
        wpres.append((s / len(H)) - T6)
    out['Wp_random_y_residuals'] = [float(x) for x in wpres]
    out['Wp_max_random_residual'] = float(max(abs(x) for x in wpres))
    # sequential R_J/R2/R_phi via sparse evaluator
    r = S6.sequential6_sparse(p, support=np.array([idx[y] for y in H]))
    out['sparse6'] = {k: r[k] for k in ['target', 'Ephi', 'Eneg', 'EH', 'Rphi', 'R2', 'Rfull' if 'Rfull' in r else 'R2', 'c', 'c2', 'support_size', 'm']}
    # R_J from rows E_C
    EC = [row['E_C'] for row in r['rows']]
    RJ = float(-sum(math.log(x) for x in EC) - r['target'])
    out['values'] = {'R_J': RJ, 'R2': r['R2'], 'R2_calc_Eneg': r['Eneg'] - r['target'],
                     'R_phi': r['Rphi'], 'R_full': Rfull, 'target': target,
                     'C_full': Cfull, 'E_a': Ea,
                     'H_p': math.log(len(H)), 'L6_6ln_theta': 6 * math.log(TH),
                     'H_minus_L6_correct': math.log(len(H)) - 6 * math.log(TH),
                     'Rfull_le_HminusL': Rfull <= math.log(len(H)) - 6 * math.log(TH),
                     'hierarchy': {'Rfull': Rfull, 'R_J': RJ, 'R2': r['R2'], 'Rphi': r['Rphi'],
                                   'HminusL': math.log(len(H)) - 6 * math.log(TH)}}
    out['lead_comparison'] = {'lead_Ea': 2.012287189, 'lead_Cfull': .3264058684, 'lead_Rfull': -.0653470008,
                              'lead_RJ': .105648767, 'lead_R2': .190253473, 'lead_Rphi': '~.32882',
                              'lead_HminusL_in_brief': 4.47989, 'correct_HminusL': math.log(len(H)) - 6 * math.log(TH),
                              'note': 'H-L=ln2401-6ln(theta)=.5880692707 (w5 audit agrees); brief value 4.47989 appears arithmetic typo'}
    # product n9 K6 + H3 line (1,2,3): additive R_J,R2,Rphi,Rfull
    H3RJ = 0.08125121108865319
    out['n9_product_K6plusH3'] = {'Rfull': Rfull + H3RJ, 'R_J': RJ + H3RJ, 'R2': r['R2'] + H3RJ, 'Rphi': r['Rphi'] + .1524906629536501,
                                  'note': 'direct sum of hitting line n3 H and K6; rate (2+1)/9=1/3; Rfull becomes positive .01590'}
    out['n12_product_two_K6'] = {'Rfull': 2 * Rfull, 'R_J': 2 * RJ, 'R2': 2 * r['R2'], 'Rphi': 2 * r['Rphi'],
                                 'note': 'additive; Rfull remains negative -0.130694'}
    out['theory'] = {
        'hitting_condition': 'K cap B6={0}, B={0,+-1,+-2}; equivalently every nonzero k in K has coordinate in {3,4}=A6 zero modes; implies K cap D6={0}',
        'fourier_proof': 'p uniform Kperp has Fourier support K; W1 eigen zero on +-3, lambda0=7/theta; for nonzero k in K some coord+-3 => lambda_k=0; only zero mode survives giving W^6 p = theta^-6 1',
        'P6_KKT': 'W^6 p=theta^-6 1, m=theta^-6, p>=0,sum1 => p in P6=kerR6 cap Delta (p^T R6 p=0); global u1 minimizer',
        'Rfull_failure': 'R_full=-ln Cfull-target is a full-row collision relaxation; Cfull=E_q[sum_y K_x(y)^2] (or product-collision row) loses prefix correlation; here -lnCfull=1.11961 < target=1.18496 => Rfull=-.065347, while actual H-L=.588069; negative Rfull is a negative lower bound (trivial), not contradiction; invalid as positivity certificate',
        'other_relaxations': 'R_J=.10565,R2=.19025,Rphi=.32882 all positive at this minimizer; hierarchy Rfull<RJ<R2<Rphi<H-L; only R_full fails among these'}
    with open(os.path.join(OUT, '01_verify_crystal.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
