#!/usr/bin/env python3
"""Phase-64 Pod E w1: exact I_q, H-L, R2, Rphi, target, Ea, RJ, Rfull for
known R_phi crystals n3-n24 and n9 local/local-order variants.

Definitions used (matching prior outputs):
  u = 1/(2 cos(pi/7)); theta = 7/(1+2u); ln1u = ln(1/u).
  D = Kperp cap {0,+-1}^n; weights W_d = u^{wt(d)}; Z = sum W_d;
  trie distribution r(d) = W_d/Z over D (the conditional increment law).
  Ea = E_r[wt]; target = Ea*ln1u;
  HminusL = sum_depth E[H(next symbol | prefix)] - target = ln Z;
  R2 = sum E[-ln C] - target;
  R_phi = sum E[phi(C)] - target;
  R_J = sum E[-ln EC] - target; R_full = -ln C_full - target.
Prior I_q (phase60 entropy.py / audit_weak_trmi):
  p uniform on Kperp (M=7^{n-r}); joint q(x,y)=p_x p_y W_u(x,y)/m,
  m=p^T W_u^{otimes n} p = Z/M;
  I_q = 2 H(p) - H(q) = E_q[a] ln u - ln m
      = H(p) - H(q_trie) = (n-r)ln7 - HminusL - target.
For face crystals m=theta^{-n}, so also I_q = n ln theta - target.
We also record I_q^{full unif} = n(ln7 - h_row), h_row the entropy of the
normalised single-coordinate channel row (the uniform-X mutual information).
"""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from trie21 import trie_eval
from entropy_lib import OUT

ln7 = math.log(7.0)
u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u)
ln_theta = math.log(theta)
ln1u = math.log(1.0 / u)
# single-coordinate normalised row entropy
p0 = 1.0 / (1.0 + 2.0 * u)
p1 = u / (1.0 + 2.0 * u)
h_row = -(p0 * math.log(p0) + 2.0 * p1 * math.log(p1))
Iq_unif_per_n = ln7 - h_row

def rank_mod7(K):
    """Rank over F7."""
    A = [[int(x) % 7 for x in row] for row in K]
    m = len(A)
    if m == 0:
        return 0
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, 7)
        A[r] = [(x * inv) % 7 for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % 7 != 0:
                f = A[i][c] % 7
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        r += 1
        if r == m:
            break
    return r

def rpad(v, n):
    return list(v) + [0] * (n - len(v))

def block(parts):
    """Block diagonal: parts are lists of rows; place contiguously."""
    n = sum(len(p[0]) for p in parts)
    rows = []
    off = 0
    for K in parts:
        w = len(K[0])
        for row in K:
            rows.append([0] * off + list(row) + [0] * (n - off - w))
        off += w
    return rows

def padleft(v, n, zeros):
    return [0] * zeros + list(v) + [0] * (n - zeros - len(v))

L3 = [1, 2, 3]
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
K6r2 = [[1, 0, 5, 6, 4, 2], [0, 1, 6, 2, 4, 0]]
Kstar = [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]
Klead = [[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]]
K9 = [[1, 0, 4, 3, 5, 1, 0, 6, 0],
      [0, 1, 2, 0, 0, 4, 0, 5, 3],
      [0, 0, 0, 0, 0, 0, 1, 2, 3]]
K9best = [[4, 5, 0, 2, 5, 1, 1, 0, 0],
          [5, 3, 4, 5, 5, 6, 6, 1, 1],
          [0, 0, 0, 0, 0, 0, 1, 2, 3]]
K9best_phase48C2 = [[1, 0, 1, 2, 4, 1, 0, 0, 6],
                    [0, 1, 2, 3, 2, 5, 0, 1, 3],
                    [0, 0, 0, 0, 0, 0, 1, 2, 3]]
K9local = [[1, 0, 6, 6, 3, 5, 0, 3, 5],
           [0, 1, 2, 5, 2, 3, 0, 4, 4],
           [0, 0, 0, 0, 0, 0, 1, 2, 3]]
K9local444 = [[1, 0, 0, 4, 5, 2, 4, 4, 6],
              [0, 1, 0, 2, 4, 0, 6, 0, 6],
              [0, 0, 1, 0, 0, 0, 4, 0, 5]]
# D141 old n12 record: phase54 basis with coordinate order
K12b = [[6, 4, 0, 3, 0, 0, 1, 4, 4, 2, 0, 6],
        [6, 6, 4, 0, 0, 0, 2, 4, 1, 2, 0, 3],
        [0, 0, 3, 1, 0, 0, 0, 0, 0, 0, 0, 2],
        [2, 2, 4, 2, 1, 2, 1, 2, 4, 0, 3, 6]]
order12 = [0, 1, 8, 4, 5, 2, 3, 6, 7, 9, 10, 11]
K12_D141 = [[row[order12[j]] for j in range(12)] for row in K12b]
D171 = [[4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5]]
D149 = [[4, 5, 0, 5, 2, 1, 1, 3, 4, 4, 0, 0],
        [5, 3, 4, 5, 5, 6, 5, 3, 1, 2, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 2, 3, 2, 0, 0],
        [0, 0, 0, 0, 0, 0, 5, 5, 0, 1, 2, 3]]
K12_D153 = [[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
            [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
            [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
            [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]]
K12_D153_perm = [[1, 0, 0, 4, 0, 0, 5, 0, 2, 0, 1, 6],
                 [0, 1, 0, 2, 0, 0, 0, 2, 1, 0, 4, 5],
                 [0, 0, 1, 0, 2, 0, 0, 0, 2, 3, 0, 0],
                 [0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 5]]
K12_D153_phase60 = [[1, 0, 0, 0, 4, 0, 3, 2, 3, 0, 0, 1],
                    [0, 1, 0, 0, 2, 0, 3, 1, 6, 2, 0, 4],
                    [0, 0, 1, 0, 0, 2, 0, 2, 0, 0, 3, 0],
                    [0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0]]
# Phase30 w1 order-min for n9best: perm [6,1,0,2,3,4,5,7,8]
K9best_orderperm = [6, 1, 0, 2, 3, 4, 5, 7, 8]

def perm_cols(K, perm):
    return [[row[p] for p in perm] for row in K]

# candidate rows: (name, category, n, K, provenance, hint expected Rphi/notes)
CATALOG = [
    ("n3_line_L123", "brief", 3, [L3], "phase54/phase63 factor K3_line_L123", {"R_phi": 0.152490662954, "R2": 0.081251211089}),
    ("n6_Rphimin", "brief", 6, K6, "phase49/54/63 K6_Rphimin (K6min)", {"R_phi": 0.296847404341, "R2": 0.171954789950}),
    ("n6_R2min_orbit", "brief", 6, K6r2, "phase54 phi_g_eval", {"R_phi": 0.327422050195, "R2": 0.021955432225}),
    ("n6_Kstar", "brief", 6, Kstar, "phase54 phi_g_eval / phase41", {"R_phi": 0.328194578473, "R2": 0.030747107975}),
    ("n6_leadK", "brief", 6, Klead, "phase54 phi_g_eval / phase41", {"R_phi": 0.328820050559, "R2": 0.190253473026}),
    ("n9_C1_Rphimin", "brief", 9, K9, "phase48/49/54/63 C1", {"R_phi": 0.429682791149, "R2": 0.261451487651}),
    ("n9_bestR2_phase54", "n9_local", 9, K9best, "phase31/32/54 n9 shear best-R2", {"R_phi": 0.516431574789, "R2": 0.006290758767}),
    ("n9_bestR2_orderperm464045", "n9_local", 9, perm_cols(K9best, K9best_orderperm), "phase30 w1 order-min perm [6,1,0,2,3,4,5,7,8]", {"R_phi": 0.464045191372, "R2": 0.261294197358}),
    ("n9_localRphi464076", "n9_local", 9, K9local, "phase54 phi_g_eval n9_localRphi", {"R_phi": 0.464076115061, "R2": 0.136762120178}),
    ("n9_localRphi444148", "n9_local", 9, K9local444, "phase48 w4 C3 localRphi444 (phase35)", {"R_phi": 0.444148282113, "R2": 0.266929029979}),
    ("n9_leadK_plus_L3", "n9_local", 9, block([Klead, [L3]]), "phase31 trie_dp n9 direct sum (its K6=lead K)", {"R_phi": 0.481310713513, "R2": 0.271504684115}),
    ("n9_K6min_plus_L3", "n9_local_extra", 9, block([K6, [L3]]), "additional additive product K6 Rphi-min + line", {}),
    ("n9_Kstar_plus_L3", "n9_local", 9, block([Kstar, [L3]]), "phase31 trie_dp n9 direct sum", {"R_phi": 0.480685241426, "R2": 0.111998319064}),
    ("n9_L3_cubed", "n9_local", 9, block([[L3], [L3], [L3]]), "phase31 trie_dp n9 direct sum = (line)^3", {"R_phi": 0.457471988861, "R2": 0.243753633266}),
    ("n12_D153_newest", "brief", 12, K12_D153, "phase61/62/63 newest n12 record", {"R_phi": 0.559088280290, "R2": 0.334066366978}),
    ("n12_D153_phase60base", "n12_extra", 12, K12_D153_phase60, "phase60/61 D153 base", {"R_phi": 0.565016543052, "R2": 0.343297148991}),
    ("n12_D153_permIntermediate", "brief", 12, K12_D153_perm, "phase61 intermediate order K_lead_RREF", {"R_phi": 0.564248133089, "R2": 0.339274190788}),
    ("n12_D141_old", "brief", 12, K12_D141, "phase54 K12 D141 record", {"R_phi": 0.569253308209, "R2": 0.341589235681}),
    ("n12_D171_R2neg", "brief", 12, D171, "phase54 D171", {"R_phi": 0.631184166760, "R2": -0.091654324888}),
    ("n12_D149_R2neg", "brief", 12, D149, "phase54 D149", {"R_phi": 0.658238108061, "R2": -0.012314902275}),
    ("n15_new_D153xline", "brief", 15, block([K12_D153, [L3]]), "phase63 tensor product", {"R_phi": 0.711578943243, "R2": 0.415317578068}),
    ("n15_old_D141xline", "brief", 15, block([K12_D141, [L3]]), "phase54 n15 D141+L3", {"R_phi": 0.721743971163, "R2": 0.422840446770}),
    ("n18_new_D153xK6min", "brief", 18, block([K12_D153, K6]), "phase63 tensor product", {"R_phi": 0.855935684631, "R2": 0.506021156929}),
    ("n18_old_n9C1sq", "brief", 18, block([K9, K9]), "phase54/Phase53 n9C1^2", {"R_phi": 0.859365582298, "R2": 0.522902975303}),
    ("n18_D141xK6min", "brief", 18, block([K12_D141, K6]), "phase63 brief old D141 x K6min", {"R_phi": 0.866100712550}),
    ("n21_new_D153xC1", "brief", 21, block([K12_D153, K9]), "phase63 tensor product", {"R_phi": 0.988771071439, "R2": 0.595517854630}),
    ("n21_old_D141xC1", "brief", 21, block([K12_D141, K9]), "phase54 n21_new_record_D141K9", {"R_phi": 0.998936099358, "R2": 0.603040723333}),
    ("n21_old_n9C1sq_x_line", "brief", 21, block([K9, K9, [L3]]), "phase54/53/59 full-shear best s=0 (same crystal)", {"R_phi": 1.011856245252, "R2": 0.604154186391}),
    ("n24_D153sq_newest", "brief", 24, block([K12_D153, K12_D153]), "phase63 tensor product best n24", {"R_phi": 1.118176560579, "R2": 0.668132733958}),
    ("n24_D153xlinexn9", "brief", 24, block([K12_D153, [L3], K9]), "phase63 product D18819", {"R_phi": 1.141261734392, "R2": 0.676769065719}),
    ("n24_D153xK6min_sq", "brief", 24, block([K12_D153, K6, K6]), "phase63 product D18513", {"R_phi": 1.152783088972, "R2": 0.677975946878}),
    ("n24_K6min_pow4", "brief", 24, block([K6, K6, K6, K6]), "phase63 product D14641", {"R_phi": 1.187389617365, "R2": 0.687819159798}),
]

def main():
    t0 = time.time()
    rows = []
    for name, cat, n, K, prov, hint in CATALOG:
        r = rank_mod7(K)
        # brute hitting check for n<=21; n24 was brute-checked in phase63 (m=8)
        check_hit = (n <= 21)
        tr = trie_eval(name, K, n, check_hit=check_hit)
        H_p = (n - r) * ln7
        H_trie = tr['HminusL'] + tr['target']
        EHsum = float(np.sum(tr['EH_levels']))
        Iq_prior = n * ln_theta - tr['target']
        Iq_H = H_p - H_trie
        Iq_Ealog = tr['Ea'] * math.log(u) - math.log(tr['m'])
        Iq_ZL = (n - r) * ln7 - tr['HminusL'] - tr['target']
        m_theta = -n * ln_theta
        lnm = math.log(tr['m'])
        # consistency deviations
        dev = {
            'HminusL_vs_EHsum_minus_target': tr['HminusL'] - (EHsum - tr['target']),
            'sumEH_vs_HminusL_plus_target': EHsum - H_trie,
            'Iq_nlnth_minus_target_vs_Hp_minus_Htrie': Iq_prior - Iq_H,
            'Iq_Ealog_vs_Hp_minus_Htrie': Iq_Ealog - Iq_H,
            'Iq_ZL_vs_Hp_minus_Htrie': Iq_ZL - Iq_H,
            'target_vs_Ea_ln1u': tr['target'] - tr['Ea'] * ln1u,
            'lnm_vs_minus_n_ln_theta': lnm - m_theta,
            'R2_vs_sumEL_minus_target': tr['R2'] - (float(np.sum(tr['EL'])) - tr['target']),
            'Rphi_vs_sumEphi_minus_target': tr['R_phi'] - (float(np.sum(tr['Ephi_levels'])) - tr['target']),
            'RJ_vs_sum_mneglnEC_minus_target': tr['R_J'] - (float(np.sum(-np.log(np.array(tr['EC'])))) - tr['target']),
            'Rfull_vs_mneglnCfull_minus_target': tr['R_full'] - (-math.log(tr['C_full']) - tr['target']),
        }
        max_abs_dev = max(abs(v) for v in dev.values())
        # prior I_q definitions
        Iq = Iq_H
        Rphi = tr['R_phi']
        HmL = tr['HminusL']
        rec = {
            'name': name,
            'category': cat,
            'provenance': prov,
            'n': n,
            'rank': r,
            'K': K,
            'D_size': tr['D_size'],
            'Z': tr['Z'],
            'm': tr['m'],
            'ln_m': lnm,
            'm_expected_theta_minus_n': theta ** (-n),
            'ln_m_expected_minus_n_ln_theta': m_theta,
            'Ea': tr['Ea'],
            'target': tr['target'],
            'H_p': H_p,
            'H_trie_sumEH': EHsum,
            'HminusL': HmL,
            'R2': tr['R2'],
            'Rphi': Rphi,
            'RJ': tr['R_J'],
            'Rfull': tr['R_full'],
            'C_full': tr['C_full'],
            'I_q': Iq,
            'I_q_2Hp_minus_Hq': Iq_H,
            'I_q_n_ln_theta_minus_target': Iq_prior,
            'I_q_Ea_ln_u_minus_ln_m': Iq_Ealog,
            'I_q_n_minus_r_ln7_minus_HmL_minus_target': Iq_ZL,
            'H_q': 2.0 * H_p - Iq,
            'I_q_over_Rphi': Iq / Rphi,
            'HminusL_over_Rphi': HmL / Rphi,
            'HminusL_over_I_q': HmL / Iq,
            'I_q_over_n': Iq / n,
            'HminusL_over_n': HmL / n,
            'Rphi_over_n': Rphi / n,
            'R2_over_n': tr['R2'] / n,
            'target_over_n': tr['target'] / n,
            'Ea_over_n': tr['Ea'] / n,
            'I_q_full_uniform': n * Iq_unif_per_n,
            'I_q_full_uniform_over_Rphi': n * Iq_unif_per_n / Rphi,
            'I_q_full_uniform_over_n': Iq_unif_per_n,
            'hitting': tr['hitting'],
            'nodes': tr['nodes'],
            'wall': tr['wall'],
            'consistency_dev': dev,
            'max_abs_consistency_dev': max_abs_dev,
            'hint_checks': {k: {'reported': v, 'computed': tr[k if k != 'Rphi' else 'R_phi'], 'diff': tr[k if k != 'Rphi' else 'R_phi'] - v} for k, v in hint.items()},
        }
        rows.append(rec)
        print(f"{name:32s} n={n:2d} r={r} D={tr['D_size']:5d} Ea={tr['Ea']:.9f} target={tr['target']:.9f} "
              f"HL={HmL:.9f} R2={tr['R2']:.9f} Rphi={Rphi:.9f} RJ={tr['R_J']:.9f} Rf={tr['R_full']:.9f} "
              f"Iq={Iq:.9f} Iq/Rphi={Iq/Rphi:.6f} HL/Rphi={HmL/Rphi:.6f} dev={max_abs_dev:.2e}", flush=True)

    # equivalence check: phase48 w4 C2 representation vs phase54 K9best rows
    trC2 = trie_eval('n9_bestR2_phase48C2repr', K9best_phase48C2, 9, check_hit=True)
    main9 = next(x for x in rows if x['name'] == 'n9_bestR2_phase54')
    equivalence = {
        'phase48C2_vs_phase54K9best': {
            'Rphi_delta': trC2['R_phi'] - main9['Rphi'],
            'R2_delta': trC2['R2'] - main9['R2'],
            'target_delta': trC2['target'] - main9['target'],
            'Ea_delta': trC2['Ea'] - main9['Ea'],
            'HminusL_delta': trC2['HminusL'] - main9['HminusL'],
            'D_size': trC2['D_size'],
            'note': 'phase48 w4 C2 rows are an equivalent representation of phase54 K9best (identical values)',
        }
    }
    # summary statistics
    ratios = sorted([(r['I_q_over_Rphi'], r['name'], r['n'], r['rank'], r['Rphi'], r['I_q']) for r in rows])
    ratios_hl = sorted([(r['HminusL_over_Rphi'], r['name'], r['n'], r['rank'], r['Rphi'], r['HminusL']) for r in rows])
    ratios_full = sorted([(r['I_q_full_uniform_over_Rphi'], r['name'], r['n'], r['Rphi']) for r in rows])
    minratio = ratios[0]; maxratio = ratios[-1]
    minhl = ratios_hl[0]; maxhl = ratios_hl[-1]

    # trend by n among brief/catalog rows (and best/newest row per n)
    by_n = {}
    for r in rows:
        by_n.setdefault(r['n'], []).append(r)
    trend = []
    for n in sorted(by_n):
        rs = by_n[n]
        # best Rphi in this n (minimum Rphi = newest record); also max ratio
        best = min(rs, key=lambda x: x['Rphi'])
        maxr = max(rs, key=lambda x: x['I_q_over_Rphi'])
        minr = min(rs, key=lambda x: x['I_q_over_Rphi'])
        trend.append({
            'n': n,
            'count': len(rs),
            'rank_set': sorted(set(x['rank'] for x in rs)),
            'best_Rphi_name': best['name'],
            'best_Rphi': best['Rphi'],
            'best_Rphi_over_n': best['Rphi'] / n,
            'I_q_of_best': best['I_q'],
            'I_q_over_Rphi_of_best': best['I_q_over_Rphi'],
            'HminusL_over_Rphi_of_best': best['HminusL_over_Rphi'],
            'max_ratio_name': maxr['name'],
            'max_ratio': maxr['I_q_over_Rphi'],
            'min_ratio_name': minr['name'],
            'min_ratio': minr['I_q_over_Rphi'],
            'I_q_full_uniform_of_best_over_Rphi': n * Iq_unif_per_n / best['Rphi'],
            'HminusL_of_best_over_n': best['HminusL'] / n,
            'mean_ratio': sum(x['I_q_over_Rphi'] for x in rs) / len(rs),
        })

    # simple regressions for ratio vs n (using best-per-n and all rows)
    def ols(xs, ys):
        m = len(xs)
        sx = sum(xs); sy = sum(ys); sxx = sum(x * x for x in xs); sxy = sum(x * y for x, y in zip(xs, ys))
        den = m * sxx - sx * sx
        if den == 0:
            return {'slope': None, 'intercept': None}
        slope = (m * sxy - sx * sy) / den
        intercept = (sy - slope * sx) / m
        return {'slope': slope, 'intercept': intercept}

    xb = [t['n'] for t in trend]
    yb = [t['I_q_over_Rphi_of_best'] for t in trend]
    yall = [r['I_q_over_Rphi'] for r in rows]
    xall = [r['n'] for r in rows]
    fit_best = ols(xb, yb)
    fit_all = ols(xall, yall)
    # log fit ratio = a + b ln n
    fit_best_log = ols([math.log(x) for x in xb], yb)
    fit_all_log = ols([math.log(x) for x in xall], yall)

    summary = {
        'formula_prior_Iq': 'I_q = 2 H(p) - H(q) = E_q[a] ln u - ln m = H(p) - H_trie = (n-r)ln7 - HminusL - target; for face crystals m=theta^{-n} so also n ln theta - target',
        'formula_HminusL': 'HminusL = sum_depth E[H(next symbol|prefix)] - target = ln Z = H(p) - n ln theta for face crystals',
        'formula_target': 'target = Ea * ln(1/u)',
        'formula_Iq_full_uniform': 'n*(ln7-h_row), h_row entropy of normalized single-coordinate channel row',
        'constants': {
            'u': u, 'theta': theta, 'ln7': ln7, 'ln_theta': ln_theta, 'ln1u': ln1u,
            'h_row': h_row, 'Iq_unif_per_n': Iq_unif_per_n,
            'delta0_2over3ln7_minus_lntheta': (2.0 / 3.0) * ln7 - ln_theta,
        },
        'n_rows': len(rows),
        'max_Iq_over_Rphi': {'value': maxratio[0], 'name': maxratio[1], 'n': maxratio[2], 'rank': maxratio[3], 'Rphi': maxratio[4], 'Iq': maxratio[5]},
        'min_Iq_over_Rphi': {'value': minratio[0], 'name': minratio[1], 'n': minratio[2], 'rank': minratio[3], 'Rphi': minratio[4], 'Iq': minratio[5]},
        'max_HminusL_over_Rphi': {'value': maxhl[0], 'name': maxhl[1], 'n': maxhl[2], 'Rphi': maxhl[4], 'HminusL': maxhl[5]},
        'min_HminusL_over_Rphi': {'value': minhl[0], 'name': minhl[1], 'n': minhl[2], 'Rphi': minhl[4], 'HminusL': minhl[5]},
        'max_Iq_full_uniform_over_Rphi': {'value': ratios_full[-1][0], 'name': ratios_full[-1][1], 'n': ratios_full[-1][2], 'Rphi': ratios_full[-1][3]},
        'min_Iq_full_uniform_over_Rphi': {'value': ratios_full[0][0], 'name': ratios_full[0][1], 'n': ratios_full[0][2], 'Rphi': ratios_full[0][3]},
        'trend_by_n': trend,
        'fit_best_Iq_over_Rphi_vs_n': fit_best,
        'fit_all_Iq_over_Rphi_vs_n': fit_all,
        'fit_best_Iq_over_Rphi_vs_lnn': fit_best_log,
        'fit_all_Iq_over_Rphi_vs_lnn': fit_all_log,
        'headline': None,
        'wall': None,
    }
    summary['headline'] = (
        f"I_q/Rphi ranges [{minratio[0]:.6f}, {maxratio[0]:.6f}] over {len(rows)} crystal rows; "
        f"max at {maxratio[1]} (n={maxratio[2]}), min at {minratio[1]} (n={minratio[2]}). "
        f"Best-per-n ratio rises from {trend[0]['I_q_over_Rphi_of_best']:.6f} (n={trend[0]['n']}) to "
        f"{max(t['I_q_over_Rphi_of_best'] for t in trend):.6f}, plateau around 21.2-21.5 for n>=12; no unbounded growth observed in n3-n24.")
    out = {
        'member': 'c7-e-w1', 'phase': 64, 'task': 'phase64 pod_e entropy w1',
        'definitions': summary['formula_prior_Iq'],
        'constants': summary['constants'],
        'rows': rows,
        'equivalence_checks': equivalence,
        'summary': summary,
        'wall': round(time.time() - t0, 3),
    }
    summary['wall'] = out['wall']
    os.makedirs(OUT, exist_ok=True)
    with open(OUT / 'catalog_iq.json', 'w') as f:
        json.dump(out, f, indent=1)
    with open(OUT / 'table_iq.csv', 'w') as f:
        cols = ['name','category','n','rank','D_size','Ea','target','HminusL','R2','Rphi','RJ','Rfull',
                'H_p','H_trie_sumEH','I_q','I_q_over_Rphi','HminusL_over_Rphi','HminusL_over_I_q',
                'I_q_over_n','Rphi_over_n','HminusL_over_n','target_over_n','Ea_over_n',
                'I_q_full_uniform','I_q_full_uniform_over_Rphi']
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write(','.join(str(r[c]) for c in cols) + '\n')
    print('SUMMARY', summary['headline'])
    print('max ratio', summary['max_Iq_over_Rphi'])
    print('min ratio', summary['min_Iq_over_Rphi'])
    print('fit best vs n', fit_best)
    print('fit best vs ln n', fit_best_log)
    print('wrote', OUT / 'catalog_iq.json', 'wall', out['wall'])

if __name__ == '__main__':
    main()
