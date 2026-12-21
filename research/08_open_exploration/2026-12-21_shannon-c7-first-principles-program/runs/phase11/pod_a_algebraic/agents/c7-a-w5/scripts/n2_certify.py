#!/usr/bin/env python3
"""Phase-11 independent n=2 verification/certification:
 (A) exact rational KKT reproduction (s=14/25,29/50,3/5) from Phase-10 supports;
     exact dual feasibility, entropy intervals, floors, qx, I_q;
 (B) local support search around candidate supports for better valid KKT minima;
 (C) reproduce DNN lower bounds (SCS/CLARABEL), show float values are not
     rigorous certificates, construct/verify exact rational PSD+nonnegative
     certificate at rational s0 < u1 giving rigorous lower bound for all window.
Outputs outputs/n2_certification.json and outputs/n2_dnn_rational_certificate.json.
"""
import sys, os, json, math, time, itertools
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entropy_cert as ec

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, '..', 'outputs'))
PH10 = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..', 'phase10', 'pod_e_entropy', 'members', 'c7-e-w1', 'outputs'))
U1 = ec.U1_FLOAT


def W1_np(s):
    W = np.eye(7)
    for i in range(7): W[i, (i + 1) % 7] = W[i, (i - 1) % 7] = s
    return W


def W2_frac(s):
    W = ec.W1_frac(s)
    return [[W[i // 7][j // 7] * W[i % 7][j % 7] for j in range(49)] for i in range(49)]


def solve_kkt_support(sF, S):
    """Solve exact KKT on support S: W_SS p - m 1=0, sum p=1. Return (m,pdict,slack) or None."""
    W = W2_frac(sF); r = len(S)
    A = [[W[i][j] for j in S] + [F(-1)] for i in S] + [[F(1)] * r + [F(0)]]
    sol = ec.solve_frac(A, [F(0)] * r + [F(1)])
    if sol is None: return None
    p = {S[i]: sol[i] for i in range(r)}; m = sol[r]
    if any(v <= 0 for v in p.values()): return None
    Wp = [sum(W[i][j] * p.get(j, F(0)) for j in S) for i in range(49)]
    slack = min(Wp[i] - m for i in range(49) if i not in S) if r < 49 else F(0)
    if slack < 0: return None
    return m, p, slack


def entropy_stats_exact(sF, m, p):
    """Exact/rational-interval stats for a rational candidate (m,p)."""
    Hlo = F(0); Hhi = F(0)
    for v in p.values():
        lo, hi = ec.ln_frac_interval(v)
        Hlo += -v * hi; Hhi += -v * lo
    lmlo, lmhi = ec.ln_frac_interval(m)
    Llo, Lhi = -lmhi, -lmlo
    Dlo, Dhi = Hlo - Lhi, Hhi - Llo
    c_lo, c_hi = Dlo / 2, Dhi / 2
    norm2 = sum(v * v for v in p.values())
    qx = norm2 / m
    nl2lo, nl2hi = ec.ln_frac_interval(norm2)
    H2lo, H2hi = -nl2hi, -nl2lo
    # E[a], I_q interval: sum over x in S,y in S q_xy a_xy; W2_frac
    W = W2_frac(sF)
    E = F(0)
    for i, pi in p.items():
        for j, pj in p.items():
            d1 = abs((i // 7) - (j // 7)); a1 = 1 if (i // 7 - j // 7) % 7 in (1, 6) else 0
            a = (1 if ((i // 7 - j // 7) % 7 in (1, 6)) else 0) + (1 if ((i % 7 - j % 7) % 7 in (1, 6)) else 0)
            if a:
                E += pi * pj * W[i][j] * a / m
    sllo, slhi = ec.ln_frac_interval(sF)
    # s<1 ln negative; Iq = L + E ln s
    Elo, Ehi = E * sllo, E * slhi
    Iqlo, Iqhi = Llo + Elo, Lhi + Ehi
    ln7lo, ln7hi = ec.ln_frac_interval(F(7))
    return {'H_interval': [Hlo, Hhi], 'L_interval': [Llo, Lhi],
            'Delta_interval': [Dlo, Dhi], 'c_interval': [c_lo, c_hi],
            'qx': qx, 'norm2': norm2, 'H2_interval': [H2lo, H2hi],
            'E_a': E, 'Iq_interval': [Iqlo, Iqhi],
            'TRMI_ratio_interval': [Dlo / Iqhi, Dhi / Iqlo],
            'floor_H_minus_17_16L': [Hlo - F(17, 16) * Lhi, Hhi - F(17, 16) * Llo],
            'floor_H2_minus_17_16L': [H2lo - F(17, 16) * Lhi, H2hi - F(17, 16) * Llo],
            'passes_H17': bool(Hlo >= F(17, 16) * Lhi),
            'passes_H2_17': bool(H2lo >= F(17, 16) * Lhi)}


def candidates_exact():
    with open(os.path.join(PH10, 'n2_minimizers.json')) as f:
        recs = json.load(f)
    out = {}
    for rec in recs:
        se = rec.get('s_exact')
        if se not in ('14/25', '29/50', '3/5'): continue
        sF = F(se); S = rec['support']; res = solve_kkt_support(sF, S)
        m, p, slack = res
        st = entropy_stats_exact(sF, m, p)
        out[se] = {
            'support_size': len(S), 'm_exact': str(m), 'm_float': float(m),
            'stored_m': rec['m'], 'abs_diff_stored': abs(float(m) - rec['m']),
            'primal_sum': str(sum(p.values())), 'primal_min': float(min(p.values())),
            'min_off_support_slack': float(slack), 'dual_feasible_exact': bool(slack >= 0),
            'exact_KKT': True,
            'stats_float': {'H': [float(st['H_interval'][0]), float(st['H_interval'][1])],
                            'L': [float(st['L_interval'][0]), float(st['L_interval'][1])],
                            'Delta': [float(st['Delta_interval'][0]), float(st['Delta_interval'][1])],
                            'c': [float(st['c_interval'][0]), float(st['c_interval'][1])],
                            'H2': [float(st['H2_interval'][0]), float(st['H2_interval'][1])],
                            'qx': float(st['qx']), 'E_a': float(st['E_a']),
                            'Iq': [float(st['Iq_interval'][0]), float(st['Iq_interval'][1])],
                            'ratio': [float(st['TRMI_ratio_interval'][0]), float(st['TRMI_ratio_interval'][1])],
                            'margin_H17': [float(st['floor_H_minus_17_16L'][0]), float(st['floor_H_minus_17_16L'][1])],
                            'margin_H2_17': [float(st['floor_H2_minus_17_16L'][0]), float(st['floor_H2_minus_17_16L'][1])]},
            'floors_pass': bool(st['passes_H17'] and st['passes_H2_17']),
        }
    return out


def support_search(sF, S, do_removals=True, do_additions=False, do_swaps=True):
    """Single-swap / removal / addition exact KKT search around support S."""
    S = list(S); Sset = set(S); outside = [j for j in range(49) if j not in Sset]
    W = W2_frac(sF)
    base = solve_kkt_support(sF, S)
    best = (base[0], tuple(S), 'base')
    valid = []
    t0 = time.time()
    def check(newS, tag):
        nonlocal best
        res = solve_kkt_support(sF, sorted(newS))
        if res is not None:
            m, p, slack = res
            valid.append({'m_float': float(m), 'support': sorted(newS), 'tag': tag})
            if m < best[0]: best = (m, tuple(sorted(newS)), tag)
    if do_removals:
        for i in S: check([x for x in S if x != i], 'remove')
    if do_additions:
        for j in outside: check(S + [j], 'add')
    if do_swaps:
        for i in S:
            for j in outside: check([x for x in S if x != i] + [j], 'swap')
    return {'m_base_float': float(base[0]), 'best_m_float': float(best[0]), 'best_support': list(best[1]),
            'best_tag': best[2], 'any_lower_than_base': bool(best[0] < base[0]),
            'n_valid_candidates': len(valid), 'time_s': round(time.time() - t0, 2),
            'lowest_valid': sorted([(v['m_float'], v['tag'], v['support']) for v in valid])[:5]}


def dnn_solve(s, solver='CLARABEL'):
    import cvxpy as cp
    W = W1_np(s); A = np.kron(W, W); n = 49
    P = cp.Variable((n, n), symmetric=True); m = cp.Variable()
    prob = cp.Problem(cp.Maximize(m), [P >> 0, P <= A - m * np.ones((n, n))])
    prob.solve(solver=getattr(cp, solver))
    Pf = np.array(P.value); mv = float(m.value)
    return {'solver': solver, 'status': prob.status, 'm': mv, 'P': Pf, 'A': A}


def exact_psd_certificate(s0F, solver='CLARABEL'):
    """CLARABEL numeric P -> exact rational PSD P_rat=sum w w^T; N=A-P-mJ>=0
    exact by m=min A-P. Returns strict rigorous certificate data."""
    import cvxpy as cp
    s = float(s0F); W = W1_np(s); A = np.kron(W, W); n = 49
    P = cp.Variable((n, n), symmetric=True); m = cp.Variable()
    prob = cp.Problem(cp.Maximize(m), [P >> 0, P <= A - m * np.ones((n, n))])
    prob.solve(solver=getattr(cp, solver))
    Pf = np.array(P.value); mv = float(m.value)
    ev, V = np.linalg.eigh((Pf + Pf.T) / 2)
    idx = np.where(ev > 1e-8)[0]
    # exact A
    Wf = [[F(0)] * 7 for _ in range(7)]
    for i in range(7):
        Wf[i][i] = F(1); Wf[i][(i + 1) % 7] = s0F; Wf[i][(i - 1) % 7] = s0F
    Af = [[Wf[i // 7][j // 7] * Wf[i % 7][j % 7] for j in range(49)] for i in range(49)]
    scale = 10 ** 8
    # integer factor Win k=rank x 49 with denominator scale: P_rat=Wint Wint^T / scale^2
    Wint = [[int(round(math.sqrt(max(float(ev[k]), 0.0)) * float(V[i, k]) * scale)) for i in range(49)] for k in idx]
    # Prat_ij = sum_k Wint[k][i]*Wint[k][j]/scale^2
    Prat_num = [[sum(Wint[k][i] * Wint[k][j] for k in range(len(idx))) for j in range(49)] for i in range(49)]
    den = scale * scale
    # N_ij = A_ij - Prat_ij - m >=0; m = min_ij (A_ij - Prat_ij)
    diffs = [[Af[i][j] - F(Prat_num[i][j], den) for j in range(49)] for i in range(49)]
    mrat = min(diffs[i][j] for i in range(49) for j in range(49))
    # exact verification: N>=0 (trivial by min), P=Wint Wint^T/scale^2 PSD exact
    N_nonneg = all(Af[i][j] - F(Prat_num[i][j], den) - mrat >= 0 for i in range(49) for j in range(49))
    # exact identity A = P + mJ + N by construction; PSD by Gram representation
    return {'s0': str(s0F), 'solver_numeric_m': mv, 'scale': scale, 'rank': len(idx),
            'm_rat': mrat, 'm_rat_float': float(mrat),
            'loss_vs_theta_m2': float(mrat) - (ec.THETA_FLOAT ** -2),
            'Wint': Wint, 'N_nonneg_exact': bool(N_nonneg),
            'psd_by_gram': 'P=Wint Wint^T / scale^2 exactly PSD',
            'identity': 'A2(s0) - m_rat J = P + N, N entrywise >=0 exact'}


def verify_certificate(cert):
    s0F = F(cert['s0']); scale = cert['scale']; Wint = cert['Wint']; mrat = F(cert['m_rat'])
    Wf = [[F(0)] * 7 for _ in range(7)]
    for i in range(7):
        Wf[i][i] = F(1); Wf[i][(i + 1) % 7] = s0F; Wf[i][(i - 1) % 7] = s0F
    Af = [[Wf[i // 7][j // 7] * Wf[i % 7][j % 7] for j in range(49)] for i in range(49)]
    den = scale * scale
    N = [[Af[i][j] - F(sum(Wint[k][i] * Wint[k][j] for k in range(len(Wint))), den) - mrat for j in range(49)] for i in range(49)]
    return {'all_N_nonneg_exact': bool(all(N[i][j] >= 0 for i in range(49) for j in range(49))),
            'min_N_float': float(min(N[i][j] for i in range(49) for j in range(49))),
            'm_rat_float': float(mrat), 's0_lt_u1': bool(s0F < F(554958132087372, 10**15))}


def main():
    t0 = time.time(); out = {}
    out['candidates_exact'] = candidates_exact()
    print('exact candidates done', flush=True)
    # local support search at s=3/5 and s=14/25
    with open(os.path.join(PH10, 'n2_minimizers.json')) as f:
        recs = json.load(f)
    supports = {r['s_exact']: r['support'] for r in recs if r.get('s_exact')}
    out['support_search'] = {}
    for se in ['3/5', '14/25']:
        out['support_search'][se] = support_search(F(se), supports[se])
        print('support search', se, out['support_search'][se]['best_m_float'], out['support_search'][se]['any_lower_than_base'], flush=True)
    # DNN numeric reproduce
    dnn = {}
    for s in [0.56, 0.58, 0.6]:
        for solver in ['CLARABEL', 'SCS']:
            res = dnn_solve(s, solver)
            dnn[f'{s}_{solver}'] = {'status': res['status'], 'm': res['m']}
    # at rational s0 below u1
    s0F = F(55495813208737, 10 ** 14)
    res0 = dnn_solve(float(s0F), 'CLARABEL')
    dnn['s0_CLARABEL'] = {'status': res0['status'], 'm': res0['m']}
    out['dnn_numeric'] = dnn
    print('dnn numeric done', flush=True)
    # exact rational certificate
    cert = exact_psd_certificate(s0F, 'CLARABEL')
    chk = verify_certificate(cert)
    out['dnn_rational_certificate_summary'] = {k: v for k, v in cert.items() if k != 'Wint'}
    out['dnn_rational_certificate_summary'].update(chk)
    out['dnn_rational_certificate_summary']['rigorous_lower_bound_all_window'] = ('m2(s)>=m2(s0)>=m_rat for all s in [u1,3/5] since W2(s)>=W2(s0) entrywise and p>=0; '
                                                                                  'P=Wint Wint^T/scale^2 exact PSD; N=A2(s0)-m_rat J-P>=0 exact')
    with open(os.path.join(OUT, 'n2_dnn_rational_certificate.json'), 'w') as f:
        json.dump(cert, f, default=str)
    out['time_s'] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, 'n2_certification.json'), 'w') as f:
        json.dump(out, f, indent=2, default=str)
    print(json.dumps({'candidates': {k: {'m_float': v['m_float'], 'floors_pass': v['floors_pass']} for k, v in out['candidates_exact'].items()},
                      'support_search': {k: {'any_lower': v['any_lower_than_base'], 'n_valid': v['n_valid_candidates']} for k, v in out['support_search'].items()},
                      'dnn_numeric': dnn, 'cert_summary': out['dnn_rational_certificate_summary']}, indent=2, default=str)[:2500])


if __name__ == '__main__':
    main()
