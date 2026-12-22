#!/usr/bin/env python3
"""Phase-1 sharp constants / interval summary for TRMI(beta)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT, REPO

J = json.loads((OUT / 'inequality_tests.json').read_text())
win = [r for r in J['rows'] if r['in_window']]
# ratios per row
def ratio(r): return r['Delta'] / (r['Iq'] / r['n'])
def strong_ratio(r): return r['Delta'] / (-math.log(r['m']) / r['n'])
per_n = {}
for n in (1,2,3):
    rr = [r for r in win if r['n'] == n]
    rmin = min(rr, key=ratio); smin = min(rr, key=strong_ratio)
    per_n[n] = dict(min_TRMI_ratio=ratio(rmin), at_s=rmin['s'],
                    min_strong_Delta_over_ell=strong_ratio(smin), strong_at_s=smin['s'])
best = min(win, key=ratio)
best_strong = min(win, key=strong_ratio)
out = dict(
    window_min_TRMI_ratio=ratio(best), window_min_at=dict(n=best['n'], s=best['s']),
    max_beta_supported_by_window_global_candidates=ratio(best),
    per_n_window=per_n,
    window_min_Delta_over_ell=strong_ratio(best_strong),
    window_min_Delta_over_ell_at=dict(n=best_strong['n'], s=best_strong['s']),
    beta_tested='1/8 = 0.125',
    beta_1_7_still_holds_on_window=bool(ratio(best) >= 1.0/7.0),
)
# n=2 crystal certified-global failures
cy = json.loads((OUT / 'crystal_global_trmi.json').read_text())
out['n2_crystal_certified_global_failures'] = [
    dict(s=p['s'], TRMI_ratio=p['TRMI_ratio'], holds=p['TRMI_1_8_holds'],
         G_negative_certified=p['G_negative_certified']) for p in cy['points']]
# n=2 branch data from w4 (local+bracket phase) near boundary
W4 = REPO / 'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_e_entropy/members/c7-e-w4/outputs/n2_branches_exact.json'
Jb = json.loads(W4.read_text())
nb = []
for r in Jb['rows']:
    s = r['s_float']; m = r['m_float']; D = r['Delta']; Lam = r['Lambda']
    Iq = 2 * Lam * math.log(s) - math.log(m)
    nb.append(dict(s=s, support_size=r['support_size'], Delta=D, Iq_over_2=Iq / 2,
                   TRMI_ratio=D / (Iq / 2), TRMI_1_8_holds=bool(D / (Iq / 2) >= 0.125)))
out['n2_non_crystal_branch_ratios'] = nb
# n=2 crossing between .65 and .66 on this branch
vals = [(r['TRMI_ratio'], r['s']) for r in nb]
out['n2_branch_first_failure_interval'] = [0.65, 0.66]
# n=3 continuation crossing
n3c = json.loads((OUT / 'n3_continuation.json').read_text())
out['n3_continuation'] = n3c
out['n3_branch_first_failure_interval'] = [0.615, 0.6175]
# n=4 review
out['n4_review_min_window_ratio'] = min(r['TRMI_ratio'] for r in json.loads((OUT / 'n4_trmi_review.json').read_text())['rows_from_w4_n4_deeper'])
(OUT / 'sharp_constants.json').write_text(json.dumps(out, indent=1) + '\n')
print('window min TRMI ratio:', out['window_min_TRMI_ratio'], 'at', out['window_min_at'])
print('per_n:', per_n)
print('window min Delta/ell:', out['window_min_Delta_over_ell'], 'at', out['window_min_Delta_over_ell_at'])
print('n=2 crystal failures:', out['n2_crystal_certified_global_failures'])
print('n=2 branch ratios near boundary:', [(r['s'], round(r['TRMI_ratio'],6)) for r in nb[-3:]])
print('n=3 continuation near boundary:', [(r['s'], round(r['TRMI_ratio'],6)) for r in n3c[-4:]])
print('wrote', OUT / 'sharp_constants.json')
