"""Summarise Wedge A Cycle-1 probe outputs into out/summary_c1.json and print a markdown table."""
import json, glob, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(HERE, 'out')
rows = []
for f in sorted(glob.glob(os.path.join(O, 'dist_*_l2-tv-kl-pi.json'))):
    R = json.load(open(f))
    g, d = R[0]['graph'], R[0]['d']
    lab = os.path.basename(f).replace('dist_', '').replace('_l2-tv-kl-pi.json', '')
    def st(k):
        v = [r[k] for r in R if r.get(k) is not None]
        return (min(v), float(np.median(v)), max(v)) if v else None
    row = dict(file=lab, graph=g, d=d, n_sets=len(R), size=R[0]['size'])
    for k in ('aff_l2_rel', 'l2_rel', 'tv', 'kl', 'neglog_pi', 'log_deficit'):
        row[k] = st(k)
    # Lemma A3 chain check: log_deficit <= -log pi <= KL ; TV >= 1 - |I|/theta^d
    ok = all(r['log_deficit'] <= r['neglog_pi'] + 1e-6 and r['neglog_pi'] <= r['kl'] + 1e-5 for r in R)
    row['lemmaA3_chain_ok'] = bool(ok)
    row['c_d=deficit/KL (max over sets)'] = max(r['log_deficit'] / r['kl'] for r in R if r['kl'] > 1e-9) if any(r['kl'] > 1e-9 for r in R) else None
    rows.append(row)
json.dump(rows, open(os.path.join(O, 'summary_c1.json'), 'w'), indent=1)
fmt = lambda t: '—' if t is None else (f'{t[0]:.3f}' if abs(t[0] - t[2]) < 5e-4 else f'{t[0]:.3f}–{t[2]:.3f}')
print('| set | G | d | #orbits | rel-l2 (aff) | rel-l2 | TV | KL(q‖P+) | −log π | log(ϑ^d/|I|) | max c_d | A3 chain |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|')
for r in rows:
    c = r['c_d=deficit/KL (max over sets)']
    print(f"| {r['file']} | {r['graph']} | {r['d']} | {r['n_sets']} | {fmt(r['aff_l2_rel'])} | {fmt(r['l2_rel'])} | {fmt(r['tv'])} | {fmt(r['kl'])} | {fmt(r['neglog_pi'])} | {fmt(r['log_deficit'])} | {'—' if c is None else f'{c:.3f}'} | {'PASS' if r['lemmaA3_chain_ok'] else 'FAIL'} |")
