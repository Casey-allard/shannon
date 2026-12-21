#!/usr/bin/env python3
"""Collect all final BP/WP run results + probe lock-in metrics into reports/summary.json."""
import glob, json, os, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AG = os.path.dirname(HERE)
OUT = os.path.join(AG, 'outputs', 'final')
REP = os.path.join(AG, 'reports')
os.makedirs(REP, exist_ok=True)
BASELINE = "3.2588407547461085"
THRESH = {8: 12721}

runs = []
for f in sorted(glob.glob(os.path.join(OUT, '*.json'))):
    exec("with open(f) as _fh:\n    d = json.load(_fh)")
    if 'config' not in d or 'M' not in d:
        continue
    cfg = d['config']
    ver = d.get('verification') or {}
    runs.append({
        "tag": cfg.get('tag'), "file": os.path.relpath(f, AG),
        "scheme": cfg.get('scheme'), "k0": list(cfg.get('k0', [])),
        "eps": cfg.get('eps'), "z": cfg.get('z'), "eta": cfg.get('eta'),
        "iters": cfg.get('iters'), "rounds": cfg.get('rounds'), "batch": cfg.get('batch'),
        "seed_mode": cfg.get('seed_mode'), "destroy_frac": cfg.get('destroy_frac'),
        "drop_axis": cfg.get('drop_axis'), "drop_vals": list(cfg.get('drop_vals', [])),
        "M": d['M'], "seed_overlap": d.get('seed_overlap'),
        "beats_baseline_d8": d['M'] >= THRESH[8],
        "exceeds_seed_12143": d['M'] > 12143,
        "root": round(float(d['M'] ** (1.0 / 8.0)), 12),
        "verified_internal_ok": bool(ver.get('ok')),
        "direct_conflicting_pairs": ver.get('direct_conflicting_pairs'),
        "bragg_k0": (d.get('spectrum') or {}).get('bragg_k0'),
        "top_modes": (d.get('spectrum') or {}).get('top_modes', [])[:5],
        "elapsed_sec": d.get('elapsed_sec'),
    })

probes = []
for f in sorted(glob.glob(os.path.join(OUT, 'probe_*.json'))):
    exec("with open(f) as _fh:\n    d = json.load(_fh)")
    a = d['args']
    rows = d['rows']
    probes.append({
        "tag": a['tag'], "scheme": a['scheme'], "k0": list(a['k0']),
        "eps": a['eps'], "z": a['z'], "eta": a['eta'], "iters": a['iters'],
        "p_std_it0": rows[0]['p_std'], "p_std_it1": rows[1]['p_std'] if len(rows) > 1 else None,
        "p_std_final": rows[-1]['p_std'], "p_mean_it0": rows[0]['p_mean'],
        "F_k0_over_F0_it0": rows[0]['F_k0_over_F0'],
        "F_k0_over_F0_max": max(r['F_k0_over_F0'] for r in rows),
        "top_modes": d.get('top_modes', [])[:5],
    })
summary = {
    "agent": "qd-p3-w12", "seat": "pod3_lower_bound Part B seat 1/12 (non-K5 high-d)",
    "subtask": "d=8 twisted-phase k0!=0 global Belief/Warning Propagation decimation",
    "baseline": BASELINE, "d": 8, "threshold_d8": THRESH[8],
    "seed": {"M": 12143, "root": round(12143 ** (1 / 8), 12),
             "beats_baseline": False, "witness": "witnesses/seed_d8_M12143.json"},
    "runs": runs, "probes": probes,
    "best_new_candidate": max(runs, key=lambda r: r['M']) if runs else None,
    "any_run_exceeds_seed": any(r['M'] > 12143 for r in runs),
    "any_baseline_beating": any(r['M'] >= THRESH[8] for r in runs),
}
with open(os.path.join(REP, 'summary.json'), 'w') as f:
    json.dump(summary, f, indent=1)

lines = ["| tag | scheme | k0 | seed_mode | M | seed overlap | bragg_k0 | internal 0-conflict | sec |",
         "|---|---|---|---|---:|---:|---:|---|---:|"]
for r in sorted(runs, key=lambda r: -r['M']):
    lines.append("| %s | %s | %s | %s | %d | %s | %s | %s | %s |" % (
        r['tag'], r['scheme'], tuple(r['k0']), r['seed_mode'],
        r['M'], r['seed_overlap'],
        'n/a' if r['bragg_k0'] is None else round(r['bragg_k0'], 4),
        r['verified_internal_ok'], r['elapsed_sec']))
lines.append("")
lines.append("| probe | scheme | k0 | p_std(it0) | p_std(it1) | p_std(final) | F_k0/F0(it0) | F_k0/F0(max) |")
lines.append("|---|---|---|---:|---:|---:|---:|---:|")
for p in probes:
    lines.append("| %s | %s | %s | %.3e | %s | %.3e | %.4f | %.4f |" % (
        p['tag'], p['scheme'], tuple(p['k0']), p['p_std_it0'],
        ('%.3e' % p['p_std_it1']) if p['p_std_it1'] is not None else 'n/a',
        p['p_std_final'], p['F_k0_over_F0_it0'], p['F_k0_over_F0_max']))
with open(os.path.join(REP, 'results_tables.md'), 'w') as f:
    f.write("\n".join(lines) + "\n")
print(json.dumps({"n_runs": len(runs), "n_probes": len(probes),
                  "best_new_M": summary['best_new_candidate']['M'] if runs else None,
                  "any_exceeds_seed": summary['any_run_exceeds_seed'],
                  "any_baseline_beating": summary['any_baseline_beating']}))
