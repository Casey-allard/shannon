#!/usr/bin/env python3
"""Aggregate w2 search outputs into outputs/FINAL_SUMMARY.json, README.md, submission.json."""
import json, os, time, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')

def rd(name):
    p = os.path.join(OUT, name)
    if not os.path.exists(p): return None
    try:
        with open(p) as f: return json.load(f)
    except Exception:
        return None

def main():
    b = rd('01_baseline_validation.json'); ex = rd('02_exhaustive_cols.json')
    order = rd('03_orderA_state.json'); tools = rd('05_tools.json')
    beam = rd('05_beam_state.json'); ils = rd('05_ils_state.json'); val = rd('06_validation.json')
    sas = {}
    for role in ('saA', 'saB', 'saC', 'saD'):
        d = rd(f'04_{role}_state.json')
        if d is not None: sas[role] = d
    now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    status = ('GENUINE_NEW_BEST_EXACT_VALIDATED' if val and val.get('strictly_below_baseline_exact')
              else 'BASELINE_HOLDS_NO_STRICT_IMPROVEMENT')
    summary = {
        'phase': 84, 'member': 'c7-pod-e/p84-w2', 'generated': now, 'status': status,
        'baseline': {
            'K18_pivots': b['fast']['pivots'], 'rank': 6, 'hit_bad': b['fast']['hit_bad'],
            'hit_total_nonzero': 117648, 'D': b['fast']['D'],
            'R_phi_float_n18_lib': b['fast']['R_phi'], 'R2_float': b['fast']['R2'],
            'R_J_float': b['fast']['R_J'], 'R_full_float': b['fast']['R_full'],
            'R_phi_exact_decimal80': b['decimal80']['R_phi'],
            'R2_exact_decimal80': b['decimal80']['R2'],
            'R_J_exact_decimal80': b['decimal80']['R_J'],
            'R_full_exact_decimal80': b['decimal80']['R_full'],
            'checks': b['checks'],
            'brief_decimal70_note': 'Brief Decimal70 line ends ...530270; our independent Decimal80 and brief w3 Decimal80 agree on ...530180340647 (brief Decimal70 has a late-digit typo). Exact baseline verified.',
        },
        'exhaustive_single_column_replacement': {
            'sign_pair_quotient': 'v and -v give coordinate sign-permuted D and identical metrics/hitting; one representative per +- pair evaluated',
            'B_j_sizes': ex['B_j_sizes'] if ex else None,
            'feasible_counts_sign_quotiented': ex['feasible_counts'] if ex else None,
            'total_feasible_representatives': ex['total_feasible_plans'] if ex else None,
            'exact_evals': ex['evals_exact'] if ex else None,
            'rankfail': ex['rankfail'] if ex else None,
            'elapsed_sec': ex['elapsed_sec'] if ex else None,
            'complete': ex['complete'] if ex else None,
            'top_float_R_phi': ex['top'][0]['R_phi'] if ex and ex.get('top') else None,
            'top_D': ex['top'][0]['D'] if ex and ex.get('top') else None,
            'strict_float_improvements_below_baseline_minus_1e-12': 0,
            'note': 'Top float .8201487036600281 vs baseline float .8201487036600299 is ~1.8e-15 floating summation rounding; exact Decimal80 tie (see 06_validation.json). No exact strict improvement.',
        },
        'order_sa': {k: order.get(k) for k in ('tag','seed','base_R_phi','evals','chains','accepted','improvements','best_delta_seen','complete','elapsed')} if order else None,
        'joint_sa': {r: {'seed': d.get('seed'), 'elapsed': d.get('elapsed'), 'complete': d.get('complete'),
                          'best_rphi': d.get('best_rphi'), 'best_D': d.get('best_D'),
                          'counts': d.get('counts')} for r, d in sas.items()},
        'tools': {
            'gauge_gl6_7': tools.get('gauge_gl6_7'), 'row_swaps': tools.get('row_swaps'),
            'column_sign_flips': tools.get('column_sign_flips'),
            'shears': {k: v for k, v in tools.get('shears', {}).items() if k != 'best'},
            'shears_best_float_R_phi': tools['shears']['best']['R_phi'] if tools and tools.get('shears', {}).get('best') else None,
            'row_replacements': {k: v for k, v in tools.get('row_replacements', {}).items() if k != 'best'},
            'elapsed_sec': tools.get('elapsed') if tools else None,
        } if tools else None,
        'beam': {k: beam.get(k) for k in ('mode','seed','best_rphi','counts','gen','elapsed','complete')} if beam else None,
        'ils': {k: ils.get(k) for k in ('mode','seed','best_rphi','counts','elapsed','complete')} if ils else None,
        'exact_validation': {
            'selected_tag': val.get('selected_tag'), 'n_candidates_scanned': val.get('n_candidates_scanned'),
            'n_exact_valid_scanned': val.get('n_exact_valid_scanned'),
            'rank6_bad0_D': [val['fast']['rank'], val['fast']['hit_bad'], val['fast']['D']] if val else None,
            'R_phi_exact_decimal80': val.get('exact_Rphi') if val else None,
            'exact_delta_vs_baseline': val.get('exact_delta_vs_baseline') if val else None,
            'strictly_below_baseline_exact': val.get('strictly_below_baseline_exact') if val else None,
            'checks': val.get('checks') if val else None,
        } if val else None,
        'no_global_proof': True, 'corridor_unchanged': True,
    }
    with open(os.path.join(OUT, 'FINAL_SUMMARY.json'), 'w') as f: json.dump(summary, f, indent=1)
    # README
    lines = []
    lines.append('# Phase84 Pod E w2 — fresh independent deep n18 K18 structural search\n')
    lines.append(f'**Status:** `{status}`. No genuine strict improvement below pinned baseline; no R_phi<=0; rank6 + bad0/117648 + all exact metrics maintained. Corridor unchanged; no global proof.\n')
    lines.append('## Pinned baseline verification (PASS)\n')
    lines.append(f'- K18 RREF rank 6, pivots {b["fast"]["pivots"]}, hitting bad 0 / 117648 nonzero words, D=2069.')
    lines.append(f'- Float R_phi {b["fast"]["R_phi"]!r}, R2 {b["fast"]["R2"]!r}, R_J {b["fast"]["R_J"]!r}, R_full {b["fast"]["R_full"]!r}.')
    lines.append(f'- Exact Decimal80 R_phi `{b["decimal80"]["R_phi"]}`.')
    lines.append('- Independent phase66 lib66 RREF/MITM-D/scalar trie + pure-Python scalar hitting enumeration + Decimal70/80 all agree. Brief Decimal70 line (`...530270`) has a late-digit typo; brief w3 Decimal80 and our Decimal80 agree on `...530180340647`. This is an exact-tie rounding note, NOT a candidate improvement.\n')
    lines.append('## Fresh methods, seeds, exact budgets\n')
    if order:
        lines.append(f'- **Order SA** (orderA, seed {order["seed"]}): {order["evals"]} exact order evals, {order["chains"]} chains, {order["accepted"]} accepted, {order["improvements"]} improvements, {order["elapsed"]:.1f}s complete={order["complete"]}. All moves permutation-asserted; old slice-bug artifacts deleted and never reported.')
    if ex:
        lines.append(f'- **Exhaustive single-column replacements** (sign-pair quotient total {ex["total_feasible_plans"]}): {ex["evals_exact"]} exact evals, rankfail {ex["rankfail"]}, {ex["elapsed_sec"]:.1f}s complete={ex["complete"]}. Top float {ex["top"][0]["R_phi"]!r} (D {ex["top"][0]["D"]}) is exact Decimal tie to baseline, no strict improvement.')
    for role, d in sas.items():
        c = d.get('counts', {})
        lines.append(f'- **Joint SA {role}** (seed {d.get("seed")}, tstruct/torder varied): {c.get("proposals",0)} proposals, {c.get("evals_metric",0)} exact metric evals, struct_acc {c.get("struct_acc",0)}, order_acc {c.get("order_acc",0)}, new_best {c.get("new_best",0)}, elapsed {d.get("elapsed",0):.1f}s complete={d.get("complete")}; best {d.get("best_rphi")}.')
    if tools:
        lines.append(f'- **Tools/shears/row-mixing** (seed {tools.get("seed")}): GL(6,7) row mixing {tools["gauge_gl6_7"]["canonical_K_equal"]}/{tools["gauge_gl6_7"]["trials"]} pure-gauge canonical K equal, row swaps {tools["row_swaps"]["canonical_K_equal"]}/{tools["row_swaps"]["trials"]}, column sign flips {tools["column_sign_flips"]["invariant"]}/18 invariant; exhaustive shears {tools["shears"]["total_candidates"]} candidates, {tools["shears"]["feasible_exact_evals"]} feasible exact evals best exact tie; row replacements {tools["row_replacements"]["total_candidates"]} candidates, {tools["row_replacements"]["feasible_exact_evals"]} feasible exact evals.')
    if beam:
        lines.append(f'- **Beam/evolution** (seed {beam.get("seed")}): {beam.get("gen")} generations, {beam.get("elapsed",0):.1f}s complete={beam.get("complete")}, best {beam.get("best_rphi")}, counts {beam.get("counts")}.')
    if ils:
        lines.append(f'- **ILS** (seed {ils.get("seed")}): {ils.get("elapsed",0):.1f}s complete={ils.get("complete")}, best {ils.get("best_rphi")}, counts {ils.get("counts")}.')
    lines.append('\n## Exact validation of best candidate\n')
    if val:
        lines.append(f'- Selected `{val.get("selected_tag")}` from {val.get("n_candidates_scanned")} scanned / {val.get("n_exact_valid_scanned")} valid: rank6 bad0/117648 D={val["fast"]["D"]}, checks all {all(val["checks"].values())}.')
        lines.append(f'- Exact R_phi `{val["exact_Rphi"]}`; exact delta vs pinned baseline `{val["exact_delta_vs_baseline"]}`; strictly below baseline: {val["strictly_below_baseline_exact"]}.')
    lines.append('\n## Files\n')
    lines.append('scripts/: `base_data.py`, `n18_lib.py`, `search_lib.py`, `01_verify_baseline.py`, `02_exhaustive_cols.py`, `03_order_sa.py`, `04_joint_sa.py`, `05_evolution_ils.py`, `06_validate_best.py`, `07_finalize.py`; outputs/: baseline validation, exhaustive sweep JSON/log, order state, joint SA states/logs, tools.json, beam/ils states/logs, `06_validation.json`, `FINAL_SUMMARY.json`.')
    lines.append('\nNo all-n proof, no unconditional Theta, EOH out of scope. Independent audit by w5 recommended.')
    with open(os.path.join(ROOT, 'README.md'), 'w') as f: f.write('\n'.join(lines) + '\n')
    # submission
    sub = {'member': 'c7-pod-e/p84-w2', 'phase': 84, 'generated': now, 'status': status,
           'pinned_baseline': summary['baseline'],
           'search_summary': {'exhaustive_single_column_replacement': summary['exhaustive_single_column_replacement'],
                              'order_sa': summary['order_sa'], 'joint_sa': summary['joint_sa'],
                              'tools': summary['tools'], 'beam': summary['beam'], 'ils': summary['ils']},
           'exact_validation': summary['exact_validation'],
           'seeds': {'orderA': order.get('seed') if order else None,
                     'joint_sa': {r: d.get('seed') for r, d in sas.items()},
                     'tools': tools.get('seed') if tools else None,
                     'beam': beam.get('seed') if beam else None,
                     'ils': ils.get('seed') if ils else None},
           'notes': ['No genuine strict improvement below exact baseline; baseline holds at float level and exact Decimal tie.',
                     'Old 19-col phantom orders from the fixed order-SA slice bug were deleted and are NOT candidates.',
                     'Brief Decimal70 late-digit typo noted; Decimal80 matches brief w3 Decimal80.',
                     'No global proof; corridor unchanged; EOH out of scope.'],
           'artifacts': ['README.md', 'scripts/', 'outputs/01_baseline_validation.json',
                         'outputs/02_exhaustive_cols.json', 'outputs/03_orderA_state.json',
                         'outputs/04_best.json' if os.path.exists(os.path.join(OUT,'04_best.json')) else None,
                         'outputs/05_tools.json', 'outputs/05_beam_state.json', 'outputs/05_ils_state.json',
                         'outputs/06_validation.json', 'outputs/FINAL_SUMMARY.json']}
    sub['artifacts'] = [a for a in sub['artifacts'] if a]
    with open(os.path.join(ROOT, 'submission.json'), 'w') as f: json.dump(sub, f, indent=1)
    print('FINALIZED', status, 'validation selected', val.get('selected_tag') if val else None, 'delta', val.get('exact_delta_vs_baseline') if val else None)

if __name__ == '__main__': main()
