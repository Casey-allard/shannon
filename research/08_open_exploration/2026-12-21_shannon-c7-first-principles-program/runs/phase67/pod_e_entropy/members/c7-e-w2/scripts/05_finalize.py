"""05_finalize.py -- assemble final summary JSON, submission.json and README.md."""
import glob
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')

with open(os.path.join(OUT, 'best_known.json')) as f:
    bk = json.load(f)
with open(os.path.join(OUT, '04_validation.json')) as f:
    val = json.load(f)
with open(os.path.join(OUT, '01_baseline.json')) as f:
    base = json.load(f)
with open(os.path.join(OUT, '02_lift_best.json')) as f:
    lift = json.load(f)

# aggregate partial deep-search worker states (run was stopped on parent instruction)
counts_total = {}
roles = {}
for p in sorted(glob.glob(os.path.join(OUT, 'w?_state.json'))):
    with open(p) as f:
        d = json.load(f)
    role = d.get('role')
    c = d.get('counts') or {}
    roles[str(role)] = {
        'best_R_phi': (d.get('best') or {}).get('R_phi'),
        'best_n18_R_phi': (d.get('best_n18') or {}).get('R_phi'),
        'D': (d.get('best') or {}).get('D'),
        'counts': c, 'wall': d.get('wall'), 'complete': d.get('complete'),
        'note': 'stopped by parent instruction; partial checkpoint' if not d.get('complete') else 'finished'
    }
    for k, v in c.items():
        if isinstance(v, (int, float)):
            counts_total[k] = counts_total.get(k, 0) + v

summary = {
    'phase': 67, 'worker': 'c7-pod-e/p67-w2', 'task': 'n18 rank6 deep multi-start search',
    'baseline': {
        'description': 'n18 = K15new (Phase65/66 record) block_diag line(1,2,3)',
        'rank': 6, 'pivots': [0, 1, 2, 4, 5, 15], 'hitting_bad': 0,
        'hitting_total_nonzero': 117648, 'D': 1617,
        'R_phi': base['baseline_fast']['R_phi'], 'R2': base['baseline_fast']['R2'],
        'R_J': base['baseline_fast']['R_J'], 'R_full': base['baseline_fast']['R_full'],
        'R_phi_pinned_brief': 0.854436835857356,
        'lib66_R_phi': base['lib66']['R_phi'],
    },
    'best': {
        'description': 'lift of peer w1 n15 record (.6874849560509868,D563,order-polished) via K18=block_diag(K15[:,order],line(1,2,3))',
        'K': bk['K'], 'rank': bk['rank'], 'pivots': bk['pivots'], 'hit_bad': bk['hit_bad'],
        'hitting_total_nonzero': 117648, 'D': bk['D'],
        'R_phi': bk['R_phi'], 'R_phi_decimal70': val['decimal70']['R_phi'],
        'R2': bk['R2'], 'R_J': bk['R_J'], 'R_full': bk['R_full'],
        'Z': val['fast']['Z'], 'E_a': val['fast']['E_a'], 'target': val['fast']['target'],
        'C_full': val['fast']['C_full'],
        'R_phi_lib66': val['lib66']['R_phi'],
        'improvement_vs_baseline_pinned': 0.854436835857356 - bk['R_phi'],
        'improvement_vs_baseline_our_fast': base['baseline_fast']['R_phi'] - bk['R_phi'],
        'is_new_record_below_baseline': bool(bk['R_phi'] < 0.854436835857356 - 1e-12),
        'order_hillclimb_evals': lift['best'].get('order_hillclimb_evals'),
        'order_gain': lift['best'].get('order_gain'),
        'lift_audit': val['lift_audit'],
        'factor_audit': val.get('factor_audit'),
    },
    'validation': {
        'rank_rref': val['rank_rref'], 'rref_is_canonical': val['rref_is_canonical'],
        'hitting_bad_independent_lib66': val['hitting_bad_independent_lib66'],
        'D_set_equal_fast_vs_lib66': val['D_set_equal'], 'D_sizes': val['D_sizes'],
        'diffs_fast_minus_lib66': val['diffs_fast_minus_lib66'],
        'decimal70_R_phi': val['decimal70']['R_phi'],
        'decimal70_minus_fast_R_phi': val['decimal_minus_fast_R_phi'],
    },
    'search': {
        'status': 'deep 8-worker run started and stopped early on parent instruction (STOP SEARCH NOW); partial checkpoints saved',
        'workers': roles,
        'aggregate_partial_counts': counts_total,
        'deterministic_polish_on_lifted_record_observed_in_probe': {
            'single_entry_edits': {'candidates': 648, 'hitting_feasible': 346, 'below_best': 0},
            'column_swaps': {'candidates': 153, 'hitting_feasible': 153, 'below_best': 0},
            'column_shears': {'candidates': 1836, 'hitting_feasible': 1128, 'below_best': 0},
            'note': 'ad-hoc probe output recorded in terminal; not persisted to a separate output JSON',
        },
        'deterministic_polish_on_old_baseline_observed_in_probe': {
            'single_entry_edits': {'candidates': 648, 'hitting_feasible': 382, 'below_baseline': 0},
        },
    },
    'honest_limits': [
        'Stochastic/partial search; no claim of global optimality of R_phi or rank.',
        'The n18 improvement is a lift of the peer w1 n15 record; direct n18 workers did not find a lower value before the stop instruction.',
        'No all-n proof, no unconditional Theta(C7) claim; corridor unchanged.',
    ],
    'wall': time.time(),
}
with open(os.path.join(OUT, '05_final_summary.json'), 'w') as f:
    json.dump(summary, f, indent=1)

sub = {
    'phase': 67, 'worker': 'c7-pod-e/p67-w2', 'task': 'n18 rank6 deep multi-start search',
    'write_scope': 'runs/phase67/pod_e_entropy/members/c7-e-w2/',
    'status': 'FINAL snapshot (search stopped on parent instruction)',
    'baseline_R_phi': 0.854436835857356, 'baseline_D': 1617,
    'best_n18': {
        'K': bk['K'], 'rank': bk['rank'], 'pivots': bk['pivots'], 'hit_bad': bk['hit_bad'],
        'D': bk['D'], 'R_phi': bk['R_phi'], 'R_phi_decimal70': val['decimal70']['R_phi'],
        'R2': bk['R2'], 'R_J': bk['R_J'], 'R_full': bk['R_full'],
        'provenance': 'lift of peer w1 n15 best (R_phi .6874849560509868, D563, order ' +
                      str(val['lift_audit']['w1_order']) + ') via block_diag(K15[:,order], line(1,2,3))',
        'improved_vs_baseline': True,
        'improvement': 0.854436835857356 - bk['R_phi'],
    },
    'validation': {
        'independent_lib66_hitting_bad': val['hitting_bad_independent_lib66'],
        'D_set_equal': val['D_set_equal'], 'D_size_both': val['D_sizes'],
        'R_phi_fast': val['fast']['R_phi'], 'R_phi_lib66': val['lib66']['R_phi'],
        'R_phi_decimal70': val['decimal70']['R_phi'],
        'max_abs_diff_fast_vs_lib66_R_phi': abs(val['diffs_fast_minus_lib66']['R_phi']),
    },
    'search_counts_partial': counts_total,
    'peer_w1_factor_rows_audited': val['lift_audit']['w1_K15_rows_RREF_key'],
    'peer_w1_order': val['lift_audit']['w1_order'],
    'outputs': ['outputs/01_baseline.json', 'outputs/02_lift_best.json', 'outputs/best_known.json',
                'outputs/04_validation.json', 'outputs/05_final_summary.json',
                'outputs/w0_state.json .. w7_state.json and w0.log .. w7.log (partial checkpoints)'],
    'scripts': ['scripts/n18_lib.py', 'scripts/n15_fast.py', 'scripts/01_verify_baseline.py',
                'scripts/02_lift_peers.py', 'scripts/03_search_n18.py', 'scripts/04_validate_best.py',
                'scripts/05_finalize.py'],
    'honest_limits': summary['honest_limits'],
    'wall': time.time(),
}
with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
    json.dump(sub, f, indent=1)

rows = '\n'.join('`' + json.dumps([int(x) for x in r]) + '`' for r in bk['K'])
w1rows = '\n'.join('`' + json.dumps([int(x) for x in r]) + '`' for r in val['lift_audit']['w1_K15_rows_RREF_key'])
cnt_json = json.dumps({k: counts_total.get(k) for k in ('proposals','valid_evals','valid_unique','repairs_attempted','repairs_ok','chains','improvements','random_trials','random_hits')}, ensure_ascii=False)
readme = f"""# c7-e-w2 -- Phase 67: deep multi-start n18 rank-6 search; new n18 R_phi record .8399756190046381 via lifted w1 n15 record

**Member:** `c7-pod-e/p67-w2` (Pod E). **Write scope:** only this member directory. **Status:** FINAL snapshot (deep 8-worker run was stopped early on parent instruction `STOP SEARCH NOW`; partial checkpoints saved).

## Headline

- **New n18 R_phi record (observed, independently validated):** `R_phi = 0.8399756190046381` (70-digit Decimal `0.839975619004636643425494162141596622596040592326133229646757603641293`), **D = 1689**, rank **6**, pivots **[0,1,2,5,9,15]**, hitting **bad 0 / 117648** nonzero codewords (independent brute lib66).
- Beats the pinned Phase66 n18 record `.854436835857356` (D1617) by **.0144612168527179** (~1.69%).
- Improvement source: **lifting peer w1's new n15 rank-5 record** (`R_phi = 0.6874849560509868`, D=563, order `[0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]`, from `../c7-e-w1/outputs/02_checkpoint.json`) via `K18 = block_diag(K15[:,order], (1,2,3))`. Our order hillclimb on n18 found no further gain (`order_gain=0`); direct n18 workers did **not** find anything below the lifted record before the stop.
- Exact n18 RREF rows (also in `outputs/best_known.json`):
{rows}
- Other metrics: R2 `{bk['R2']}`, R_J `{bk['R_J']}`, R_full `{bk['R_full']}`, Z `{val['fast']['Z']}`, E_a `{val['fast']['E_a']}`, target `{val['fast']['target']}`, C_full `{val['fast']['C_full']}`.

## Baseline verification (`outputs/01_baseline.json`)

Pinned n18 baseline = K15new rows + `[0^15 | 1,2,3]`: rank 6, pivots [0,1,2,4,5,15], hitting bad **0/117648**, D **1617**, R_phi fast `.8544368358573338`, independent Phase66 lib66 `.8544368358573489` (diff -1.5e-14), R2 `.5104226738473856`, R_J `.3994639053409945`, R_full `-.10642867614778861`, E_a 5.79095590796649, target 3.4100773858161406, Z 5.83694656835274. D set and weights exactly equal to independent lib66 signed MITM. Vectorized phi7 equals scalar phi_exact on 807-point grid (max diff 0.0); baseline min per-node C 0.38524 (>1/3).

## Evaluator (`scripts/n18_lib.py`, `scripts/n15_fast.py`)

- Exact `D(K) = {{d in {{-1,0,1}}^18 : d K^T = 0 mod 7}}` by vectorized 9+9 signed MITM (3^9 each side), then vectorized exact prefix-trie stats (sorted full-key runs) with exact two-valued `phi` (supports m<=7; fast m<=3 path only for C>=1/3, full loop for C<1/3).
- Hitting by staged brute expansion over all 7^6-1=117648 nonzero coefficient rows (float32 BLAS, exact integers); baseline timing ~14.8 ms per full candidate (hitting 5.5ms, D 6.6ms, stats 2.7ms in benchmark); n15_fast eval ~4.5ms, n15 hitting ~0.6ms.
- `n15_fast.py` implements the 7+8 signed MITM n15 evaluator (reuse of the Phase65 w1 approach, vectorized); any n15 factor better than .687484956 is lifted to n18 and recorded by worker role 5.

## Search (`scripts/03_search_n18.py`)

8 parallel workers (spawn, thread env pinned to 1), checkpointing `outputs/w<r>_state.json` and logs `outputs/w<r>.log`:
0 anneal low-T around best; 1 anneal mid/high-T; 2 multi-seed anneal (baseline, n18old D153+K6, n9+n9, n12+L+L, K6^3, archive); 3 archive/crossover evolution; 4 fibration SA over all hitting extensions `[U0|A;0|L]` (A-space, hitting structural, skips hitting check); 5 independent n15 rank-5 factor SA with every new factor best lifted to n18; 6 random-subspace penalty annealing on bad-count + hitting SA; 7 lifter/polish worker monitoring w1 outputs, lifting new n15 bests, order hillclimb and deterministic single/shear/swap polish.

Moves: single/double/triple/multi entry edits, column shears, multi-shears, column swaps/permutations, sparse row adds, row replacements, row crossover + re-RREF, mutation; hitting repair by annealed single-entry bad-count hillclimb; archive diversity cap 3 per (D, round R_phi,10); peer state import every other chain.

**Actual run counts:** the deep run was started with a 110 s budget and stopped early per parent instruction; partial checkpoint totals: {cnt_json}. Role 4 fibration confirmed the lift as its zero-A seed (`0.839975619005`, D1689); role 5 lifted w1 best at init; no worker improved below `0.8399756190046381`.
Ad-hoc deterministic probes (terminal output, not persisted as a separate JSON): on the old baseline, all 648 single-entry edits gave 382 hitting-feasible, 0 below baseline; on the lifted record, all 648 single-entry edits (346 feasible), all 153 swaps, and all 1836 single-column shears (1128 hitting-feasible) gave 0 below the record; single-A perturbations of the lifted record gave 0 below.

## Independent validation (`outputs/04_validation.json`, `scripts/04_validate_best.py`)

- RREF canonical: yes; rank 6; pivots [0,1,2,5,9,15].
- Independent lib66 brute hitting over all 117648 nonzero codewords: **bad 0**.
- Independent lib66 signed MITM D (split 9+9) vs our vectorized D: sets exactly equal, sizes 1689 = 1689, weights equal.
- Independent lib66 scalar sequential trie: R_phi `.8399756190046497` (diff vs fast -1.15e-14), R2 matches fast exactly, R_J diff +4.5e-14.
- 70-digit Decimal trie: R_phi `0.839975619004636643425494162141596622596040592326133229646757603641293`; Decimal minus fast = -1.44e-15.
- Lift audit: `rref(block_diag(K15[:,order],(1,2,3)))` equals our `best_known` rows exactly. Factor audit: K15 ordered rows rank 5, hitting bad 0/16806, D=563 (brute), factor R_phi .6874849560509877 (w1 stores .6874849560509868); factor is a genuine improvement below .7019461729036909.
- Peer w1 exact factor rows copied for audit (RREF key at w1 checkpoint, order applied):
{w1rows}
- order: `{val['lift_audit']['w1_order']}`.

## Honest limits

Stochastic/partial n18 search (workers stopped early); no global optimality claim for R_phi or rank. The new n18 best is a lift of peer w1's n15 record, not found independently by our n18 workers. R_phi remains positive (no <=0 candidate). No all-n proof / no unconditional Theta(C7) claim; corridor unchanged. No files written outside this member directory.

## Reproduce

```
cd <this dir>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_lift_peers.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_search_n18.py --seconds 110
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_validate_best.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_finalize.py
```
"""
with open(os.path.join(ROOT, 'README.md'), 'w') as f:
    f.write(readme)
print('WROTE 05_final_summary.json, submission.json, README.md; partial counts', counts_total)
