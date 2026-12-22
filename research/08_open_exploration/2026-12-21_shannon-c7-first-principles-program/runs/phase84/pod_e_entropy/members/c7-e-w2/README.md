# Phase84 Pod E w2 — fresh independent deep n18 K18 structural search

**Status:** `BASELINE_HOLDS_NO_STRICT_IMPROVEMENT`. No genuine strict improvement below pinned baseline; no R_phi<=0; rank6 + bad0/117648 + all exact metrics maintained. Corridor unchanged; no global proof.

## Pinned baseline verification (PASS)

- K18 RREF rank 6, pivots [0, 1, 2, 3, 5, 9], hitting bad 0 / 117648 nonzero words, D=2069.
- Float R_phi 0.8201487036600299, R2 0.5210083565049737, R_J 0.3715502260715797, R_full -0.3661345472349429.
- Exact Decimal80 R_phi `0.8201487036600281658577678895733808781464077347795470474464486095301803406474159`.
- Independent phase66 lib66 RREF/MITM-D/scalar trie + pure-Python scalar hitting enumeration + Decimal70/80 all agree. Brief Decimal70 line (`...530270`) has a late-digit typo; brief w3 Decimal80 and our Decimal80 agree on `...530180340647`. This is an exact-tie rounding note, NOT a candidate improvement.

## Fresh methods, seeds, exact budgets

- **Order SA** (orderA, seed 840102): 22016 exact order evals, 17 chains, 6998 accepted, 0 improvements, 200.1s complete=True. All moves permutation-asserted; old slice-bug artifacts deleted and never reported.
- **Exhaustive single-column replacements** (sign-pair quotient total 72455): 72455 exact evals, rankfail 0, 298.7s complete=True. Top float 0.8201487036600281 (D 2069) is exact Decimal tie to baseline, no strict improvement.
- **Joint SA saA** (seed 840201, tstruct/torder varied): 16080 proposals, 11006 exact metric evals, struct_acc 178, order_acc 3198, new_best 0, elapsed 170.9s complete=False; best 0.8201487036600299.
- **Joint SA saB** (seed 840202, tstruct/torder varied): 6945 proposals, 4590 exact metric evals, struct_acc 310, order_acc 1536, new_best 0, elapsed 70.0s complete=True; best 0.8201487036600299.
- **Joint SA saC** (seed 840203, tstruct/torder varied): 8149 proposals, 5536 exact metric evals, struct_acc 64, order_acc 1622, new_best 0, elapsed 70.0s complete=True; best 0.8201487036600299.
- **Tools/shears/row-mixing** (seed 840301): GL(6,7) row mixing 50/50 pure-gauge canonical K equal, row swaps 15/15, column sign flips 18/18 invariant; exhaustive shears 1836 candidates, 918 feasible exact evals best exact tie; row replacements 648 candidates, 0 feasible exact evals.
- **Beam/evolution** (seed 840311): 2723 generations, 55.0s complete=True, best 0.8201487036600299, counts {'props': 0, 'mut_col': 1438, 'mut_edit': 750, 'cross_col': 313, 'cross_row': 19, 'order_acc': 4, 'new_best': 0, 'hitfail': 487, 'rankfail': 154, 'struct_acc': 6, 'evals': 4477}.
- **ILS** (seed 840312): 65.3s complete=True, best 0.8201487036600299, counts {'epochs': 3, 'kicks': 3, 'kick_accept': 0, 'order_desc': 3, 'struct_samples': 70, 'struct_impr': 0, 'new_best': 0, 'evals': 9709}.
- NOTE: saA was stopped at the parent finalize order after 170.9s (16080 proposals, 11006 exact metric evals, best = baseline); its checkpoint has complete=False. All other listed runs completed their full budgets.

## Exact validation of best candidate

- Selected `sweep_best` from 3 scanned / 3 valid: rank6 bad0/117648 D=2069, checks all True.
- Exact R_phi `0.8201487036600281658577678895733808781464077347795470474464486095301803406474159`; exact delta vs pinned baseline `0E-79`; strictly below baseline: False.

## Files

scripts/: `base_data.py`, `n18_lib.py`, `search_lib.py`, `01_verify_baseline.py`, `02_exhaustive_cols.py`, `03_order_sa.py`, `04_joint_sa.py`, `05_evolution_ils.py`, `06_validate_best.py`, `07_finalize.py`; outputs/: baseline validation, exhaustive sweep JSON/log, order state, joint SA states/logs, tools.json, beam/ils states/logs, `06_validation.json`, `FINAL_SUMMARY.json`.

No all-n proof, no unconditional Theta, EOH out of scope. Independent audit by w5 recommended.
