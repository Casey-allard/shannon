# Phase 60 / Pod S / c7-s-w2 — **NEW n12 R_phi record .565016543059** via random/evolutionary hitting search

**Write scope:** this directory only (`runs/phase60/pod_s_spectral/w2_global_random/`).
No git/installs/pycache/other-pod writes.

## HEADLINE: Rphi .5650165430592464 < D141 .5692533082091198 (verified)

Independent direct check (all3^12=531441 ternary vectors + trie_lib.eval_D) and
full rank/hitting:
- **K12 rows (RREF 4×12 over F7):**
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
- **rank4, hitting True all2400 nonzero/0bad, D=153.**
- **Rphi=.5650165430592464, R2=.3432971489908172, R_J=.25736918678560894,
  R_full=−.14757344989641386, Ea=4.034708077850381,
  target=2.3758887122106733, C_full=.10770974002124675.**
- Improvement over D141 Rphi .5692533082091198: **Δ=−.0042367651499**.
- EC per level: [.5567064338431019,.5918465348337796,.5416174782452955,
  .9248320761911815,.5479046517551005,.7945015207451235,1,1,1,1,1,1];
  D weight histogram in `02_witness_verified.json`.
- Provenance: anneal2 **K6r2 lineage** (block tensor K6r² seed), mutation-
  annealing on hitting subspaces; RREF rows. Full details/EC/Ephi/Eneg, D hist,
  independent check in `02_witness_verified.json`.

## Search (`01_search.py`, 52.4s)

- Seeds: D141 ordered, D149, D171, Kstar², K6r² (tensor K6r² block diag).
- **Diversity/global generation:** 3500 random coordinate permutations of seeds;
  12 random penalty-annealing trials on arbitrary random 4×12 matrices minimizing
  bad hitting count (T from2.5→.03) → **3 novel random hitting subspaces**
  (Rphi .883496778153 D179; .7490812566826 D161; third in run.log), all worse
  than record.
- **Evolutionary/local:** annealing rejection-walk on hitting spaces from5
  seeds ×4 reps,900 steps each; mutations single-entry, column swaps;
  acceptance SA. Best improved D141→.56506157→.56503188→**.565016543059**
  during anneal2 K6r2 lineage.
- **Counts:** 11,973 valid hitting rank4 subspaces evaluated (11,973 distinct
  RREF keys; cache no duplicates),3,500 permutations; 52.4s total; also best
  sampled R2 **.02766333635717766** at separate K in `01_search.json` (not Rphi
  best, Rphi higher).  No Rphi≤0; no Rphi counterexample.
- Validation: final best direct enumeration independent; rank4, hitting2400/0bad,
  D153, values match MITM/trie evaluator.

## Coverage gaps/caveats
- Search is stochastic/evolutionary, not exhaustive over all rank4 hitting
  subspaces; no crossover implemented; no full coordinate-order optimization
  beyond random permutations; no repairs beyond rejection/penalty anneal; no
  dense-Hessian/order search around new record.  All numeric double; no exact
  rational certificate; no finite-only Theta(C7) claim; no all-n proof; best
  found finite n12 only.

## Files
- `scripts/01_search.py`
- `outputs/01_search.json`, **`02_witness_verified.json`**, `03_summary.json`,
  `run.log`
