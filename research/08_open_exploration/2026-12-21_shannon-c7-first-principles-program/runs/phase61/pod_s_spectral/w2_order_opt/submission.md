# Phase 61 submission — D153 order optimization: NEW n12 Rphi .564248133096

**Worker:** c7-s-w2 (task-243, tree-6be26c8968d658d3).

## New best order
Base D153 RREF rows Phase60; best order **perm [0,1,2,4,5,9,3,8,11,6,7,10]**
(ordered K rows in `02_witness_verified.json`). Independent direct3^12 enumeration
+trie_lib.eval_D:
- **Rphi=.5642481330958664** (Phase60 .5650165430592486, Δ−.0007684099634),
  **R2=.3392741907888173,RJ=.2557037819542387,Rfull−.1475734498964143,
  Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124675**,
  D153, rank4, hitting2400/0bad.
- EC ordered [.5567064338431019,.5918465348337796,.5416174782452956,
  .5464215952332351,.7819225977834675,.9438310515172803,1,1,1,1,1,1].
No Rphi≤0.

## Search (16337 evals,30.6s)
- Sign flip col0 invariant (diff −4.4e−16).
- Exhaustive66 single swaps: no Rphi improve; best R2 single-swap .219495674528.
- Greedy from identity0 steps; multi-start greedy25 Rphi starts+10 R2 starts
  found new order .5642481330958686; annealing6000 swaps no further improve.
- Best R2 order perm [2,10,4,7,0,9,5,3,6,11,1,8],R2=.06668604284844148,
  Rphi=.6818876320814118 (tradeoff).
- Local edits:288 checked rank4,105 hitting; best Rphi edit tied base
  .5650165430592482; top3 edit + one-pass order swaps did not beat new order.
  0.37s edit time.

## Coverage/caveats
Multi-start/anneal not exhaustive over12!; no BnB/Hessian; edits single-entry
only; no multi-edit around new order. All numeric double; no exact certificate;
no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order_edit.py`
- `outputs/01_search.json`, `02_witness_verified.json`, `03_summary.json`,
  `run.log`
