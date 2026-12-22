# Phase 62 submission — exact order DP + edits around n12 D153 record .5590882802896164

**Worker:** c7-s-w2 (task-246, tree-6be26c8968d658d3).

## Seed/result
K rows identity as Phase61 w1; our evaluator D153,rank4,hitting2400/0bad,
**Rphi=.5590882802865407,R2=.3340663669789756,RJ=.2517945674526496**
(w1 .5590882802896164; 3e−12 rounding). No Rphi below record; no≤0.

## Independent exact order DP (3.14s)
Own subset DP over all12! orders (4096 subsets×12):
- **min sumEφ Rphi=.5590882802865407 at identity**; also order
  [0,1,2,3,4,7,5,6,8,9,10,11] same within1e−15 (tie swap5↔6); no lower order.
- **min R2 order [0,9,3,4,1,11,2,5,6,7,8,10]: R2=.0637359215686839,
  Rphi=.6807799100733,RJ=.0206862736049** (tradeoff).
- min RJ same order as R2.

## (b) Swaps/random/anneal/sign
66 single swaps: no Rphi improvement (bestR2 single .13442345045716 at
[0,1,9,3,4,5,6,7,8,2,10,11],Rphi .6248793; bestRJ .0748744101376 at
[0,9,2,3,4,5,6,7,8,1,10,11],Rphi .6500221). 1200 random perms best identity.
2500-swap anneal no improvement. Sign flip col0 invariant (Rphi diff0, R2 diff
−4.4e−16). Total order evals3766.

## (c) Edits/rows/multi-edit
288 rank4 single-entry edits, **123 hitting** (0.39s); best edit [1,11,3]
Rphi .5590882802865402 = float-tie base (diff −5e−13, not real improvement);
top edits [0,0,6],[0,4,5],[0,5,5],[1,1,6] tie. Exact DP on top5 edits: best
order same tie, no lower. Greedy multi-edit no improvement (trajectory empty).
250 random row replacements:11 hitting; best Rphi .6169583029103 (D149,
R2 .3846084203493), worse. Row/GL4 ops preserve rowspace; column perms covered
by DP; sign flips invariant.

## Coverage/caveats
Exact order DP exact for fixed D153 space (float/phi rounding); not exhaustive
subspace/local multi-edit beyond greedy; no global-min/counterexample claim;
all numeric double; no exact rational certificate; no finite-only Theta(C7)
claim; no all-n proof.

## Files
- `scripts/01_order_edits.py`
- `outputs/01_dp_edits.json`, `02_summary.json`, `run.log`
