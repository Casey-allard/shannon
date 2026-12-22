# Phase 71 / Pod S / c7-s-w2 — order/edits/perturbations on n18 D2069 record

**Write scope:** this directory only (`runs/phase71/pod_s_spectral/w2_orders_edits/`).
No git/installs/pycache/other-pod writes.

## Result: current n18 D2069 record survives deep order/edit search; no lower/counterexample

Own split9+9 MITM D2069, rank6, hitting117648/0bad, evaluator:
**Rphi=.8201487036631887, R2=.5210083565050319, R_J=.37155022607157306,
Rfull=−.3661345472349442, Ea=6.3598434241945165, target=3.745073971007466,
Cfull=.03408358381113028** (assignment .8201487036600299; 3.2e−12 float/phi
rounding).  **No Rphi below .8201487036600299; no Rphi≤0.**

### (a) Orders (1922 unique evals,47.5s)
- **All153 single swaps:** best Rphi stays identity `.8201487036631887`.
- **300 random full18 permutations:** no Rphi improvement.
- **1500-swap annealing** from best: no Rphi improvement.
- Best Rphi identity/identity perm `.8201487036631887`.
- **Best R2 order `.21300250132395782`** and best R_J `.1268714183589923` at
  perm `[0,3,2,1,10,5,6,7,17,13,8,12,15,4,9,14,16,11]`, Rphi
  `.908883715481986` (R2/RJ tradeoff; not Rphi).
- **Sign flip col0 invariant:** Rphi diff0.0,R2 diff0.0.
- Column permutations are coordinate order (covered); no exact18! DP.

### (b) Local edits (free columns12: [4,6,7,8,10,11,12,13,14,15,16,17])
- **Single entries in all12 free columns:**432 candidates tried; **432 rank6**;
  **205 hitting** evaluated via MITM/eval (26.3s). **Best Rphi edit [0,8,3]
  tied baseline `.8201487036631887`** (edits [2,4,5],[3,7,2] also tie); no
  improving single edit.  Top10 metrics in JSON.
- **Random two-entry edits:**58 tried,58 rank6, **12 hitting**; best Rphi
  **.8362582942142067** (edits [[3,15,5],[5,0,0]], D2027,R2 .5438857076153782),
  worse. Top5 in JSON.
- **Random single-row replacements:**30 tried, **1 hitting**; best Rphi
  **1.0458346053990595** (D2121,R2 .7008965065737258), worse.
- Row/GL4 row operations preserve rowspace; pivot single entries not enumerated
  in this run; no greedy multi-edit improvement followed because no single edit
  improved baseline.

### (c) Shears/twists/couplings
- No clean line/H3 block decomposition of n18new identified; no new n18
  shear/twist scan performed.  Coordinate permutations/exhaustive single swaps
  and sign flips covered above; general column GL does not preserve hitting.
  Shears from n18new go to n21 and were verified in Phase70 (new n21 record);
  H3/K6min additive products verified Phase70.

## Time/counts
Total76.9s: order47.5s; edits26.3s; two-entry2.4s; rows0.7s. Order unique1922
(153 swaps+300 random+1500 anneal); single free edits432/205 hitting; two58/12;
row30/1.

## Caveats
No exact18! order DP; single-entry scan only free columns (not pivot-column
entries); two-entry/rows random; no n18 block-shear/twist search; no global-min
/all-n proof; all numeric double; no exact rational certificate; no finite-only
Theta(C7) claim.

## Files
- `scripts/01_n18_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
