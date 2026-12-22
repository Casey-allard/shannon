# Phase 65 / Pod S / c7-s-w2 — independent n15 order/edit/shear search around n12new⊕line

**Write scope:** this directory only (`runs/phase65/pod_s_spectral/w2_n15_orders_edits/`).
No git/installs/pycache/other-pod writes.

## Result: baseline Rphi .7115789432392696 survives deeper search; no lower/counterexample

Baseline K15 rows (4 n12new rows +0_3, line row [0_12|1,2,3]):
**rank5, hitting True all16806/0bad, D459, Rphi=.7115789432392696,
R2=.41531757806762526, R_J=.333045778541301, Rfull=−.0631534692015503,
Ea=4.793284846562089, target=2.8225862049045243, Cfull=.06332768170534316**
(assignment reported Rphi .7115789432432673; 4e−12 float/phi rounding).
No Rphi below .7115789432432673; no Rphi≤0.

## (a) Orders / interleavings (3151 unique evals,10.1s)

- 10 block-preserving random interleavings: max ΔRphi 1.33e−15, max ΔR2
  4.44e−16 — additive invariant.
- **Exhaustive105 single swaps:** best Rphi stays identity .7115789432392696;
  best single-swap R2 .2156746615458096 (Phase63).
- **600 random coordinate permutations +2500-swap annealing from identity:**
  best Rphi stays identity/perm identity .7115789432392696; **best R2 order
  .21566451837609613** at perm [1,0,9,3,4,6,12,8,13,11,2,10,7,14,5], Rphi
  .7773707223588455 (R2 lower, Rphi higher tradeoff).  Best R_J tracked in JSON.

## (b) Local edits (MITM general n15 kernel)

- **All450 single-entry edits:**450 rank5 checked; **270 hitting** evaluated
  (2.6s). **Best Rphi .7115789432392696 tied baseline** (edits [0,4,5],
  [0,5,5], [1,1,6], [1,11,3], [2,2,6], etc all tie within1e−15); no single-edit
  improvement.  Top10 metrics in JSON.
- **60 random two-entry edits:**58 rank5, **22 hitting**; best Rphi
  .7115789432392696 tied baseline (edit pair [[0,1,0],[2,1,0]], D459); next
  candidates .721084,.721143 worse.  No two-edit improvement.
- **40 random row replacements:** **2 hitting**; best Rphi .7661173781824995
  (D587,R2 .48285202759886126, row4 replaced), worse; second .773087.  No
  row-replacement improvement.
- Exact order optimization on top edits not run because no edit improved baseline
  Rphi (no candidate below record to optimize).

## (c) Shears / lower-left couplings

- **Lower-left shear row5=(t|L3)** with random t∈F7^12 (3 samples): hitting
  True all16806/0bad,rank5, D589, Rphi **.782889848211,.767756904625,
  .777701159364** (R2 .48496–.50399) — all worse than baseline; note D changes
  with t (not invariant), no lower found.  Not exhaustive over F7^12.
- **Upper shears (K12 rows|s_i e1) ALL2401** were scanned in Phase63 w2:
  best Rphi stayed split s=0 .7115789432392696; any general Φ∈F7^{4×3} reduces
  to effective c=Φv∈F7^4 already covered by those2401 (s_i e1 realizes all c).
  Not rerun here.
- Row/GL4 row operations leave rowspace; column permutations covered by order
  search; sign flips invariance; general column GL not a valid hitting-preserving
  move generator.

## Timings/counts
Total13.1s: order10.1s; single edits2.6s; two-entry0.2s; rows0.1s; lower-left
3 samples included.  Counts: order evals3151; single450/270 hitting; two60/22;
row40/2; lower-left3.

## Caveats
Order search is stochastic + exhaustive105 swaps, not exhaustive15!; edits
single-entry exhaustive but two/row sampled; lower-left only3 random t;
no n15 general block-triangular Φ beyond upper shears already covered.  All
numeric double; no exact rational certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim.

## Files
- `scripts/01_n15_deep.py`
- `outputs/01_n15_deep.json`, `02_summary.json`, `run.log`
