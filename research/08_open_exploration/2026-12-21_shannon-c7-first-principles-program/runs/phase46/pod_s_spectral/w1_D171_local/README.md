# Phase 46 / Pod S / worker `c7-s-w1` — **R2≤0 COUNTEREXAMPLE at n12** via local mutation/order

**Write scope:** only `runs/phase46/pod_s_spectral/w1_D171_local/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## BOTTOM LINE — R2 POSITIVITY KILLED AT n12

Starting from D171 record K0, **coordinate swap [6,11]** gives a valid n12 rank-4 hitting crystal (hitting_bad=0 among 2400 nonzero, D=171) with:
```
R2 = -0.09165432488815961   (NEGATIVE; directly verified by independent full D enumeration)
R_phi = +0.6311841667604474 (>0)
R_J = -0.15422032613443948 (negative)
R_full = -0.20070418698672654 (invariant)
Ea=4.128111492897206, target=2.430890490582186, Cfull=.10750839906863438
```
**R2≤0 achieved.** This is a genuine P12 uniform crystal (coordinate permutation of a hitting crystal; K'=K0 columns6,11 swapped), so **R2 positivity as a lower-bound route is refuted at n12**, not just R_J/R_full. Rphi stays positive at all tested points; no Rphi≤0 found. Actual H−L12=1.17613854148181>0; no finite-only Θ claim.

Also found negative-R2 single-entry edit: K[3,7]: row index3 (r4) coord7 0→5 gives valid D=149 crystal with **R2=−.01231490227476506**, Rphi=.6582381080606776, RJ=−.05320755704881108, Rfull=−.09618511177123912 (direct verified in `02_verify_negative_R2.json`).

## 1. Baseline validation (`outputs/01_exhaustive_edits.json`, 5.5 s)

K0 given D171 record: rank4, hitting all 2400 nonzero bad0, D=171, Z=3.241831803465, R2=.013283064285296, Rphi=.638258822395037, RJ=−.059821711058446, Rfull=−.200704186986727, Ea=4.128111492897207, target=2.430890490582187, Cfull=.107508399068634 (matches assignment; tiny 1e−14 evaluator float differences).

## 2. Exhaustive single-entry edits, row3/row4 moves, swaps, symmetries

- **Exhaustive single-entry edits:** 4×12×6=288 tested; **82 valid** rank4 hitting bad0; 3.67 s. Best R2: **edit [3,7] 0→5** → D149, **R2=−.01231490227476506**, Rphi=.658238108060678, RJ=−.053207557048811, Rfull=−.096185111771239. Best Rphi from single edits = baseline (no improvement). Full rows all 82 in JSON.
- **Row4 shift moves** (5e6 moved from coord6 to other pos/val 1..6): 54 candidates, **0 valid hitting**, no result.
- **Row3 last3 moves**: 18 candidates, 1 valid (moves the2 to pos9 same vector) = baseline metrics.
- **Coordinate swaps 66 (on baseline D171):** best R2 **swap [6,11]** → **R2=−.09165432488816005**, Rphi=.6311841667604474, RJ=−.154220326134440; Rfull invariant. Best Rphi swap [4,6] → Rphi=.595788038084916, R2=.082276316423259, RJ=−.00307338145. Full66 rows saved.
- **Sign flips:** all 12 single coordinate sign flips + global negation invariant R2/Rphi/RJ (max abs diff 0.0).
- **GL4 row additions:** 5 random invertible 4×4 row matrices produce D/rank/hitting same and metrics identical to baseline (all_same=True).

## 3. Direct verification of negative witnesses (`02_verify_negative_R2.json`)

Independent full D enumeration (all 3^12=531441 offsets) and hitting all2400 coefficients:
- **swap6_11 K' rows** (K0 with columns6↔11):
```
[4,5,0,5,2,1,0,3,4,4,0,1]
[5,3,4,5,5,6,0,3,1,2,0,5]
[0,0,0,0,0,0,0,2,3,2,0,1]
[0,0,0,0,0,0,0,0,0,1,2,5]
```
rank4, hitting_nonzero2400, bad0, **D=171**, Z=3.241831803465. R2 **−.09165432488816**, Rphi **+.63118416676045**, RJ−.15422032613444, Rfull−.20070418698673, EC levels recorded.
- edit K0[3,7]=5 K' rows:
```
[4,5,0,5,2,1,1,3,4,4,0,0]
[5,3,4,5,5,6,5,3,1,2,0,0]
[0,0,0,0,0,0,1,2,3,2,0,0]
[0,0,0,0,0,0,5,5,0,1,2,3]
```
rank4 bad0, D=149, R2−.01231490227477, Rphi+.65823810806068, RJ−.05320755704881, Rfull−.09618511177124.

## 4. Limited hillclimb (`03_local_hillclimb.json`, 24.4 s)

- Order: random160 (3.28 s) none beat baseline/swap; greedy swap hillclimb from identity/best random:
  - R2 best **−.09165432488816** at order [0,1,2,3,4,5,11,7,8,9,10,6] (same swap [6,11]).
  - Rphi best **.5871870592492545** at order [0,1,3,2,6,5,4,7,8,9,10,11]; R2 for that order in JSON; still above known n12 Rphi best .573899143626 (no Rphi record).
- K single-entry hillclimb (2 sweeps, all valid entry neighbors each):
  - R2 best **−.019005533140447** after 2 edits (r2 col10 0→3; r4 col7 0→5), Rphi .648368687778; less negative than swap−.09165.
  - Rphi no accepted improvement beyond baseline in limited hillclimb.
- No Rphi≤0; Rphi remains positive in all tests.

## 5. Interpretation / limits

- **Negative R2 at a valid n12 P12 crystal directly verified**; coordinate permutation preserves P12/hitting/rank and changes sequential order, so R2 positivity over all orders/crystals is false at n12. This does not refute actual H−L12 (positive 1.17613854148) or Rphi positivity; R_J/R_full negativity was already known. Rphi best known `.573899143626` not beaten by our tested points (best ours `.587187059249`).
- Search coverage: exhaustive single-entry, structured shifts, all66 coordinate swaps, sign flips, GL4 sample, random160 orders, limited hillclimb; not exhaustive multi-edit/twist space. Float64 D-trie; no all-n/global theorem claim; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_exhaustive_edits.py` (~5.5 s), `02_verify_negative_R2.py` (~1 s), `03_local_hillclimb.py` (~24.4 s).
- `outputs/01_exhaustive_edits.json`, `02_verify_negative_R2.json`, `03_local_hillclimb.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
