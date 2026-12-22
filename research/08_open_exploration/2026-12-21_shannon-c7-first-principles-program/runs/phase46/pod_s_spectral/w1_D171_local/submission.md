# Phase 46 submission — `c7-s-w1`: R2≤0 counterexample at n12 from D171 local/order moves

**Scope:** Phase 46, Pod S, task-207. Write scope only this directory.
**Verdict:** **R2 positivity REFUTED at n12.** Coordinate swap [6,11] of D171 record gives valid rank4 hitting2400 bad0 D171 P12 crystal with **R2=−.09165432488815961**, Rphi=+.6311841667604474 (>0), RJ=−.15422032613443948, Rfull=−.20070418698672654. Direct independent D enumeration verified. Also single-entry edit [3,7] 0→5 valid D149 R2=−.01231490227476506. Rphi stays positive; no Rphi≤0 found. No finite-only Θ claim.

## 1. Baseline/exhaustive edits (all timings in README)

Baseline K0 D171 rank4 hitting0 R2=.013283064285296,Rphi=.638258822395037,RJ=−.059821711058446,Rfull=−.200704186986727 (matches). Exhaustive single entries: 288 tested,82 valid,3.67s; best R2 edit[3,7]0→5 D149 R2=−.012314902274765,Rphi=.658238108060678,RJ=−.053207557048811,Rfull=−.096185111771239; best Rphi unchanged baseline. Row4 shifts 0/54 valid; row3 moves1 valid=baseline. All66 coordinate swaps best R2 **swap[6,11] −.09165432488816**, best Rphi swap[4,6] .595788038085. Sign flips/global negation invariant maxdiff0.0; GL4 row combinations 5/5 identical baseline.

## 2. Direct verified negative witnesses (`02_verify_negative_R2.json`)

- **swap6_11** K' rows `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,0,0,0,1,2,5]]`: rank4,hitting2400 bad0,D171,Z3.241831803465; **R2=−.09165432488815961**, Rphi=+.6311841667604474, RJ=−.15422032613443948, Rfull=−.20070418698672654, Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863438. Full D enumeration all3^12.
- **edit r4c7 0→5**: D149 rank4 bad0; R2=−.01231490227476506,Rphi=.6582381080606776,RJ=−.05320755704881108,Rfull=−.09618511177123912,Ea3.931516899691751,target2.315123286148564,Cfull.108724494008195.
- H−L12=1.17613854148181>0; Rfull negative was already allowed; actual gap not refuted.

## 3. Hillclimb

Order: random160 none beat swap; R2 hillclimb best −.09165432488816 same swap; Rphi best .58718705924925 at order [0,1,3,2,6,5,4,7,8,9,10,11], still > known n12 Rphi best .573899143626. K single-entry hillclimb: R2 best −.019005533140447 after2 edits (r2c10 0→3,r4c7 0→5), less negative than swap; Rphi no improvement.

## 4. Files

`scripts/01_exhaustive_edits.py`,`02_verify_negative_R2.py`,`03_local_hillclimb.py`; outputs `01_exhaustive_edits.json`,`02_verify_negative_R2.json`,`03_local_hillclimb.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
