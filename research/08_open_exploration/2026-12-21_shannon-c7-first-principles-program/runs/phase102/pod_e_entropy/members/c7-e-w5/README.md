# c7-e-w5 — Phase 102 independent PTC audit (p102-w5)

**Verdict (finalize snapshot): FAIL / INCOMPLETE on the Phase102 core target.**
No completed rigorous all-ℓ proof of `P_B(ℓ=±1) ≤ p*` for `B=n24new` or `B=n30new` was
delivered by w1/w2/w3 at snapshot, and **no counterexample** `P1(ℓ)>p*` was found.
**Major audit finding: the Phase101 n21 "complete exhaustive" BnB proof is UNSOUND as
written** (`dfs(1)` fixed `t[0]=0`, covering only the hyperplane) and must not be cited;
the corrected full n21 BnB did not complete in the available snapshot time. Hence the
n21 all-ℓ bound is currently **not established** either.

Exact thresholds: `p* = 0.526047541800843515323827385989659804076866996857…`.
Recurrence-only; not Θ(C7); corridor unchanged; no rate/fixed-point improvement.

## 1. Independent baseline (PASS) — `scripts/01_baseline.py`, `outputs/01_baseline.json`

From Phase100 w1 raw arrays, independently verified:
- `D` entries signed ternary `{−1,0,1}`, exactly one zero row, ±-closed, weights=Hamming.
- `K·Dᵀ=0`; dim W=rank D = **13 / 14 / 19**; rank K = 7/8/10; dims match meta.
- `Z = Σ_rows u^wt`: n21 `7.83219221816107049173674727921…`,
  n24new `10.50947344195660018305304136868…`,
  n30new `18.92239902041132303014853349940…` (Decimals agree to ~1e-16 rel.).
- Coordinate (pivot chart) p_+: n21 max `0.4968534945908326` (j=10),
  n24new `0.4968534945908151` (j=11), n30new `0.4968534945902757` (j=16), all < p*.
- Thresholds `θ_B = 1−1/Z_B−p*`: n21 `.34627428430536111999…`,
  n24new `.3788002124160580406419602205…`, n30new `.4211050365312530541953994264…`.
  (Phase101 w1's partial n24new theta `…211416058` was a 1e-9 typo; w3's `…21241605804`
  and my exact value agree.)

## 2. F2 decomposition independently verified (PASS) — `scripts/02_structure_dual.py`

- **n24new**: y=(first 3) blocks: y=0: 7721 rows with x-set exactly D21; y=±r,
  r=(1,1,−1): 7517 rows each, x-sets = ±coset; wt=3+wt(x) on coset. In pivot chart
  t=(s,t21)∈F7¹⁴ is exactly `(y-pivot value, W21* functional)`; random dual identity
  maxdiff 0. Distribution decomposition
  `P24(c) = [W21(c;m) + u³(C₊(c−s;m)+C₋(c+s;m))]/Z24` matches direct to 4.3e-15.
  **Exact identity** `Σ_{coset}u^{wt x} = Z21` in the field (integer difference polynomial
  divisible by minimal polynomial `u³−2u²−u+1`), hence `Z24=(1+2u³)Z21` exactly.
- **n30new**: 47 distinct y patterns; y5=0: 11 patterns × 7721 = 84931 rows with x∈D21;
  y5=+1: 18 × 7517 = 135306 rows coset; y5=−1: 18 × 7517 = 135306 rows ±-coset.
  Pivot chart t=(s6,t21)∈F7¹⁹; dual identity maxdiff 0; full distribution decomposition
  matches direct to 1.2e-13. `Z30=W0·Z21+2·W1·Z_cos` verified.
- decoupled coset-only bound fails: w3's partial coset BnB found `good_C/Cw ≥ .8324587>p*`;
  my independent hillclimb found `.8139624822 > p*` at `b=5,t=[1,6,3,5,0,1,0,2,0,0,1,5,0]`
  (`outputs/08_coset_only_failure.json`). This is **not** a counterexample to total p_+.

## 3. w1 (n24new F2 + BnB) — prep PASS; no completed proof at snapshot

- `01_prep.py` tables independently reproduced: C0=D21 pivot chart, Cp=(Xp−x0) pivot chart,
  q0=u^wt21, qc=u^wr, B21, x0; formula `p_+=(S0+2u³Sc[b])/Z24` matches direct D24 to
  **8.3e-17** (`scripts/06_verify_w1_prep.py`). `Mc−Z21` float-only 8.9e-16, exact zero in field.
- `bnb_input.txt` (11377 rows = 3860 D21 pairs + 7517 coset rows): parsed/validated;
  depth consistent; q formula error ≤6.9e-18; printed qsum=1.2141522037605634 vs exact
  1.21415220376056354; bad-mass→p_+ matches direct to 7.5e-14 (`scripts/07_verify_w1_bnb.py`).
  theta meta `0.5082856320817906` is 2.8e-17 **above** exact theta (conservative).
- `04_exact.json`: exact distributions verified for a=e0+e13 (p±1=.49845663482408279050,
  p±2=.06328654520095440692, p±3=0; G21 −.004699871858…, G12 −.004275135361…).
- **Snapshot status**: `05_bnb_b0/b1/b2.json` were 0 bytes with bnb3 processes still running
  (~2 min CPU at 11:26:34); `04_bnb_n21_corrected.json` 0 bytes. **No completed BnB
  certificate**; w1's fixed-b program uses correct `dfs(0)` and sign symmetry for b=0
  (first nonzero t∈{1,2,3}), full F7 enumeration for b≠0; source logic is sound if a run
  completes with leaves=0 and minSlack > rounding (~1e-12). Not available at snapshot.

## 4. w2 (n30new factor/search) — data PASS; search-only, no proof

- `n30_factor.bin` independently verified (`scripts/04_verify_w2_factor.py`): C0 multiset =
  D21 pivot chart with matching weights; C1 = coset pivot chart; Y0/Y1 = 11/18 correct
  y-patterns; factor distributions match direct D30 for random (c,tau) to **7.9e-14**.
- All 24 `search_tau_1020001.log` restarts exhaustively recomputed over all 7⁶ tau:
  max |claimed−recomputed| = **2.2e−16** (`scripts/05_verify_w2_search.py`).
  Best found: p±1 = **0.5006822623893140519…** (exact Decimal), p±2=.0308718658867,
  p±3=.0082546960045, G21=−.003163544556, G12=−.002164092183 (both negative). This is
  < p* by .02537 and below the prior n30 coordinate best .5101904411334427.
- w2's later `q_*` component runs (`q_0_*` D21-part, `q_1_*` coset-part, values up to
  .8778) are single-component objectives, **not** total p_+; they do not contradict the
  coset-only failure. No w2 proof; n30new BnB not completed (only prefix simulations).

## 5. w3 (theory/validator/corrected BnB) — verification PASS; corrected n21 incomplete

- `01_verify.json` now 65/65 PASS (after w3 fixed n30 sign handling). Earlier bugs found by
  audit and confirmed fixed: signed D treated as mod7 mapped y5=−1 to class 0; pstar
  tolerance compared 120-digit value to 80-digit reference with 1e-95 tolerance;
  `n30_y5_zero_x_is_D21`, `n30_y5_minus_neg`, `n30_Z_identity` then false. `05_validator.json`
  33/33 PASS. **Residual flag**: `L3_12` in both scripts is still
  `0.1203379358188499478328…` (typo) vs authoritative phase98
  `0.1203379358188478944743…`; harmless for all audited candidates because p±3=0.
- `bib_n24f2.txt` (11377 pair rows) independently verified
  (`scripts/03_verify_w3_bnb24.py`): qsum=1−1/Z24 to 2.2e-16; random t'→ambient map
  reproduces direct D24 distributions to **7.9e-15**; best candidate rows P1 .4984566348240884
  vs direct .4984566348240828 (float summation diff). meta theta `.37880021241605804` is
  6.4e-19 below exact theta; partial minSlack 5.17e-7 would be ample if run completed.
- **AUDIT FINDING (confirmed, critical)**: Phase101 w1 `bnb_bad.cpp` main calls
  `dfs(1,0.0L,t)`; rows are evaluated at entry before branching `t[k]`, so `t[0]=0` is
  fixed and only `t[1..12]` branched. `06_export_bnb.py` has no outer t0 loop. Corrected
  solver must use `dfs(0)`; w3's corrected n21 run hit its 300 s cap:
  **nodes 69,206,016, pruned 59,319,435, leaves 0, stopped=true, complete=false,
  minSlack 8.07e-9 → NOT a proof** (`outputs/04_bnb_n21_corrected.json`). My own
  independent no-cap copy of the corrected solver on Phase101's `bib_n21.txt` (scripts/bnb_w5.cpp
  → outputs/bnb_w5) was still running at snapshot (≈5.5 min CPU, files empty at 11:26:34).
- w3 n24f2 BnB partial: 1,000,001 nodes, pruned 857,133, leaves 0, **complete=false**,
  minSlack 5.17e-7 → NOT a proof. Coset-only run found good_C/Cw≥.8324587>p* → decoupled
  reduction fails. n30new BnB not attempted by w3.

## 6. Gains / rates

No `p_+>p*` counterexample anywhere, so no fixed-point p update, outer F2 candidate, or
rate improvement is triggered. Verified exact gains for best candidates:
- n21 coordinate a=e10: p±1=.49685349459083358648, G21=+.000295794901189859, G12=+.001764771570084525.
- n24new a=e0+e13: p±1=.49845663482408279050, p±2=.06328654520095440692, G21=−.004699871858088284, G12=−.004275135361906952.
- n30new a=e22: p±1=.51019044113344272118, G21=+.000303734869063074, G12=+.001812143007231236.
- w2 n30new best: p±1=.50068226238931405190, G21=−.003163544556, G12=−.002164092183.
All `G_A < δ_A p*` (δ21p*=.000313175176067323, δ12p*=.001868465767856766).
Universal `p_+≤p*` would give `G_A≤δ_A p*` immediately since losses are nonnegative.

## Deliverables
`scripts/audit_lib.py`, `01_baseline.py`, `02_structure_dual.py`, `03_verify_w3_bnb24.py`,
`04_verify_w2_factor.py`, `05_verify_w2_search.py`, `06_verify_w1_prep.py`,
`07_verify_w1_bnb.py`, `bnb_w5.cpp`; `outputs/*` logs/JSONs incl. `final_summary.json`,
`README.md`, `submission.json`, `submission.md`.
