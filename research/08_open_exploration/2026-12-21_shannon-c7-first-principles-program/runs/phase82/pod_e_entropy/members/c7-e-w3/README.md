# Phase 82 Pod E w3 — independent n24 D23163 baseline verification, theory & guidance

**Role:** independent baseline verification / structural-search landscape /
random-gauge & column-edit theory / small exact probes.
**Scope:** writes only under `runs/phase82/pod_e_entropy/members/c7-e-w3/`.
**Verdict:** baseline **PASSES all independent checks** (70/70 in script 01,
29/29 in script 02). **No new record, no R_phi <= 0, no R2 <= 0; corridor
unchanged; no global/all-n claim.**

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 1. Independently verified baseline (script 01)

Input parsed from `PHASE82_BRIEF.md` and matched against a hard-coded
transcript. `K24` is canonical RREF over F7, rank **8**, pivots
**`[0,1,2,3,4,7,11,21]`**, nullspace dimension 16.

* **Hitting:** `bad = 0` over all **7^8-1 = 5,764,800** nonzero codewords by
  two independent enumerations: (a) `hit_lib` chunked coefficient scan
  (`hit_exact_sum = 39,530,064`, hit histogram concentrated on 3..15,
  min 1 / max 15), and (b) a 4+4 coefficient half-split broadcast scan.
  Histograms, per-coordinate hit counts and sums agree exactly.
  Analytic block proof also passes: `K24 = blockdiag(K21, [1,2,3])`,
  `K21` (rank 7, pivots `[0,1,2,3,4,7,11]`) is hitting 0/823,542, and every
  nonzero `t*(1,2,3)` (`t=1..6`) has a coordinate in {3,4}.
  Single-hit words: **980** (values 3:490, 4:490), per-coordinate counts
  `[22,6,24,4,116,4,4,46,48,180,44,2,202,92,6,94,2,2,48,6,22,2,2,2]`.

* **D set:** `D = K^perp cap {0,+-1}^24`, size **23,163**.
  MITM splits (12,12), (11,13), (13,11) all give the identical set/weights;
  kernel membership, 0-pm1 entries, zero row, no duplicates, negation closure,
  every coordinate nonzero, last-block coordinates nonzero in 2/3 of D rows.
  Weight histogram is recorded in `outputs/01_verify_baseline.json`
  (weights 0..24). Sorted-row SHA-256:
  `611f275c91b6545857cd81ea334e20ea5e7cb0db27a52b043ddb1e4b201318fc`.
  **Exact factorization `D24 = D21 × D6`** verified set- and weight-wise:
  `|D21| = 7721` (two MITMs), `D6 = {0, ±(1,1,-1)}`, `|D6| = 3`;
  `23163 = 7721×3`. Weight law and `Z`, `C_full` multiplicativity checked.

* **Exact metrics** (Decimal150, converged: Decimal150 vs 200 max diff
  `2.11e-146`; Decimal80 vs 150 `9.55e-76`; Decimal100 vs 150 `1.31e-95`):

  | quantity | exact Decimal150 (truncated display) | brief float check |
  |---|---|---|
  | R_phi | `1.09938847312176953251820008484937054879264618057259351325549083436736793535198965194763266199834649088...` | 1.0993884731217695 (in range) |
  | R2 | `0.68483021828534448484506662190415019896631418498289312067176975284710353845487789544009207612800227706...` | 0.6848302182853445 |
  | R_J | `0.49742007838053226086008427166222571622490679860998193580721116112956586613770166996081931002702390490...` | 0.4974200783805323 |
  | R_full | `-0.38692410805001496874412699438298836427690606895651425327315544367987208866735937525628925992788786385...` | -0.3869241080500150 |
  | HminusL | 2.3522770829636175... | 2.3522770829636175 |
  | Ea | 8.2594984699623137... | 8.2594984699623137 |
  | target | 4.8637097913066149... | 4.8637097913066149 |
  | Z | 10.509473441956600... | 10.509473441956600 |
  | C_full | 0.011369900944571849... | 0.011369900944571849 |

  All brief float pins agree with our float trie within 1e-11; exact
  comparisons use the Decimal150 values above (see JSON for full strings).
  The brief Decimal100 R_phi token agrees with our converged value to
  **97 leading decimal digits** (abs residual `6.98e-98`, last ~4 digits are
  Decimal100 rounding noise). Exact additive identity verified:
  `R_phi24 = R_phi21 + R_phi6 = 0.94689781016811920848... +
  0.15249066295365032403...` (all R_phi/R2/R_J/R_full/HminusL/Ea/target
  additive to `<1e-146`; Z, Cfull multiplicative).
  Invariants: R_phi > 0, R2 > 0, R_phi >= R2 >= R_J, R_phi > n9 .429682791149,
  R_phi <= HminusL = ln Z, R_full <= ln D - target.

## 2. Structural-search theory & guidance (script 02, 29/29 checks)

Fresh seeds: `main 820031, rowmix 820032, signflip 820033, colperm 820034,
feasible_samples 820035, single_probe 820036, order 820037`
(exact dict in JSON; numpy PCG64, never used in phases 72-81).

* **Row mixing is pure gauge.** 12/12 random `A in GL(8,7)`: `RREF(A K) == K`
  bit-for-bit. Same row space ⇒ identical codewords, hitting, D and all
  R_phi/R2/R_J/R_full. A "fresh random gauge" with re-RREF can never change a
  candidate. Only column edits / new row directions / lifts that change the
  row space can.
* **Sign flips are a true symmetry.** Random 24-column sign pattern:
  `K[:,j] -> -K[:,j]` swaps code values 3<->4; brute hitting stays
  bad0/5,764,800, `D(K') = D(K)` sign-flipped (size 23163), and all trie
  metrics are invariant. Scalar test: `lambda=-1` (v=5·K[:,j]) gives
  predicted bad 0 in all 24 columns; every `lambda in {2,3,4,5}` gives bad 0
  in **0/24** columns (breaks hitting). Only ±1 scalings survive.
* **Column permutation is an order change, not an R_phi gauge.** Random pi:
  brute hitting bad0, `D(K[:,pi]) = D[pi]`, and direct natural-order metrics
  on `D[pi]` equal `trie(D, order=pi)`; natural R_phi moved from 1.0994 to
  1.5106 for the tested pi. 12 random full permutations had min delta
  `+0.28265` above baseline (no improvement, not a global proof).
* **n24 order landscape reduces exactly to the n21 D7721 relative order.**
  `D24 = D21 × D6`; for any 24-order pi,
  `R_phi24(pi) = R_phi21(pi|21) + R_phi6(pi|6)` (same for R2/RJ/Rfull/
  Ea/target; Cfull/Z multiply). D6 is resolved at its first coordinate in
  every order, so all 6 orders of the last-3 columns tie exactly
  (`R_phi6 = 0.152490662953650324...`). 8 random block interleavings tied
  baseline to `<1.8e-15` float. **Interleavings are neutral.** Therefore
  column-order search on current n24 is exactly S21 relative-order search
  on K21 D7721 (Phase81: exhaustive/stochastic S21 found nothing below
  `.94689781016811920848...`; w3 exact subset DP proved identity global
  optimum for n6/n12/n15 factors). All 23 adjacent swaps: 0 improving,
  min delta `0.0`, max delta `+0.08323`.
* **D-trie natural-order profile.** nodes/level:
  `3,9,27,81,243,729,1053,1521,4563,7137,7527,7721,7721×9,23163×3`.
  Only levels **0..11 and 21** split groups and contribute entropy; levels
  12..20, 22, 23 have Ephi=EL=EH=0. The 21-prefix is injective after 12
  coordinates. Pivot columns are **not** inert in D (12k-18k nonzero entries
  each); their late natural positions simply add no splits. Do not assume
  pivots can be ignored when reordering; use the product decomposition.
* **Column-replacement feasibility re-derived for rank 8.**
  Replace column j by `K[:,j] + v`, `v in F7^8`. Let `E_j` = nonzero
  coefficient vectors `a` whose codeword `aK` has its unique {3,4}-hit at
  coordinate j, `cj = (aK)_j in {3,4}`. Then
  `bad(K') = #{a in E_j : a·v not in A(cj)}`, where
  `A(3) = {0,1}`, `A(4) = {0,6}` (mod 7); all other words are unaffected or
  keep a hit. The **corrected `bval = where(cj==3,1,6)` is exactly right for
  rank 8** (the earlier `3-cj` form is wrong); only the dimension grows so
  `r_j = rank(E_j) <= 8` and `|Y_j| <= 2^r_j <= 256`.
  Count of feasible `v` is `|Y_j| · 7^(8-r_j)`, where `Y_j` is enumerated
  over basis-coordinate support patterns `y_t in {0, bval_t}` and checked
  against all rows of E_j. Feasibility automatically implies rank 8 for a
  hitting parent (a rank drop needs a critical word to get new value 0,
  which is forbidden); still RREF-rank-check candidates.
  Verified by full brute hitting on sampled feasible/infeasible replacements:
  all 7 feasible samples had pred_bad=0, rank 8, brute_bad 0; 3 infeasible
  samples had brute_bad equal to predicted (4, 144, 12); 3 infeasible
  single edits matched predicted bad 22.
* **Column feasibility table** (`m_j = |E_j|`, `r_j`, feasible `v` of 7^8 =
  5,764,801, fraction):
  most constrained: cols 12 (m=202,r=7,14), 9 (180,7,28), 4 (116,7,28),
  15 (94,6,98), 13 (92,6,196), 8 (48,6,196), 7 (46,5,686), 10 (44,5,2744);
  least constrained: cols 11,16,17,21,22,23 each m=2,r=1, feasible
  1,647,086 (28.57%), then cols 3,5,6 (470,596; 8.16%), cols 1,14,19
  (235,298; 4.08%). Full per-column numbers in `outputs/02_guidance.json`.
  Wide exploration is easiest on small-m columns; large-m columns are nearly
  rigid. Hitting feasibility alone is not a benefit to R_phi.
* **Exhaustive single-entry screen:** 1152 = 8×24×6 edits; **661 feasible**
  (bad=0 predicted), 491 infeasible; predicted-bad histogram (all even, as
  expected from ±critical-word pairs) concentrated at 0/2/4/6/8/... up to
  202. Feasible counts by column:
  `{0:26,1:37,2:16,3:38,4:7,5:37,6:37,7:14,8:13,9:7,10:14,11:43,12:7,
  13:13,14:37,15:12,16:43,17:43,18:25,19:37,20:26,21:43,22:43,23:43}`.
  Exact MITM/trie on the first 80 feasible edits (scan order; capped):
  **none below baseline natural-order R_phi**. The three float-tied "best"
  edits are pure column sign flips (cols 0,1,2: j=i=0/1/2, delta=5), which
  are exact gauge; differences ~1e-15 are float summation noise. Best
  genuinely different evaluated edit: natural R_phi ~1.1073, D=27477.
  This is a small probe, not an order-optimized search; no new record.

## 3. Files

* `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` —
  from-scratch GF(7)/hitting/MITM/Decimal libraries copied from the Phase-80
  w3 independent library (no w1/w2/w5 Phase-82 code imported).
* `scripts/baseline_data_82.py` — hard-coded brief transcript & pins.
* `scripts/01_verify_baseline_82.py` → `outputs/01_verify_baseline.json`,
  `outputs/01_verify_baseline.log` (70/70 checks pass, 18.3 s).
* `scripts/02_guidance_82.py` → `outputs/02_guidance.json`,
  `outputs/02_guidance.log` (29/29 checks pass, 162.7 s; fresh seeds).
* `submission.json` — machine-readable summary.

Reproduce from this member directory:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline_82.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_guidance_82.py
```

**No overclaim:** finite n24 D23163 witness verification plus heuristic/
structural guidance and small probes only. No optimality across all rank-8
n24 codes or all n; no Θ(C7) improvement or unconditional claim; corridor
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged; EOH out
of scope.
