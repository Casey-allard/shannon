# Phase 71 / Pod E / `c7-e-w3` — n18 D2069 baseline verification, neighborhood / order / theory guidance

**Scope:** write only under `runs/phase71/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Role:** baseline/theory verification and guidance only. **w3 claims no new record**; w1/w2 construct
and validate candidates, w5 owns the PTC audit. **All 105 checks pass** (`01`: 79, `02`: 26).
Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; EOH out of scope.

## 0. Reproduction

```bash
cd runs/phase71/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh          # 01 (~6-18 s) + 02 (~2 min under load) + 03 build
```

- `scripts/own_lib.py` — this member's from-scratch library (own GF(7) RREF/rank/nullspace,
  brute hitting + projective-line check, MITM/DP D, float trie, Decimal-80/100 trie, phi(C));
  copied from this member's own Phase-67/70 directory; **no w1/w2/w5 evaluator imported**.
- `scripts/factors.py` — pinned baseline rows and PHASE71_BRIEF floats / old n18 D1689 rows.
- `scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json` (79 checks, ~6 s).
- `scripts/02_guidance.py` → `outputs/02_guidance.json` (26 checks, ~2 min): symmetries,
  order landscape, hitting fragility, exact single-entry RREF neighborhood.
- `scripts/03_build_submission.py` → `submission.json`, `outputs/00_summary.json`.
- `outputs/02_guidance.log` — console log of the guidance run.

## 1. n18 D2069 baseline — independently verified from the PHASE71_BRIEF rows

Rows were parsed from the brief itself and equal the hard-coded pinned rows. RREF is canonical,
**rank 6, pivots `[0,1,2,3,5,9]`**, nullspace dim 12. **Hitting: bad = 0 over all
7^6−1 = 117,648 nonzero codewords** (hit min 1, max 12, mean 5.1429; exact per-word hit histogram
below); independent projective-line reformulation over all 19,608 lines agrees with brute per line.
**D = 2069**: MITM with splits (9,9),(8,10),(10,8),(7,11),(11,7) all give the same set
(2069 rows, kernel-exact, no duplicates, negation closed, contains 0); syndrome-DP weight histogram
equals MITM exactly. Weight histogram:
`{0:1, 3:2, 4:4, 5:12, 6:16, 7:38, 8:68, 9:100, 10:152, 11:184, 12:274, 13:412, 14:414, 15:262, 16:104, 17:24, 18:2}`.
Hit histogram (`hits -> #codewords`): `{1:476, 2:3962, 3:13258, 4:24160, 5:28850, 6:24000, 7:14374,
8:6276, 9:1838, 10:382, 11:64, 12:8}`.

**Decimal-80 (authoritative) and float:**

| quantity | Decimal-80 | own float trie |
|---|---:|---:|
| **R_phi** | `0.8201487036600281658577678895733808781464077347795470474464486095301803406474230` | 0.8201487036600259 |
| **R2** | `0.5210083565049718908170959909127253934732248673921982131958940174144290046432103` | 0.5210083565049679 |
| R_J | `0.3715502260715762586074693295789949781620130072433672130145734123497424275573480` | 0.3715502260715553 |
| R_full | `-0.3661345472349447708653917609451927724585762105402073385544156333572372051186066` | -0.36613454723494465 |
| H−L | `1.7642078122227131463978853162283459270008288172649246442946670826745050388406354` | 1.7642078122227112 |
| E_a | `6.3598434241945146525633419349843833646946533231959572662400618651007798825736363` | 6.359843424194523 |
| target | `3.7450739710074657588648225107506423105043772601341880503397905296638065754709527` | 3.7450739710074696 |
| Z | `5.8369465683527393646256860332998231192781845732712857282308320985744078024533549` | 5.836946568352741 |
| C_full | `0.034083583811130305802495881495572896094354735412475807791047727290238115105520264` | 0.03408358381113017 |

- **Brief agreement.** Brief floats match our Decimal-80 values to ≤`3.44e-15` (and our float
  trie to ≤`2.44e-14`, normal float noise). Brief `R_phi` Decimal70 agrees through
  `...446448609530`; its final ~3 digits differ by `8.97e-68` (70-digit rounding). Our Decimal-80
  vs Decimal-100 differs by `1.05e-79` (converged). Exact output also cross-checks this member's
  Phase-70 run: all 9 metrics identical to `0` (80-digit strings).
- **Proven bounds (all hold):** `R_phi ≥ R2 ≥ R_J` (margins .299140 / .149458),
  `R_phi ≤ H−L = ln Z` (.944059), `R_phi,R2,R_J,R_full ≥ −target`,
  `R_full ≤ ln|D|−target`, `R_phi ≤ 18 ln7 − target`, `R_phi > 0` above n9 `.429682791149`
  by `.3904659`. `H−L = ln Z`.
- **Tradeoff vs old n18 D1689 re-verified, not Pareto all:** new−old D1689
  `ΔR_phi = −0.0198269153446` (better), `ΔR_full = −0.172410783266` (better),
  `ΔR_J = −0.017664826592` (better), **`ΔR2 = +0.014721697353` (regresses)**.
  Old D1689 (rank 6, bad 0, D 1689) recomputed at `R_phi = 0.8399756190046341` float.
  D2069 and D1689 weight histograms differ yet Z is exactly equal (histogram-difference
  polynomial reduces to 0 mod `u^3−2u^2−u+1`).

## 2. Theory / neighborhood / order guidance (all exact, own library)

### 2.1 Exact symmetries & gauge (what search should NOT waste moves on)

- **Row operations** `GL(6,7)`: 3 random 6×6 elementary-row sequences; rowspace, rank6, hitting,
  D set and all metrics are exactly invariant (max metric diff < 1e-12).
- **Column sign flips (±1 only):** all 18 single-coordinate sign flips and 5 random multi-coordinate
  sign patterns map `D -> D` with `d_j -> -d_j` at flipped coordinates; D size/weights, all
  conditional collisions and `R_phi/R2/RJ/Rfull` unchanged (<1e-12), hitting bad 0. The hitting
  set `{3,4}={±3}` is invariant. Sign flips are an **exact gauge symmetry**.
- **Other column scalings break hitting at baseline:** all 72 single-column scalings by
  s ∈ {2,3,4,5} produce bad > 0 (`min_bad` 2, survivors 0/72). Do not spend moves on them without
  a hitting repair.

### 2.2 Coordinate-order landscape (natural order is already a strong local optimum)

Column permutation of K preserves rank6 and hitting (coordinates are permuted), but changes the
sequential R_phi; equivalently evaluate `R_phi(D[:, order])`. Evaluated **238 orders**:

| order | R_phi (float) | Δ vs natural |
|---|---:|---:|
| **natural [0..17]** | **0.8201487036600259** | 0 |
| reversed | 1.276844309168 | +0.456696 |
| 18 cyclic rotations | best = natural; worst shift 11 = 1.353134238070 | +0.532986 |
| 17 adjacent swaps | best = natural/swap(9,10) equal; worst swap(0,1) = 0.85094488728 | +0.030796 |
| 200 seeded random perms | min 0.891391455363, mean 1.219162874977, max 1.474579861426 | min +0.071243 |
| greedy-forward order | 0.998873771782 | +0.178725 |

**0 / 238 orders beat the natural order.** Order is not a free symmetry for R_phi, so w2 should
treat order SA as a polish on new bases; large gains on D2069 from ordering alone are unlikely
(consistent with Phase-69 w2's 26,498 order evals not improving the natural order).

### 2.3 Hitting fragility (476 single-hit words are the bottleneck)

`bad = 0 / 117648`, but **476 nonzero codewords have exactly ONE coordinate in `{3,4}`**
(3962 have two; 86% have ≥4). These 476 words are hitting-critical: any edit moving a unique hit
out of `{3,4}` without creating another hit breaks hitting. Single-hit words by their unique hit
coordinate: `{0:22, 1:6, 2:4, 3:48, 4:4, 5:24, 6:4, 7:92, 8:48, 9:2, 10:94, 11:2, 12:6, 13:6, 14:22,
15:2, 16:44, 17:46}` (concentrated on coordinates 7, 10, 3, 8, 17, 16, 5, 0, 14). Total hits per
coordinate are uniform = 33,614 by linearity. Repair moves should check/restore these
single-hit words first.

### 2.4 Exact single-entry RREF-edit neighborhood (648 edits)

Every `(i,j,new value)` differing from `K_ij` (648 candidates), rank/hitting exact, D/metrics for
hitting survivors:

- **648 / 648 keep rank 6**; only **312 / 648 keep hitting** (205 edits in free columns, 107 in
  pivot columns). Hitting is the binding constraint.
- Among the 312 hitting neighbors: **15 are exact sign-gauge copies of D2069** (the same code up
  to coordinate sign flips; R_phi/R2/RJ/Rfull identical to 80 digits; sign vectors recorded in
  `outputs/02_guidance.json`). Excluding those gauge moves, **297 nontrivial hitting neighbors**
  and **none improves the baseline**.
- **Baseline is a strict single-entry RREF local optimum** for R_phi at natural order (even in
  float; top-3 neighbors re-checked at Decimal-80).
  - Best hitting neighbor overall is a gauge copy (equal to baseline).
  - Best **nontrivial** neighbor: `(i=4, j=9, v=5)` → D 2069, `R_phi 0.826276095287`,
    `R2 0.530369066774`, `R_J 0.385126932`, `R_full −0.413839882` (+0.0061274 on R_phi).
    Tied metrics for edits `(4,11,2)` and `(4,15,2)`.
  - Nontrivial R_phi range: **0.826276 … 1.149320** (median 0.899588).
  - Best neighbor by R2 is 0.364969 (edits `(2,9,2),(2,11,0),(2,15,5)`, D 1681, R_phi 0.896984);
    best R_full is −0.547506 (edit `(5,2,1)`, D 2523, R_phi 0.937344) — lower R2/Rfull trades
    R_phi much worse, so do not optimize residuals alone.
- **D is not monotone in R_phi**: among 312 hitting neighbors D ranges **1661 … 2523**, mean 2115.17,
  Pearson corr(D, R_phi) = **+0.3466** only; 42 neighbors have D = 2069 with worse R_phi. Do not
  screen candidates by |D| alone (D2069 > D1689 yet R_phi much lower).
- Topology: from the baseline only multi-entry edits, row replacement/adds, column shears (with
  repair), crossover/lifts or restarts can escape the single-entry local optimum.

### 2.5 Trie-level structure (where R_phi/R2 come from)

Natural-order trie node counts: `[3, 9, 27, 81, 243, 729, 1053, 1743, 2069, 2069, ... , 2069]`.
**After the first 9 coordinates all 2069 D rows are pairwise distinct** (level-8 nodes = 2069), so conditional collision `C=1` and **`Eφ=EL=EH=0` for levels 9..17**:
`Ephi_levels = [0.683699, 0.632218, 0.633880, 0.653709, 0.594724, 0.670657, 0.148378, 0.371071,
0.176886, 0, …, 0]` (sum 4.565222674667 = R_phi + target);
`EL_levels = [0.674487, 0.583582, 0.583779, 0.618549, 0.522506, 0.623480, 0.139413, 0.355245,
0.165043, 0, …, 0]` (sum 4.266082327512 = R2 + target);
`EC = [0.509418, 0.559179, 0.558000, 0.538864, 0.601472, 0.540486, 0.898046, 0.740663, 0.880067,
1, …, 1]`. R_phi/R2 are sums over the first 9 coordinates only; target (3.745074) still uses the
full weight mean. Reordering can change which prefix is injective.

## 3. Concrete guidance for w1/w2

1. Do not search row operations or ±1 column sign flips (free gauge); do not apply non-±1 column
   scalings without a hitting repair (all 72 single-column ones break hitting at baseline).
2. Natural order of D2069 is a strict adjacent-swap/cyclic/random-sample local optimum (0/238 better);
   spend compute on D/rowspace moves (multi-entry RREF edits, row replacement/adds, shears+crossover,
   lifts, restarts) and only order-polish newly found bases.
3. Hitting repair should target the 476 single-hit words (coordinates 7/10/3/8/17/16/5/0/14 most
   critical). Most single-entry edits break hitting; hitting-preserving single-entry moves are
   already a plateau at best .826276, so improvements require ≥2-entry/row-level/structural moves.
4. Rank is never the bottleneck for single-entry RREF edits (648/648 rank6); hitting is.
5. Do not rank by |D| alone: D–R_phi correlation weak (+0.35); D can be larger/smaller with worse
   R_phi. Use exact Decimal-80 R_phi/R2 for final candidates.
6. R_phi still positive everywhere; **no R_phi ≤ 0**, no global/all-n proof, no improved Θ(C7)
   bound claimed.

## 4. Honest limits / no overclaim

- w3 verified the baseline and produced exact bounded neighborhood/order/symmetry/level theory;
  w1/w2 own candidate construction and deep search, w5 owns the PTC audit.
- The single-entry scan is a strict Hamming-1 RREF neighborhood at fixed natural order and fixed
  hitting target `{3,4}`; it does not rule out multi-entry, row-replacement, column-shear, lift,
  crossover, or order-relabel improvements.
- Float trie values are ~1e-14 noisy; all authoritative numbers are Decimal-80. Brief floats are
  roundings (≤3.5e-15 from our Decimal-80; brief Decimal70 differs from exact only at digit ~68).
- Finite witnesses only. Certified corridor unchanged:
  `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`; no unconditional Θ claim; EOH out of scope.
