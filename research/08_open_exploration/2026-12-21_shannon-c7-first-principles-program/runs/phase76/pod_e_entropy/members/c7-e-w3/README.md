# Phase 76 / Pod E / `c7-e-w3` — n21 D7633 verification, theory/order/neighborhood guidance, prefix-focused order search (NEW BEST ORDER found)

**Scope:** write only under `runs/phase76/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Role:** independent baseline verification, symmetry/order/neighborhood guidance, order search if useful.
**Result: all 96 checks pass** (`01`: 50, `02`: 29, `03`: 12, `05`: 2, `06`: 3). **Baseline verified exact; NEW BEST ORDER found for the same D=7633 code; no new generator/D.**
Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline.** The Phase-76 brief matrix is independently verified directly from its full 7×21 rows:
> canonical RREF, **rank 7**, **pivots `[0,1,2,3,4,5,13]`**, nullspace dim 14,
> **hitting bad 0 / 823,542**, **D = 7633**, and exact converged Decimal-80/100 metrics
> **`R_phi = 0.9606797317418040396411121408238187008414296847184380401800204474696411078558741`**,
> `R2 = 0.6198393001165309146252258950263103994918347046065920806508915757226134002081244`,
> `R_J = 0.4362342545410102873146360035487770057942977436776540639812907670977472098924289`,
> `R_full = -0.4941434901343840355913279908785786112092986367853595220338324160978515076794401`.
>
> **NEW BEST ORDER (same D=7633 code, coordinate permutation only).** Prefix-aware SA (03) found
> `order_new = [0,1,2,3,4,5,19,8,17,9,15,11,14,6,10,16,13,12,18,7,20]` with
> **`R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326477308866`** (Decimal80),
> delta **-0.0012682388412340864** vs the current record; **`R2 = 0.6098371161027770613033066887729689113298733734142456776913279612406560177503310`**
> (also improves, below the D7633 record `.6198393` and below the original-order D7317 `.6110491`),
> **`R_J = 0.4351791882639805989595456617570010167852538844265005966795146198585598663224204`**,
> `R_full = -0.4941434901343840…` unchanged (order-invariant). `K[:, order_new]` RREF has pivots `[0,1,2,3,4,5,12]`,
> rank 7, hitting bad 0/823,542, D=7633 set-equal to `D_baseline[:, order_new]`. R_phi still positive (no R_phi≤0).

## 0. Reproduction

```bash
cd runs/phase76/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh
```

- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — w3's own from-scratch GF(7)/RREF/nullspace/MITM/syndrome-DP/trie/Decimal/phi library, carried from this member's own Phase-74 directory; **no w1/w2/w5 evaluator imported**.
- `scripts/baseline76.py` — brief-pinned D7633 rows and brief values.
- `scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json` (**50 checks**): rank/RREF/pivots, hitting, D MITM/DP, Decimal80/100 metrics, brief comparison.
- `scripts/02_guidance.py` → `outputs/02_guidance.json` (**29 checks**): symmetries, fragility/trie structure, exhaustive order landscape, Hamming-1 neighborhood.
- `scripts/03_order_search.py` → `outputs/03_order_search.json` (**12 checks**): 330 prefix 3-cycles, 630 wide one-move pass, 6×500 SA chains → **new best order**, full exact verification.
- `scripts/05_refine_order.py` → `outputs/05_refine_order.json` (**2 checks**): 4×450 second-stage chains from new best; **no further improvement**.
- `scripts/06_new_order_guidance.py` → `outputs/06_new_order_guidance.json` (**3 checks**): trie/landscape at new best order (strict one-move local optimum).
- `scripts/04_build_submission.py` → `outputs/00_summary.json`, `submission.json`.
- `scripts/run_all.sh` runs 01–06. (Timings in outputs; run on a loaded shared machine.)

## 1. Brief-pinned baseline — parsed from `PHASE76_BRIEF.md` lines 5–8 and verified independently

| property | value |
|---|---|
| matrix | 7×21, canonical RREF (entries in F7), equals hard-coded brief copy |
| rank / pivots | **7** / **[0,1,2,3,4,5,13]** |
| nullspace | dim 14, rank 14, basis in kernel |
| hitting brute (all nonzero codewords, two implementations) | **bad 0 / 823,542**; hit min/max 1/14; sum 4,941,258 |
| per-coordinate hits | all 21 equal `2*7^6 = 235,298` |
| hit histogram | `{1:734, 2:9450, 3:43548, 4:107198, 5:169080, 6:184864, 7:151582, 8:93248, 9:43512, 10:15518, 11:4032, 12:684, 13:90, 14:2}` |
| single-hit / critical words | **734**; by coordinate `[22,6,24,66,4,48,4,4,92,100,48,46,22,2,2,6,92,44,2,6,94]` |
| codeword min weight | 3 |
| **D = K^⊥ ∩ {0,±1}^21** | **7633**; kernel-exact, zero present, negation-closed, no duplicates |
| D weight histogram | `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}` |
| D cross-checks | own MITM == second MITM at splits (10,11),(11,10),(9,12); exact syndrome-DP weight histogram matches (size 7633) |
| hitting projective check | 137,257 lines; per-line formula matches brute; 0 bad multiples |

**Exact Decimal-80/100 metrics (100-digit-context run; Decimal-80 vs Decimal-100 max abs diff `1.82e-76`):**

| quantity | value (80 significant digits) |
|---|---|
| R_phi | `0.9606797317418040396411121408238187008414296847184380401800204474696411078558741` |
| R2 | `0.6198393001165309146252258950263103994918347046065920806508915757226134002081244` |
| R_J | `0.4362342545410102873146360035487770057942977436776540639812907670977472098924289` |
| R_full | `-0.4941434901343840355913279908785786112092986367853595220338324160978515076794401` |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807218` |
| Ea | `7.5394859840172518765722973219789553722748551852453427413943034897255732738244621` |
| target | `4.4397213626520609674507742424610699848855249197773574402287370330021884733108436` |
| Z | `7.8321922181610704917367472792121015118711990762991682449564678554771099401463729` |
| C_full | `0.019340037063971806653165655947790457015552859294920187209244336804087581814295443` |

- Float trie: `R_phi=0.9606797317418287`, `R2=0.6198393001165377`, `R_J=0.43623425454096854`, `R_full=-0.49414349013437064`; Ea/target/C_full/Z/Rfull agree with brief printed floats within ~1e-13 or better.
- **Float summary note:** the brief prints float `.9606797317418057` and the task seeks below float `.9606797317418048`; these are two float summaries of the same Decimal70 `...80403964...` (our trie float differs from the brief float by ~2.3e-14 due to float accumulation). Exact search comparisons must use the Decimal70/Decimal80 baseline `0.960679731741804039641112140823818700841429684718438040180020447470052`; our float screen used the converged Decimal baseline.
- `R_phi > 0`, `R2 > 0`, `R_phi >= R2 >= R_J`, `R_phi <= HminusL = ln Z`, all metrics `>= -target`, `R_full <= ln|D|-target`, `R_phi <= 21 ln7 - target`, `R_phi > n9 0.429682791149`.

**Precision comparison with brief and Phase-74 audits.** Computed converged Decimal-80 agrees with the brief's Decimal70 `R_phi` and w5's Decimal70 `R_phi` through the first **65 significant digits** (integer digit + 64 decimals; brief/w5 differ only in trailing 4 decimals at ~1e-66, a precision-level artifact like Phase-74 w3 noted). w5 Decimal70 `R2/R_J/R_full` agree through 66/69/67 significant digits respectively. The w2 70-decimal `R_phi` string is an **exact prefix** of our converged Decimal-80 value. Our converged Decimal-80/100 values above are authoritative; Decimal-100 reproduces all 80 digits shown.

- Versus Phase-74 ordered baseline D7317: not a gauge relation (different D and K); the brief records D7633 beats ordered D7317 by `.007025307890343`; baseline R2 `.61983930011653...` is worse than the original-order D7317 baseline `.61104913168285...` by `+.00879016843368` (not Pareto all). The **new order_new** fixes this: its R2 `.609837116102777...` is below both.

## 2. Theory guidance (at brief-pinned identity order)

**Exact gauges (no new D, no R_phi change):**
- Row operations `GL(7,7)` (3 random trials): RREF, D set and R_phi unchanged.
- Coordinate sign flips: all 21 single flips invariant; 6 direct-MITM single/multi-sign trials satisfy `D' = diag(s)D`, R_phi invariant.
- Non-sign single-column scalings `s∈{2,3,4,5}` over all 21 columns: **0 / 84 survive hitting** (bad range 2..100; bad equals the single-hit count at that coordinate).
- Coordinate permutations preserve rank/hitting/|D| but **not** R_phi: swapping baseline positions 0,1 gives R_phi `0.9914759153616881` (`+0.030796`), same D=7633.

**Hitting fragility.** 734 single-hit words (plus 9450 two-hit words). Most critical coordinates: `9 (100), 20 (94), 8 (92), 16 (92), 3 (66), 5 (48), 10 (48), 11 (46), 17 (44), 2 (24)`. This underpins the exact hitting predictor for single-entry RREF edits.

**Trie / prefix structure (baseline identity order `[0,1,...,20]`).**
- Nodes by level 1..21: `[3,9,27,81,243,729,2187,3159,5229,6615,7633,7633,...]`; first injective level **11**.
- After the first **10** coordinates (positions 0..9): **5629 singletons + 954 pairs + 32 triples** (986 multi-row groups).
- Coordinate **10 splits all 986 multi-row groups** (level 11 injective, 7633 singletons). Coordinates 11..20 split only subsets of the multi-row groups: `{11:636, 12:952, 13:74, 14:74, 15:74, 16:74, 17:952, 18:74, 19:74, 20:636}`.
- Hence any permutation of the last 10 positions (11..20) leaves the first 11 trie levels unchanged and is an **exact tie** for R_phi/R2/R_J/R_full (10! plateau); position 10 is a strict completing slot at the fixed first-10 prefix. R_phi depends on the ordered first-11 prefix (positions 0..10); moves confined to positions ≥11 only waste evaluations on ties.

## 3. Order landscape around identity order (float trie, exact Dec-60 spot checks)

| move family | moves | unique orders | improving | equal (1e-12) | worse | min | max | mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| adjacent swaps | 20 | 20 | **0** | 9 | 11 | 0.96067973 | 0.99147592 | 0.9634409 |
| all transpositions | 210 | 210 | **0** | 45 | 165 | 0.96067973 | 1.36382051 | 1.0389680 |
| all single-element insertions | 420 | 400 | **0** | 90 | 330 | 0.96067973 | 1.37961939 | 1.0113059 |
| all reversals | 210 | 210 | **0** | 45 | 165 | 0.96067973 | 1.73626369 | 1.1114861 |
| random permutations | 400 | — | **0** below | — | — | 1.07011247 | 1.74138751 | 1.4454702 |

- Equal moves are **exactly** the swaps/moves wholly inside positions 11..20 (45 transpositions = C(10,2), 9 adjacent swaps, 90 directed insertions, 45 interval reversals). No cross-boundary move ties. This is the 10! plateau predicted by the trie structure.
- Decimal-60 spot checks: swapping positions 11,12 or 19,20 gives delta exactly `0e-59`; adjacent swap positions 10,11 gives R_phi `0.96095663802644718716700983474150006759095881065239126274335` (`+0.000276906284643...`).
- **Conclusion:** baseline identity order is a strict one-move local optimum for transpositions/insertions/reversals **modulo the exact 10! plateau**; no one-move order improves R_phi. This is only a local statement — multi-move SA escaped it (Section 5).

## 4. Hamming-1 single-entry RREF neighborhood at fixed order (baseline identity order)

882 candidates `(i,j,v)`, `v ≠ K[i,j]`; all 882 preserve rank 7. Hitting predictor validated by direct scan on 4 survivors + 4 non-survivors; **425 hitting survivors**. For every survivor, D was assembled exactly from syndrome cosets and validated set-for-set against direct own MITM on 8 samples.

- **Improving R_phi: 0**; equal within 1e-10: **12**, all 12 sign-gauge equivalents; non-gauge equal: 0. So baseline is a strict single-entry RREF local optimum for R_phi at fixed order.
- R_phi range `[0.960679731741827, 1.2887947946611922]`, mean `1.0807853732927362`, median `1.0706094242820736`. D range `[6125, 9367]`, mean `7892.0071`; `corr(D,R_phi)=+0.4384`.
- Best nontrivial neighbor: `(i=0,j=12,v=5)`, D=7633, float R_phi `0.9609930033974301` → Decimal-80 `0.9609930033974075596323457766518157218057030297669772804108304476941306456348719` (`+0.000313271655604` vs baseline). This **exactly reproduces the Phase-74 w2 order-improved intermediate Rphi `.9609930033974079`** (R2 `.6198498927507652`, R_J `.43624307609654167`, R_full `-.4941458586608407`), the predecessor from which the `.9606797` record was obtained by edit `(3,5,+3)`.
- Best R2 neighbor `(4,14,5)`: D=6185, R2 `0.4430621393`, R_phi `1.0364667582`. Best R_full neighbor `(5,10,3)`: D=8527, R_full `-0.7169671254`, R_phi `1.1597417063`. **Do not screen on R_phi alone or on one metric alone.**

**Caveat:** this neighborhood is fixed-order, single-entry RREF edits; it is representation/gauge dependent and does not cover multi-entry edits, column shears, sign flips (gauge), lifts, crossover, restarts, or order changes.

## 5. Prefix-focused order search and NEW BEST ORDER (`03`, `05`, `06`)

**`03_order_search.py`** (from baseline identity order; guidance prefix positions 0..10 active, 11..20 exact plateau):
- All **330** 3-cycles inside the first 11 positions (0..10): no improvement; best delta `+0.000700766`.
- One full **630-move** wide one-move pass (transpositions + insertions): no improvement (best delta 0).
- **6 seeded simulated-annealing chains × 500 evaluations** with prefix-aware moves, from baseline, 2 random starts, 3 near-baseline prefix perturbations. Chain best R_phi:
  `[0.9606797317418287, 0.9939942667049202, 0.9662733417243778, 0.9616186538995937, 0.9594114929005944, 0.9599705078618719]`.
- **Chain 4 found `order_new = [0,1,2,3,4,5,19,8,17,9,15,11,14,6,10,16,13,12,18,7,20]`, improvement -0.001268238841234 vs baseline.** Verified by 03: rank 7, RREF pivots `[0,1,2,3,4,5,12]`, exhaustive hitting bad 0 / 823,542, D size 7633 via own MITM, `D_new` set-equal to `D_baseline[:, order_new]`, Decimal80 consistency, below-baseline Decimal check, positivity. Searched **3771 unique orders** in 03.

**Exact Decimal-80 at `order_new`** (`outputs/03_order_search.json` candidate):
- `R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326477308866`
- `R2 = 0.6098371161027770613033066887729689113298733734142456776913279612406560177503310`
- `R_J = 0.4351791882639805989595456617570010167852538844265005966795146198585598663224204`
- `R_full = -0.4941434901343840355913279908785786112092986367853595220338324160978515076794401` (unchanged, order-invariant)
- `delta_R_phi_vs_baseline = -0.001268238841234086414935158793534149016981` (Decimal80 exact delta).

**`05_refine_order.py`**: second-stage prefix-aware SA from `order_new` (active prefix positions 0..12; 4 chains × 450 evaluations from order_new and 3 prefix perturbations; 1800 evals): **no further improvement** (`improved: false`; chain bests `[0.9594114929005944, 0.9644201700836854, 0.9705529743192791, 0.960956638026472]`).

**`06_new_order_guidance.py`**: at `order_new` the trie nodes by level are `[3,9,27,81,243,729,2187,3897,5157,7283,7573,7573,7633,7633,...]` (first injective level **13**; Ephi levels `[0.6836994581,0.6322179805,0.6594436121,0.6666685609,0.6326329284,0.6615737155,0.5969970576,0.3831931917,0.2227113163,0.2285002763,0.0228467230,0,0.0086480351,0,...]`). Full 630-move one-move landscape: **0 improving, 170 equal (56 transpositions + 114 insertions), 460 worse**; range `[0.9594114929, 1.3714276991]`, mean `1.0207800778`. Equal transpositions include swap `(8,17)` plus all C(11,2)=55 swaps inside positions 10..20; the tie set is less rectangular than the baseline 10! plateau. So `order_new` is a strict one-move local optimum too.

**Population-level note:** `order_new` is the SAME D=7633 code as the brief baseline under a coordinate permutation; only the order statistic R_phi/R2/R_J changes (R_full/HminusL/Ea/target/Z/C_full unchanged). It is an R_phi + R2 + R_J improvement (R_full equal) over the D7633 record, and R2 is even below the original-order D7317 baseline. Still positive R_phi, still far above n9; no R_phi≤0.

## 6. Honest limits / no overclaim

- w3 independently verified the ordered D7633 baseline and found a **better coordinate order for the same D=7633 code**; w3 claims **no new generator, no new D, no R_phi ≤ 0**.
- Order landscape is exact for the listed exhaustive one-move sets and 400 random permutations; it is not a global optimum proof over `S_21`. SA found order_new; 05's refinement did not improve further, but both are heuristic (fixed seeds, fixed budgets).
- The 10! plateau is specific to the baseline first-10 prefix `[0..9]` with strict completing position 10; other prefixes differ.
- Hamming-1 results are fixed-order, gauge-dependent, and do not rule out multi-entry/shear/lift/crossover/restart improvements.
- Float summaries `.9606797317418048` (task) / `.9606797317418057` (brief) and our float trie `.9606797317418287` are ~1e-14–1e-15 float-level variants of Decimal70 `...80403964...`; all exact comparisons are against converged Decimal80/100.
- Brief Decimal70 trailing digits differ at ~1e-66 from converged values (rounding/precision artifact); witness itself matches.
- R_phi remains positive (~0.95941 at best), far above n9 (~0.429683); finite n21 witness only, no all-n proof, no Theta bound changed, EOH out of scope.
