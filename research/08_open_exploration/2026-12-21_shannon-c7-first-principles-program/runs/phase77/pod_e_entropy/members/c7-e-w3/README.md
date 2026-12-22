# Phase 77 / Pod E / `c7-e-w3` (p77-w3) — independent w1-stateK baseline verification, coordinate-order equivalence, theory/order guidance, order search

**Write scope:** only `runs/phase77/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed; all script check suites pass. **No new best found; baseline verified exact; equivalence of the four coordinate-order presentations proved with explicit (p,s) witnesses.** Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline.** Preferred w1-stateK (7x21 RREF rows pinned in `PHASE77_BRIEF.md`) is independently verified: rank **7**, pivots **[0,1,2,3,4,5,13]**, canonical RREF, hitting **bad 0 / 823,542**, **D = 7633**, and exact Decimal-80 metrics
> `R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326477308866`,
> `R2 = 0.6098371161027770613033066887729689113298733734142456776913279612406560177503312`,
> `R_J = 0.4351618202139078870858568232845341741568965509444297694683846198634947157656662`,
> `R_full = -0.4941434901343840355913279908785786112092986367853595220338324160978515076794401`.
> The three other named RREF presentations (pivots [0..5,10], [0..5,12], [0..5,14]) are the **same D=7633 code under an explicit coordinate permutation+sign gauge** `D_alt = s (*) D_pref[:, p]`; `R_phi`/`R2`/`R_full` agree to >=79 Decimal digits, while `R_J` is order-sensitive. All metrics remain positive; no `R_phi<=0`.

## 0. Reproduction

```bash
cd runs/phase77/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh
```
- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — w3's own from-scratch GF(7)/RREF/nullspace/MITM/syndrome-DP/trie/Decimal/phi library, carried from phase76 w3 (no w1/w2/w5 evaluator imported).
- `scripts/alt_orders.py` — hard-coded preferred w1-stateK rows and the three alternative RREF presentations with provenance (scripts verify hardcoded copies equal the read-only peer files when those exist).
- `scripts/01_verify_baseline.py` -> `outputs/01_verify_baseline.json` (42 checks).
- `scripts/02_equivalence_orders.py` -> `outputs/02_equivalence_orders.json` (26 checks).
- `scripts/03_guidance.py` -> `outputs/03_guidance.json` (14 checks).
- `scripts/04_order_search.py` -> `outputs/04_order_search.json` (5 checks).
- `scripts/05_finalize.py` -> `outputs/00_summary.json`, `submission.json`, this README.

## 1. Verified baseline (own from-scratch library)

| property | value |
|---|---|
| matrix | 7x21 RREF rows parsed from `PHASE77_BRIEF.md` == hard-coded copy |
| rank / pivots | **7** / **[0,1,2,3,4,5,13]** |
| nullspace | dim 14, basis in kernel, rank 14 |
| hitting (own brute + `hit_lib` staged scan) | **bad 0 / 823,542**; hit min/max 1/14; sum 4,941,258; per-coordinate hits all `235,298` |
| single-hit (critical) words | **734**; per-coordinate `[22, 6, 24, 66, 4, 48, 6, 92, 22, 100, 48, 4, 6, 2, 2, 92, 44, 2, 4, 94, 46]` |
| projective lines | 137,257; formula matches brute, 0 bad multiples |
| D = K^perp cap {0,+-1}^21 | **7633**; kernel-exact; zero present; negation-closed; no duplicates; weights `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}` |
| D cross-checks | second MITM splits (10,11),(11,10),(9,12) equal; exact syndrome-DP weight histogram equal |

**Exact Decimal-80 metrics (Decimal-100 reproduces all 80 digits, max abs diff < 1e-70):**

| quantity | value |
|---|---|
| R_phi | `0.9594114929005699532261769820302845518244489518622456092255690806293326477308866` |
| R2 | `0.6098371161027770613033066887729689113298733734142456776913279612406560177503312` |
| R_J | `0.4351618202139078870858568232845341741568965509444297694683846198634947157656662` |
| R_full | `-0.4941434901343840355913279908785786112092986367853595220338324160978515076794401` |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807220` |
| Ea | `7.5394859840172518765722973219789553722748551852453427413943034897255732738244621` |
| target | `4.4397213626520609674507742424610699848855249197773574402287370330021884733108436` |
| Z | `7.8321922181610704917367472792121015118711990762991682449564678554771099401463728` |
| C_full | `0.019340037063971806653165655947790457015552859294920187209244336804087581814295443` |

- Float trie values (`own_lib`) are `R_phi 0.9594114929005935`, `R2 0.6098371161027831`, `R_J 0.4351618202138505`, `R_full -0.4941434901343711`; differences from brief float summaries (~1e-14..1e-13) are float summation order only. All exact comparisons use Decimal-80.
- Brief Decimal70 first token agrees through 67 significant digits; its stale tail '...629745' disagrees with the converged Decimal value beyond that, while the brief's abbreviated second tail '...6293326' equals our Decimal70 rendering `0.9594114929005699532261769820302845518244489518622456092255690806293326`. The converged Decimal-80/100 value is authoritative.
- Positivity: `R_phi > 0`, `R2 > 0`, `R_phi >= R2 >= R_J`, `R_phi <= HminusL = ln Z`, far above the n9 best `.429682791149`. `R2 .609837...` is below the original D7317 baseline `.6110491316828526`.

## 2. Equivalence to the other coordinate orders

For each alternative we independently verified RREF/rank/pivots, hitting brute (bad 0/823,542), D size 7633, Decimal-80 metrics, and found an explicit coordinate permutation `p` and sign vector `s in {+-1}^21` with **`D_alt = s (*) D_pref[:, p]` as exact 7633-row sets**. (The F7 row spaces of the RREF generators need not coincide: the cube set D spans a 13-dim subspace contained in both 14-dim kernels.)

| presentation | pivots | hitting bad | D | R_phi Decimal80 | R2 Decimal80 | R_J Decimal80 | R_full Decimal80 |
|---|---|---:|---:|---|---|---|---|
| w2_piv10 | [0, 1, 2, 3, 4, 5, 10] | 0/823542 | 7633 | `0.9594114929005699532261769820302845518244489518622456092255690806293326477308864` | `0.6098371161027770613033066887729689113298733734142456776913279612406560177503304` | `0.4352760775053525119840874708248883634907074915163703549915962456731590033370376` | `-0.4941434901343840355913279908785786112092986367853595220338324160978515076794394` |
| w3_order_new_piv12 | [0, 1, 2, 3, 4, 5, 12] | 0/823542 | 7633 | `0.9594114929005699532261769820302845518244489518622456092255690806293326477308865` | `0.6098371161027770613033066887729689113298733734142456776913279612406560177503311` | `0.4351791882639805989595456617570010167852538844265005966795146198585598663224202` | `-0.4941434901343840355913279908785786112092986367853595220338324160978515076794401` |
| w5_audited_piv14 | [0, 1, 2, 3, 4, 5, 14] | 0/823542 | 7633 | `0.9594114929005699532261769820302845518244489518622456092255690806293326477308866` | `0.6098371161027770613033066887729689113298733734142456776913279612406560177503311` | `0.4352760775053525119840874708248883634907074915163703549915962456731590033370398` | `-0.4941434901343840355913279908785786112092986367853595220338324160978515076794401` |

- `R_phi`/`R2`/`R_full` agree with pref to <1e-70 Decimal (trailing 80th digit only precision rounding). `R_J` is order-sensitive: pref `.4351618202139`, w3_order_new `.4351791882640`, w2/w5 `.4352760775054` (w2 vs w5 differ only ~1e-79).
- Mechanism (from trie levels): all four have identical node counts and `E[C]`/`E[-log C]`/`E[phi]` at levels 0..8; they differ only in where residual splits of later blocks occur. Since `R_phi = sum_level E[phi(C_level)] - target` and `R2 = sum_level E[-log C_level] - target` are sums of per-level expected values (singleton splits contribute 0), the totals stay invariant; `R_J = -sum_level log E[C_level] - target` is a sum of logs of expectations and is sensitive to the level placement. Gauge witness `(p,s)` is recorded in `outputs/02_equivalence_orders.json`.
- Equivalence is as n21 D7633 kernel cube sets (coordinate/sign gauge), not a claim of equal F7 row spaces; metrics identical except R_J.

## 3. Order landscape, neighbourhood and theory guidance

**Trie structure at preferred order:** nodes by level `[3, 9, 27, 81, 243, 729, 2187, 3897, 5157, 7283, 7469, 7633, 7633, 7633, 7633, 7633, 7633, 7633, 7633, 7633, 7633]`; first injective level **11** (all 7633 rows separated after 11 coordinates). Positions 0..10 are active; positions 11..20 split only singletons. Ephi/EL levels after 12 are zero.

| move family | moves | unique orders | improving | equal | worse | min | max | mean | best delta |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| adjacent_swaps | 20 | 20 | 0 | 10 | 10 | 0.959411492901 | 0.990207676520 | 0.963122293750 | +0.000e+00 |
| transpositions | 210 | 210 | 0 | 56 | 154 | 0.959411492901 | 1.363307967524 | 1.038100507377 | +0.000e+00 |
| insertions | 420 | 400 | 0 | 104 | 296 | 0.959411492901 | 1.371427699089 | 1.013442972211 | +0.000e+00 |
| reversals | 210 | 210 | 0 | 55 | 155 | 0.959411492901 | 1.732915265597 | 1.107118580797 | +0.000e+00 |

- **Tie structure:** the 56 equal transpositions are exactly all C(11,2)=55 pairs inside positions 10..20 plus the isolated crossing swap (8,16). Adjacent swaps tie on 10 pairs (`[10,11]..[19,20]`); insertions tie on 104, reversals on 55. There are **0 improving** moves in every exhaustive one-move family; 400 random permutations had min `1.145649996205` (none below baseline). The preferred order is a strict one-move local optimum modulo these exact ties.
- **Exact gauges:** 3 random `GL(7,7)` row operations preserve RREF/D/R_phi; all 21 single coordinate sign flips satisfy the exact kernel gauge `D' = diag(s) D` (3 direct MITM trials equal signed D and keep R_phi/R2/R_J invariant); non-sign single-column scalings `s in {2,3,4,5}`: **0 / 84 survive hitting** (bad min/max `2`/`100`, and bad count equals the single-hit count at that coordinate: True).
- **Hitting fragility:** 734 single-hit words; most critical coordinates (by single-hit count) `[9, 19, 15, 7, 3, 10, 5, 20, 16, 2]`.
- **Fixed-order Hamming-1 RREF neighbourhood:** all 882 single-entry edits `(i,j,v)`; exact critical-word predictor validated against direct brute on 8 samples; **425 hitting survivors**; for every survivor exact D via syndrome cosets (validated against own MITM on 4 samples) and float trie metrics. **Improving: 0; equal within 1e-10: 12; worse: 413.** R_phi range `[0.9594114929, 1.2890046352]`, mean 1.080030; D range `[6125, 9367]`, mean 7892.0, corr(D,R_phi)=0.4538. All 12 equal neighbours are singleton-column sign flips (exact kernel sign gauge, flagged True). Best **nontrivial** R_phi neighbour: edit `(i=0,j=8,v=5)`, D=7633, R_phi 0.959664940284 (nontrivial range `[0.9596649403, 1.2890046352]`, mean 1.083535). Best R2 neighbour: edit [1, 13, 6], D=7491, R2 0.5412019559 (R_phi 1.0517110772). Best R_full: edit [5, 10, 4], D=8527, R_full -0.7169671254. Caveat: fixed-order single-entry RREF edits only; gauge/representation dependent.

## 4. Order search from the preferred order

- Exhaustive **330** 3-cycles inside positions 0..10: best delta `+0.000700766`, **0 improving** (46.1s).
- **6 seeded prefix-aware SA chains x 400 evaluations**; chain best R_phi: `0.9594114929, 0.9709093411, 0.9616208991, 0.9594114929, 0.9601123499, 0.9614525607`.
- Unique orders evaluated: **2609**; overall best `0.959411492900569953226176982030284551824448951862245609`; **new_best_found = False**. The best remains the preferred baseline order; no order below the Decimal baseline was found.
- Order search is heuristic (fixed seeds/budgets) plus the exhaustive 330 3-cycles; it is not a global optimum proof over S_21.

## 5. Honest limits / no overclaim

- This member claims **no new best**, **no new generator or D**, **no R_phi<=0**, and **no negative R2**. R_phi `0.95941149290056995...` and R2 `0.60983711610277706...` remain strictly positive and far above n9 `.429682791149`.
- The order landscape is exact only for the listed exhaustive move sets and 400 random permutations; the Hamming-1 neighbourhood is fixed-order single-entry RREF only; gauge checks cover random GL(7,7) samples, all single sign flips, and all 84 non-sign single-column scalings.
- Float summaries differ from the brief at ~1e-14..1e-13 due to summation order; exact comparisons use converged Decimal-80/100. The brief's first Decimal70 tail appears stale beyond ~65 digits; the abbreviated '...6293326' tail agrees with the converged value.
- Finite n21 witness verification and guidance only; no all-n proof, no Theta bound changed, EOH out of scope.
