# c7-e-w1 (p90-w1) — Phase 90: K_ORDER baseline verified, deep fresh full-budget search, all local/two-col/constructive probes, and NEW order-optimized exact-tie RREFs — NO strictly lower n9 found

**Status: NO candidate strictly below `.4189652872167109784`; NO `R_phi <= 0`; best remains
`K_ORDER` exact tie value. Baseline independently verified PASS. NEW structural finding: exact
order-DP scan over the Phase-89 inventory and Phase-90 archives shows the exact-tie plateau has
at least **345 distinct RREFs** (49 previously known identity-order ties + **296 new RREFs**
reaching the same exact value only after optimal coordinate ordering), 0 strictly lower.
No n9 improvement -> n30/n48/n51 records UNCHANGED. Corridor unchanged; EOH out of scope.**

## 1. Baseline verification (`outputs/01_baseline.json`, `06_validate_baseline.json`, all PASS)

`K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]` (D47) is canonical
RREF, rank 3, pivots `[0,2,4]`, hitting **bad 0/342** by mask + brute + own9, signed kernel
`build_D_rref` set-equal to direct 3^9 scan, **D=47**, weight hist
`{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`. Fast9 float `R_phi = 0.4189652872167111`, independent
`own9_eval` `0.41896528721671134` (agree <1e-11). Converged Decimal200 (below prints first 180
digits identical to the brief; `01_baseline.json` has the full 200-digit tail):

- `R_phi = 0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720...`
- `R2 = 0.142756565792351010563480208229452186371470107371155175553098363473258025839189471211336794765867167157510562805809667441734163672150491761232161190034625067263540249199930798506199... > 0`
- `R_J = 0.087209453713094078247523074262141225693021026016349813633499703565543608031975857543079780378336056129867669007927145162850278710742710034171662882924359700426917832925706016153851... > 0`
- `R_full = -0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362266011628682038235376998376755505`
- `HminusL = 0.8821039061113567` (float, matches brief `.882103906111356573...` to 1e-14).

Exact all-9! order DP (`02c_order_dp_KORDER.json`, Decimal prec80): identity order globally
optimal, delta 0, **120 optimal orders**, optimal order `[0,1,2,3,4,5,6,7,8]`; 4.77 s.
`06_validate_candidate90.py --tag baseline`: all checks PASS, 6.82 s. Adapted Phase-89 w1
scripts (`fast9.py`, `n9_lib90.py`, `order_util90.py`, `own9_eval.py`) are self-contained here.

## 2. Eight full-budget deep fresh workers (fresh seeds 907101–907707, 907808; all COMPLETE)

Every worker ran the full requested wall-clock budget (**430 s**, `complete=true`), no cutoff:
7 modes from Phase-89 w1 (gauge_sa, wide_ils, beam_evo, col_sa, polish_ils, order_ils, col_sa)
plus a NEW `deep_mix` mode adding two-entry/triple-entry/gauge+two-entry/col-two-random moves
and constructive 3/4-column replacements inside SA/ILS, with fresh restarts (`--fresh-prob` on
wB/wD/wE/wH). Files: `outputs/03_w*.json` (complete final states), logs `outputs/03_w*.log`.

| tag | mode | seed | budget s | elapsed s | proposals | exact evals | hit_fail | cache_hit | chains | accepted | best R_phi | best D |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| wA_gs | gauge_sa | 907101 | 430 | 430.72 | 163,142 | 132,617 | 16,294 | 14,231 | 52 | 2,160 | 0.4189652872167111 | 47 |
| wB_wi | wide_ils | 907202 | 430 | 430.72 | 172,604 | 142,809 | 11,932 | 17,863 | 50 | 2,134 | 0.4189652872167111 | 47 |
| wC_be | beam_evo | 907303 | 430 | 430.63 | 172,482 | 145,214 | 12,795 | 14,473 | 50 | 2,053 | 0.4189652872167111 | 47 |
| wD_cs | col_sa | 907404 | 430 | 430.42 | 196,743 | 151,713 | 4,173 | 40,857 | 22 | 1,686 | 0.4189652872167111 | 47 |
| wE_pi | polish_ils | 907505 | 430 | 430.43 | 318,401 | 152,938 | 2,876 | 162,587 | 20 | 1,517 | 0.4189652872167111 | 47 |
| wF_oi | order_ils | 907606 | 430 | 430.35 | 163,201 | 127,207 | 2,649 | 33,345 | 17 | 1,203 | 0.4189652872167111 | 47 |
| wG_cs2 | col_sa | 907707 | 430 | 430.56 | 199,470 | 153,659 | 4,447 | 41,364 | 24 | 1,671 | 0.4189652872167111 | 47 |
| wH_dm | deep_mix | 907808 | 430 | 430.17 | 191,962 | 150,613 | 22,673 | 18,676 | 74 | 2,499 | 0.4189652872167111 | 47 |
| **TOTAL** | 8 workers | | | | **1,578,005** | **1,156,770** | **77,839** | **343,396** | **309** | **14,923** | baseline | 47 |

All exact feasible candidates are rank-3 and hitting by construction; `rank_fail=0`; D values
observed across feasible evals `{27,33,35,37,39,41,43,45,47,49,51,53,55}` (D changed freely).
Every worker's best is the baseline `.4189652872167111` float (D47); **0 strict Decimal
improvements**; `history_len=0` for all 8. Aggregate 1,578,005 proposals / 1,156,770 exact
feasible rank-3 hitting evals (plus 343,396 cache hits) beats Phase-89 w1's 1,018,399 / 736,900.

## 3. Exhaustive / constructive local probes around K_ORDER (fresh seeds 907001/907002)

`outputs/02_local.json` (361 s, 127,796 proposals, 121,094 exact evals, 0 float-below-1e-12,
0 strict Decimal lower, best_is_baseline True):

| Probe | Candidates | Hitting / feasible rank-3 | Strictly lower |
| --- | ---: | ---: | ---: |
| Single-column replacements (9×343) | 3,087 | 286 | 0 |
| Two-column replacements exhaustive (36 pairs) | 70,640 hitting | 70,640 feasible, **68,560 distinct RREF keys** | 0 |
| Single-entry edits | 162 | 46 | 0 |
| Column shears | 432 | 130 | 0 |
| Column scalings (a=2..6) | 45 | 9 | 0 |
| Coordinate swaps | 36 | 36 | 0 |
| Elementary row gauge ops | 54 | 54 RREF-identical | 0 |
| Column sign flips | 512 | 512 (all D47; max Δ 2.2e-16) | 0 |
| Sparse row adds support ≤3 | 58,482 | 7,446 | 0 |
| Sparse row replacements support ≤3 | 58,482 | 432 | 0 |
| Constructive 3-col replacements seed 907001 | 262,260 attempts | 25,000 evals, 24,942 distinct | 0 |
| Constructive 4-col replacements seed 907002 | 536,075 attempts | 25,000 evals, 24,998 distinct | 0 |

Separate exhaustive two-entry probe `02e_two_entry.json`: 12,636 tested, 1,045 hitting, 1,007
feasible, D∈{33..53}, best float baseline, 0 below (5.67 s).

Deeper constructive multi-column probe `02f_constructive_deep.json` (fresh seeds 907011..907016,
45 s per k; total 277.9 s, 51,745 feasible exact evals; 0 below):

| k cols replaced | seed | attempts | evaluated | distinct keys | best float | best D | below |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 907011 | 153,398 | 14,619 | 14,599 | 0.4189652872167109 | 47 | 0 |
| 4 | 907012 | 225,302 | 10,413 | 10,413 | 0.434930402889 | 41 | 0 |
| 5 | 907013 | 301,750 | 7,932 | 7,932 | 0.432589448626 | 41 | 0 |
| 6 | 907014 | 521,427 | 8,447 | 8,447 | 0.4189652872167111 | 47 | 0 |
| 7 | 907015 | 489,189 | 5,637 | 5,637 | 0.428895395010 | 47 | 0 |
| 8 | 907016 | 485,770 | 4,722 | 4,722 | 0.428596432957 | 47 | 0 |

## 4. NEW: order-DP scan over all 1,068 Phase-89 RREFs discovers a much larger exact-tie plateau

`02h_order_dp_all90.py` computes the exact float order-DP minimum over all 9! coordinate orders
for each of the 1,068 distinct RREFs in the Phase-89 w5 candidate inventory (fresh seeds file
`02h_order_seeds.json`), then re-evaluates every candidate whose order-DP minimum is within
1e-9 of baseline in Decimal160 **using its optimal coordinate order** (RREF of the
column-permuted matrix).

- Scanned **1,068** distinct RREFs in 93.4 s; **0** have order-DP minimum strictly below
  baseline (float), therefore **0 strictly lower in Decimal160**.
- **167 distinct RREFs are EXACT ties** after optimal coordinate ordering (max |delta| at
  Decimal160 = **2.53e-168**, i.e. exact to all 180 brief digits); all are D=47, rank3, hitting.
- **118 of these exact-tie RREFs are NEW** (not among the 49 Phase-89 identity-order ties).
- Example new tie: source RREF `68eea2ca1a1400e6` =
  `[[1,0,0,4,2,3,4,4,6],[0,1,0,5,0,2,4,0,3],[0,0,1,3,0,6,0,0,2]]` has identity R_phi
  `.44082541601271275`; optimal order `[0,7,2,4,1,3,5,6,8]` yields canonical RREF
  **`Ko = [[1,4,0,2,0,4,3,4,6],[0,0,1,0,0,3,6,0,2],[0,0,0,0,1,5,2,4,3]]`** (pivots `[0,2,4]`,
  D47, weight hist identical, hitting bad 0/342) whose `R_phi` is **exactly the baseline
  180-digit value** (Decimal200 tail continues `...388836374579359475...`; `R2` identical and
  positive; `R_J` positive). `06_validate_newtie_Ko.json`: **all checks PASS**, order DP
  identity optimal with 120 optimal orders. This is an exact TIE, not a strict improvement.

## 5. Archive order-DP scan over all Phase-90 worker archives (`08_archive_order_scan.json`)

- **1,052** distinct archive RREFs scanned (from all 8 worker archive_top + best + local top
  archive + state files), 90.5 s.
- **197 exact ties after optimal ordering**, **181 of them not in the Phase-89 inventory**;
  **0 strictly lower** in float or Decimal160. All ties D47.
- Union of exact-tie RREFs across Phase-89 inventory and Phase-90 archives:
  **345 distinct RREFs = 49 old identity-order ties + 296 NEW** (118 via 02h + 178 via 08).
- No other candidate within 1e-9 of baseline below it; nearest non-tie higher is the known D41
  `.41909293062437923689...` (higher by ~1.276e-4).

## 6. Exhaustive neighborhoods around EVERY exact-tie RREF (345 ties) + archive polish

All candidates screened by exact 342-bit hitting masks, rank-3 RREF, exact fast9 eval, dedup
per worker; any float below baseline-1e-12 would be Decimal160 audited. ALL found **0**.

| Seed set (file) | seeds | single-col evals | single-entry evals | two-entry evals (tested 12,636/seed) | below |
| --- | ---: | ---: | ---: | ---: | ---: |
| Phase-89 49 exact ties + 2 near-higher (`02g`) | 51 | 14,418 | 2,336 | 75,533 | 0 |
| 118 new order-ties (`02k`) | 118 | 33,748 | 5,392 | 173,745 | 0 |
| 178 remaining union order-ties (`02m`) | 178 | 50,908 | 8,149 | 263,185 | 0 |
| new Ko (`02j`) | 1 | 286 | 46 | 1,491 | 0 |
| Phase-90 archive top 70 polish (`07_polish_archive`) | 70 | 21,746 | 3,477 | 117,434 | 0 |

(Exact-tie-345 rows alone: single-col 99,360; single-entry 15,923; two-entry 513,954 evals.)
No single-column, single-entry or two-entry neighbor of ANY known exact tie (old or new) is
strictly below baseline. `04_summary.json` has the full machine-readable aggregation.

## 7. Propagation (automatic check; NOT triggered — no lower n9)

No n9 candidate below `.4189652872167109784` and none with `R_phi <= 0` was found anywhere in
the audited outputs. Therefore **n30, n48, n51 records are UNCHANGED**:
n30 = n21 D7721 ⊕ n9, D=362,887, rank10, R_phi `1.365863097384830186889...`;
n48 = n21 D7721 ⊕ n18 D2069 ⊕ n9, D=750,813,203, rank16, R_phi `2.1860118010448583527...`;
n51 = n21² ⊕ n9, D=2,801,850,527, rank17, R_phi `2.3127609075529493954...`.
Exact-tie n9 factors (including the 296 new RREF ties) are equal in R_phi, so they yield no
strict additive improvement over these records. Other products at current n9 remain worse:
n9² .837930574433 > n18 .820148703660; n9³ 1.256895861650 > n27 1.243745214509;
n15+n9 1.106450243268 > n24 .099388473121; n15² 1.374969912102 > n30. No candidate with
R_phi ≤ 0 or negative R2; R_phi remains the sole live positive relaxation.

## 8. Limitations

Finite stochastic search (full 430 s per worker), exhaustive local probes only up to 2 columns
around K_ORDER and up to 2-entry around ties, constructive k=3..8 are sample-based (not
exhaustive), order-DP is exact only over coordinate permutations/row bases of each fixed D set.
No global optimality proof, no all-n proof, no unconditional Theta; corridor unchanged; EOH out
of scope. All scripts run under pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Scripts and outputs are self-contained
under this member directory; only read-only access to the Phase-89 w5 inventory was used.
