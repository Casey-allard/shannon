# qd-p3-w07 — Round 2: d=10 per-coset set-packing / column-generation MILP

Agent `qd-p3-w07`, Pod 3 (`pod3_d10_push`), Round 2, d=10 seat.
Only this directory was written. Round-1 directories are read-only references.
All Python runs used `CUDA_VISIBLE_DEVICES=""` and pinned
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (numpy 2.5.4,
scipy 1.18.1 / HiGHS 1.12); no `__pycache__`, binaries, git or installs.

## Result at Round-2 checkpoint

**No new witness >134753 was found; best remains the validated canonical-PS
d=10 code M=134753 (shortfall 340 to baseline threshold 135093), and
`witness_path` is `null` in `submission.json`.** All exact checks below are
negative/structural. The full per-coset MILP was not solved to global
optimality; honest LP/incumbent/relaxation status is recorded below.

## 1. Exact outer-layer decomposition of the canonical-PS M=134753 witness

Command:
```
cd <this dir>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_ps.py
```
Outputs: `analyze_ps_stdout.txt`, `ps135473_summary.json`,
`ps135473_analysis.json` (runtime 7.0 s). Input (read-only):
`runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`.

Exact bitset checks over `Z7^5` (base-7 vertex index, closed neighbourhood
`{-1,0,1}^5`):
- M=134753; first-layer support 710 cosets; fiber histogram
  `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`.
- The **32 fiber-367 cosets are isolated vertices** of the outer confusability
  graph (degree 0, each carrying the full canonical 367-code I; constant
  `32*367 = 11744` words). The remaining **678 cosets form one giant
  connected component** with **2014 outer confusable edges**; degrees
  `{2:2,3:11,4:35,5:177,6:250,7:168,8:25,9:10}`.
- There are **9 distinct slice masks** and **12 distinct allowed inner
  regions**. The 8 non-isolated slice types (types T0..T7 below) are:

  | type | cosets | slice size | slice | allowed region sizes (current neighbours) | type-level neighbours |
  |---|---:|---:|---|---|---|
  | T0 | 327 | 359 | `B=I\R` | 14981(198), 14636(56), 14414(29), 14123(44) | T1,T2,T3 |
  | T1 | 290 | 8 | `R` | 16 | T0 |
  | T2 | 26 | 8 | one transversal | 8 | T0,T5,T6 |
  | T3 | 19 | 8 | one transversal | 8 / 16 | T0,T4,T7 |
  | T4 | 5 | 341 | subset of X | 11619 | T3,T5 |
  | T5 | 5 | 26 | `XH` | 43 | T2,T4,T7 |
  | T6 | 3 | 348 | subset of X | 12531 | T2,T7 |
  | T7 | 3 | 19 | `XV` | 28 | T3,T5,T6 |

  Type-pair edge counts: `(T0,T1)=1697, (T0,T2)=149, (T0,T3)=106,
  (T2,T5)=13, (T2,T6)=17, (T3,T4)=18, (T3,T7)=3, (T4,T5)=5, (T5,T7)=3,
  (T6,T7)=3`. (The two fiber-8 type rows differ by which slice mask they
  carry; exact masks are in `ps135473_summary.json` / the analysis JSON.)
- Every slice is independent and every confusable outer pair has
  cross-independent slices (exact check in `analyze_ps.py`), confirming the
  exact outer-layer representation of the witness.

## 2. Refill scans: larger compatible inner families

### 2a. Translation scans (`refill_scan.py`)

For each of the 12 distinct allowed regions `R_c = Z7^5 \ N[union of
neighbour slices]`, scan all 16807 translations of known d=5 367-codes
(`canonical_I`, `canonical_X`, `canonical_B`, `canonical_X0`, `w07_I`,
`w07_X`) and record the largest intersection with `R_c` (any intersection is
an independent set inside the allowed region, hence a valid replacement for
that coset).

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error refill_scan.py --mode translations
```
Outputs: `refill_scan_translations.json`, `refill_scan_translations_stdout.txt`
(runtime 23.5 s). **No region/base exceeds the current slice size.** For the
large T0 regions (14981, 14636, 14414, 14123) the best is always canonical_I
at shift 0 with size 359 (= current `B`). For region 12531 best is
canonical_X at shift 0 = 348; region 11619 best canonical_X = 341; region 43
best canonical_X = 26; region 28 best canonical_X = 19; region 16 best
canonical_I = 8; regions 8 best ≤5/4. Full per-region table is in the JSON.

### 2b. Rich 4878-column pool scan (`pool_scan.py`)

Pool built from the canonical gadget:
- named independent sets/unions of `{I,B,R,PH,PV,X,X0,XH,XV}`;
- **all 256 hole slices `I\A`** for every subset `A` of the 8 private centres
  (weights 359..367);
- **all maximal independent sets of `H(A) = Z7^5 \ N[I\A]`** for every subset
  A of the 8 private centres (H sizes `2|A|`, exactly as in the w07 gadget;
  gives all 4608 small transversals/subsets of weights 0..8).

Total **4878 unique independent masks** (weight histogram in
`pool_scan_results.json`, including 360:8, 361:28, 362:56, 363:70, 364:56,
365:28, 366:8, 367:4).

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pool_scan.py
```
Outputs: `pool_scan_results.json`, `pool_scan_stdout.txt` (runtime 26.6 s).

**Pricing result for every fixed coset:** in each of the 12 allowed regions the
maximum-weight pool option fitting inside is exactly the current slice
(`any_improvement: false`). For the four large T0 regions the pool options
inside are only `{empty, X0(322), B(359)}` (best 359 = current); region 12531
has 4 options best 348 = current; region 11619 has 4 best 341 = current;
region 43 has 2 best 26; region 28 has 2 best 19; regions 16/8 have 4608/256
options all weight ≤8, best 8 = current. Thus **no single-coset re-choice from
this 4878-option pool improves the witness**.

## 3. Type-uniform exact optimization and column generation

### 3a. Named-library type MILP (`type_milp.py`)

Master variables `y_{t,o}` choose one of K=20 named independent options for
each of the 8 non-isolated types; conflict constraints for every adjacent type
pair and incompatible option pair; objective `sum_t |type_t| * weight(o)` plus
11744 constant.

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error type_milp.py --tag named --time-limit 120
```
Outputs: `type_milp_named_results.json`, `type_milp_named_stdout.txt`.
Result: **optimal** (HiGHS status 0), objective 134753 total (123009 giant +
11744 isolated), 160 variables, 3218 constraints, 1.77 s; the solver found a
reflected/alternative type assignment with the same total. No type-uniform
named re-choice exceeds 134753.

### 3b. Type-level column generation with the 4878 pool (`colgen_type.py`)

Iterative master/pricing: start with 20 named columns per type; solve the
type MILP; for each type compute the allowed region from chosen neighbour
slices and price the full 4878 pool (add all strictly better options, or up to
4 equal-weight alternatives); re-solve.

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error colgen_type.py
```
Outputs: `colgen_type_results.json`, `colgen_type_stdout.txt` (25.9 s).
- Round 0: total 134753, domains all 20, weights `[359,8,8,8,26,341,341,26]`,
  time 3.19 s; pricing added 10 equal-weight columns (no higher option inside
  the current allowed regions).
- Round 1: total 134753, domains `[20,24,23,23,20,20,20,20]`, weights
  `[359,8,8,8,348,19,19,348]`, time 4.03 s; pricing added **0** columns;
  stop.
- **Best total 134753; no improvement from type-level column generation.**
  This is a heuristic pricing loop restricted to type-uniform moves, not a
  proof over all nonuniform per-coset configurations.

## 4. Per-coset set-packing master: LP bounds and MILP status (`master_milp.py`)

Model: 678 giant-component cosets (32 isolated fixed at 367 each = 11744),
K=20 named inner options per coset, 13560 binary variables; constraints
`sum_o z_{c,o} <= 1` plus conflicts across all 2014 outer edges.

Commands:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error master_milp.py --cuts none --lp-only --tag ps_named_plain_lp
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error master_milp.py --cuts biclique --lp-only --tag ps_named_biclique_lp
```
Outputs: `master_lp_plain_stdout.txt`,
`master_milp_ps_named_plain_lp_results.json`,
`master_lp_biclique_stdout.txt`,
`master_milp_ps_named_biclique_lp_results.json`.

- **Plain LP relaxation** (pairwise conflict rows): 647172 rows, 1306548 nnz,
  LP optimal in 14.19 s, **upper bound total 260570** (giant 248826 + 11744).
- **Biclique-strengthened LP** (all 104 closed maximal bicliques of the option
  incompatibility graph on each outer edge; 210134 rows, 5274128 nnz):
  HiGHS reached the 300 s LP time limit without a primal bound
  (`lp_status 1`, `lp_objective_giant: null`); the 104-biclique model is too
  large for the available time, so no tightened finite LP bound from it is
  reported. (An earlier incomplete single-rectangle cut gave a valid but weak
  diagnostic 255498; it is not used as a claimed cut family.)
- **LP relaxation is far above 134753** (260570 with 20 named columns), so it
  does not certify the restricted integer optimum. A full per-coset MILP with
  these columns was not solved to proven optimality at this checkpoint; no
  incumbent >134753 was found. Honest status: **unrestricted per-coset MILP
  remains open; restricted subproblems are exact below.**

## 5. Hall/matching obstruction for the dominant T0-hole family (`t0_matching.py`)

The dominant type T0 (327 cosets, slice `B=I\R`, weight 359) can only increase
in the pool via `I\A` with `|A|=k<8` (weight 367-k, gain `8-k`) or full
367-codes; every adjacent fiber-8 coset (335 total in T1+T2+T3; 1952 T0—fiber8
edges) must then shrink its slice to an independent subset of `H(A)`, size
`<=k`, i.e. loss at least `8-k`. Exact maximum bipartite matching between the
327 T0 cosets and the 335 fiber-8 neighbours has size **327, saturating T0**
(`hall_condition_holds: true`). Hence `|N(U)| >= |U|` for every `U⊆T0`, and a
simultaneous uniform-k switch has net change
`(8-k)(|U|-|N(U)|) <= 0`: **no improvement from the entire T0-to-fiber8
hole-shrink family**.

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error t0_matching.py
```
Outputs: `t0_matching_results.json`, `t0_matching_stdout.txt` (matching
327/327).

## 6. Seed support (M=134705) status carried from Round 1

Round-1 artifacts (read-only, not rewritten) already established for the
134705 seed support: exact 738-coset C5 blow-up of five outer-independent
groups, slices `{B,R,XV,X0|XH,Q}`; exact block-uniform DP optimum 134705 over
440 options; exact restricted MILPs on all 738 radius-1 windows optimum
134705; full seed5 per-coset MILP (4428 vars) time-limited with LP bound
266049. No improvement over 134705 occurred there either. Round-2 work above
is on the stronger canonical-PS M=134753 support; no witness >134753 exists in
this directory.

## 7. Files, commands and status

Scripts: `analyze_ps.py`, `refill_scan.py`, `pool_scan.py`, `type_milp.py`,
`colgen_type.py`, `master_milp.py`, `t0_matching.py`, `local_milp2.py`
(unfinished rich-pool local-window MILP; stopped at checkpoint after fixing
only the pool setup; no result claimed), `outerlib.py` (copied exact bitset
lib from Round 1).
Outputs: all `*_stdout.txt`/`*_stderr.txt` captured above, `ps135473_summary.json`,
`ps135473_analysis.json`, `refill_scan_translations.json`,
`pool_scan_results.json`, `type_milp_named_results.json`,
`colgen_type_results.json`, `master_milp_ps_named_plain_lp_results.json`,
`master_milp_ps_named_biclique_lp_results.json`, `t0_matching_results.json`.

Status: **computer-assisted (exact negative/structural results and LP/MILP
bounds)**. No new witness, no corridor move, no baseline beat; `M=134753`
remains the valid best. No witness `>134753` was materialized, so the pinned
verifier was not invoked on a new witness (the canonical-PS 134753 input is
the validated Round-1 witness).
