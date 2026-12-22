# Phase96 c7-e-w1 — multi-column/rank1 functional search + nested F2 closure

Role: w1 of pod_e_entropy. Writes confined to `members/c7-e-w1/`.
Pinned python: `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

1. **Core multi-column/rank1 search is NEGATIVE around the eight Phase95 records.**
   No multi-column, pairwise-coset, or rank>=2 `U` lowers any of the eight
   records (or the secondary `A=n21,B=n12`).  The single-column Phase95
   functionals are the exact optima over all rank1 functionals for
   `B in {n3,n6,n9,n12,n15}` (exhaustive over F7^d_eff) and the SA/ILS optima
   for `B in {n18,n21,n24,n27,n30new}`.

2. **MAJOR POSITIVE: nested F2 mixing.**  An improved Phase95 record can itself
   serve as the source block `B` of another F2 mix:
   `K_new = [[U, K_A],[K_B',0]]` with `A in {n21,n12}` hitting.  The mixture
   formula is exact for arbitrary `B'` (only `A` hitting is needed):
   `Rphi_new = Rphi_B' + p0 R_A(0) + pnz R_A(t_A)`.
   All nine single-column nested candidates are strictly lower than Phase95
   DP, with actual matrices/ranks/D formulas/exact Decimal receipts in
   `outputs/06_nested_candidates.json`.  A Pareto closure of additive products
   + nested F2 mixing improves **84 lengths**: every multiple of 3 from 45 to
   300 except 48 and 51.  Exact Decimal `Rphi` is in
   `outputs/05_nested_closure.json` for all 84.

Key new exact values (from `05_nested_closure.json`; exact replay):

- n45 = `2.045838826880699631948027401740906350402915893137552200442849100272067675219060...`
  (was `2.045990488388698881737...`; delta `1.516615079992e-4`; B=n24_new, A=n21)
- n54 = `2.450731391890805354186050257887718166638670198066656332129765435382401605171895...`
  (was `2.451119129055769098...`; B=n42_new, A=n12; beats B=n33_new+A=n21 2.4508083379...)
- n57 = `2.580683479524308776860044500710527529232109285828044158627923868130694178065201...`
- n60 = `2.713337323670910870524617888311295502136642480406349465139267471176648674988057...`
- n63 = `2.840086430179001913150929902594562010882634432405082445014439085398930739861532...`
- n66 = `2.992425431624652987396077408176366502204287484512097964705497073444143769196507...`
  (closure `F2(n45_new,n21,j=13)`; the plain nested `B=n45_old` value is
  2.992577093132652...)
- n69 = `3.132302610887621848929591840097847512194598434993468559761114508121461926033299...`
- n72 = `3.258812999753183054984822557285600641651911473326528649066610917197048553500549...`
- n300 = `13.544733847571177862537462225403738923942077972529083741506765104182167398468101...`
  (was `13.546477140968706492...`).

## Core multi-column/rank1 evidence

Theory used: for `A in {n12,n21}` the only targets below `R_A(0)` are
`+-t_A` (`delta21=0.000595336259905821`, `delta12=0.0035518952554371985`;
`loss_min21=0.05588606702368182`, `loss_min12=0.04854721834766851`).
For ANY `U` of any rank choose `lam` with `lam(t_A)=1` and `a=lam o U`; then

    gain(U) <= delta * P(a.y=+-1) - loss_min * P(a.y not in {0,+-1}) = delta*S(a).

- `01_exact_small.json`: exhaustive rank1 functional optimum over all
  `F7^{d_eff}` for `B=n3,n6,n9,n12,n15` and both A: best actual gain equals the
  best single-column `delta*pnz` in every case.
- `04_exact_relaxed.json`: exhaustive `max_a S(a) = pnz_best` (to <1e-12) for
  all five small B and both A.  This **proves no multi-column U of any rank**
  beats the current single-column record for these pairings.  (`P1_max` alone
  can slightly exceed pnz for n9/n12, e.g. n9 0.438175 vs 0.386131, but those
  functionals have large P_bad and `S` drops back to pnz_best.)
- `03_sa_ils.json`: exact-objective SA/ILS over rank1 functionals for
  `A=n21 x B in {n18,n21,n24,n27,n30new}` and `A=n12 x B=n21`:
  actual best = single-column gain; relaxed `S_max = pnz_best`; P1 maxima
  exceed pnz only for n24/n27 (0.498457/0.499283 vs 0.496853), again with
  bad mass so relaxed S equals pnz.  Seeds new96xxxx.
- `07_pairwise_generalU.json`: all two-column target combinations from
  `{0,+-t,+-2t,+-3t, lowest-loss targets}` plus SA over general `W` (target
  map).  No lower candidate.

## Actual nested kernels

`outputs/06_nested_candidates.json` stores for each of the 9 improvements
(including both n54 alternatives): full `K_rows`, `K_rref`, rank, pivots,
RREF sha16, `U_outer` column, exact coordinate groups pp=pm, D counts/formula
and exact Decimal `R_phi,R2,R_full,Ea,target,C_full,Z`.  Ranks all equal
`rank(K_B')+rank(K_A')` (e.g. n45 rank 15=8+7; n54 rank 18=11+7 or 14+4;
n72 rank 24=17+7).  `R_J` is not in the fast receipt (null); w5 independent
nested audit PASS134/134 as relayed by the pod lead.

## Verification

- `08_verify_formula.json` (if present): hitting report n12/n21 bad_nonzero=0;
  Z_A constancy over all 2401 n12 syndromes and 22 selected n21 syndromes;
  explicit-D vs mixture check for Phase95 n24 and for a feasible nested toy
  (A=n12 into B=n24_new, ~3.4M rows).
- `05_nested_closure.json` exact replay for all 84 improved lengths.

## Files

Scripts: `lib96.py`, `01_exact_small.py`, `02_nested_coord.py`,
`03_sa_ils.py`, `04_exact_relaxed.py`, `05_nested_closure.py`,
`06b_nested_receipts.py`, `07_pairwise_generalU.py`, `08_verify_formula.py`,
`09_final_summary.py` (06_nested_candidates.py is the slower fresh-Decimal
variant superseded by the fast 06b receipt builder).
Outputs: `01_exact_small.{json,log}`, `02_nested_coord.{json,log}`,
`03_sa_ils.{json,log}`, `04_exact_relaxed.{json,log}`,
`05_nested_closure.{json,log}`, `06_nested_candidates.{json,log}`,
`07_pairwise_generalU.{json,log}`, `08_verify_formula.{json,log}`,
`09_final_summary.json`.

## Honesty / scope

Corridor unchanged; no global Theta(C7) claim; EOH out of scope.
Closure optimizes over additive products and single-column (coordinate)
F2 mixing only; non-coordinate/multi-column functionals on newly mixed B
records were not exhausted.  Exact Decimal values depend on Phase95 exact
atom/coset tokens (110-digit coset tokens for the A factors; w5 230-digit
tokens for B' metrics).  Floats in logs are for search only.
