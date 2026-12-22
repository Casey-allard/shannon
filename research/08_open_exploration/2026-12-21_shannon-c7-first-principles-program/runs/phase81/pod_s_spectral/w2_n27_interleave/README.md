# Phase 81 / Pod S / c7-s-w2 — n27 order/interleaving search (full D84931)

**Write scope:** this directory only (`runs/phase81/pod_s_spectral/w2_n27_interleave/`).
Full D27=D21×D6 (84931 rows) direct product, full-kernel evaluation; no slicing.

## Result: no genuine Rphi lower; block9↔11 gives secondary R2 improvement

Baseline K27 = n21(D7721) rows first7 padded6 zeros + n6min rows last2 padded21.
Own full MITM D21(7721), D6(11), D27=D21×D6 **84931**, rank9 (grow 7+2);
hitting by direct-sum theorem (both factors fully hit; all7^9−1 nonzero/0bad).
**Direct D27 baseline: Rphi=1.2437452145139458, R2=.7755337971439156,
R_J=.5620598867412401, Rfull=−.42000420806011984,
Ea=9.265642064456992, target=5.456190130131173,
Cfull=.006498486846214761, Z=14.101930717569086.**
(assignment Rphi1.2437452145094772; ~4.5e−12 float/phi rounding.) **No Rphi≤0;
no genuine lower found.**

## Factorized exact structure: product Rphi = n21-order Rphi + n6-order Rphi
For direct product distribution, interleaving independent blocks preserves
conditional distributions; only relative internal orders matter.  This is exact
additivity (verified by direct D27 evaluations below).
- **n6 all720 internal orders on D6:** min Rphi `.2968474043464955` (identity and
  [0,1,2,3,5,4] tie), max .478948261075937; n6 identity optimal.
- **n21 internal search (D7721, unique410 evals):** 210 swaps +120 random full21
  perms +80 SA moves (23 insertion,23 reversal).
  - Best Rphi **.9468978101682062** at perm
    `[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20]` (block9↔11
    reversed), vs baseline .9468978101682346 — −2.8e−14 pure rounding tie.
  - **Best R2 `.3445814008316779`** and **best R_J `.19162904081852794`** at
    perm `[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20]`
    (swap5↔12), Rphi1.0415791604013327 (tradeoff).
- **Structured global27 direct D27 evaluations (`02_best_candidates.json`):**
  * block identity: Rphi1.2437452145139458, R2 .7755337971439156,
    RJ .5620598867412401.
  * n6-first interleave `[21..26,0..20]`: Rphi1.2437452145138872,
    R2 .7755337971440133, RJ .5620598867414897 — Rphi difference −5.9e−14
    pure rounding tie; no genuine change.
  * **block9–11 swap n6last** `[0..8,11,10,9,12..26]`: Rphi1.2437452145139174
    (vs base −2.8e−14 rounding tie), **R2=.775177348157035 genuinely lower by
    .0003564489869**, RJ .5636482313751916; direct D27=84931, rank9.
- **15 random product-preserving interleavings:** factorized Rphi maxdiff0.0;
  one direct random interleave D27 gave Rphi1.2437452145139236,R2
  .7755337971439067 — invariant.
- **80 random full27 permutations screened factorized:** best Rphi
  **1.4016763069297076** at global perm `[0,4,1,16,6,17,21,24,2,20,22,3,14,12,
  25,7,18,15,5,23,10,11,8,9,13,26,19]`, R2 .7747955914350189 — Rphi much worse.
- **Best R2 n27 (factorized):** n21 bestR2 order + n6 identity, global perm
  `[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21,22,23,24,25,26]`:
  R2=.5165361907812414, Rphi1.3384265647426905, RJ=.33752006026859194
  (R2 tradeoff; not directly evaluated on D27, factorized via exact product).

## Timings/coverage
24.2s total: D21/D6/D27 construction + baseline0.5s; n6 720; n21 search ~10s;
structured/direct/interleave/random global remaining.  Full direct D27
evaluations: baseline, n6_first, block9_11swap, random interleave.  No Rphi≤0.

## Caveats
No genuine Rphi lower; R2 secondary improvement only.  n21 order search
stochastic + exhaustive swaps (not exhaustive21!); random global27 sampled80;
bestR2/RJ factorized not direct; hitting theorem; all numeric double; no exact
rational certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order.py`
- `outputs/01_order.json`, **`02_best_candidates.json`** (ordered K rows/EC),
  `03_summary.json`, `run.log`
