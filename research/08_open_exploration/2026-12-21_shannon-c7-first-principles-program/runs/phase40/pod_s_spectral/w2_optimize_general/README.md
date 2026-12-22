# Phase 40 / Pod S / c7-s-w2 — order/sign local optimization of general n21 G

**Write scope:** this directory only (`runs/phase40/pod_s_spectral/w2_optimize_general/`).
No git/installs/pycache/other-pod writes.  Saved Phase39 D21 (9533×21) reused read-only:
coordinate permutation reorders D columns directly; phase36 numpy prefix-DP evaluator.

## Baseline validated

Phase39 w1 general G=[I7|C14] (G from chosen extra columns), D9533:
**R2=1.0823178600289118, Rphi=1.5945807386885908, R_J=.7866850631950673,
Rfull=−.9278915730253501, Ea=8.334282935660704, C_full=.018688330382716525,
target=4.907747566648263** (matches Phase39 w1; D-trie on saved D).

## (a) Coordinate permutation single swaps — IMPROVEMENTS but still far above minima

All210 single transpositions + baseline (211 evals, 32.3s recovery rerun; first run
also 30 random permutations, 241 evals, same best).  Exact perms saved in
`02_best_swaps_recovered.json` (first run timed out before saving after extra step;
recovery rerun reproduces the exact best log values).

- **Best R2 = .8406751346764949** at perm
  `[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20]` (swap positions2↔15);
  at this perm Rphi=1.4130640373335641, R_J=.5954721217304897, Rfull unchanged
  −.9278915730253501, Ea unchanged 8.334282935660704.  Improvement vs baseline
  −.2416427253524169, but **still > direct best R2 .050201623218 and >> n9 .006290758767**.
- **Best Rphi = 1.3957174116133215** at perm
  `[0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20]` (swap positions1↔15);
  at this perm R2=.8582780995533978, R_J=.611601165629609, Rfull/Ea unchanged.
  Improvement vs baseline −.1988633270752693, but **still > known best Rphi
  1.053952245671 and >> n9 Rphi .429682791**.
- No R2≤0, no Rphi≤0; **no drop below direct .050201623218 / n9 .006290758767**.
- A greedy second step from best R2 was started in the first run but timed out
  before saving; recovery/routine stops at one complete swap scan (bounded).

## (b) Sign flips

Flipping coordinate sign (column c→−c) is reflection automorphism of C7 hitting
{3,4} and W; measured on D with col0→−col0 mod7: R2/Rphi/R_J/Rfull/Ea invariant
to ~1e-15 (diff R2=−8.9e−16, diff Rphi=+8.9e−16).  Sign flips cannot improve
metrics (as expected); they preserve rank/hitting and just relabel D coordinates.

## (c) Column replacements/GL7 local moves on C14

Not completed before wrap (no new G/MITM D rebuilding/candidate swap tests).
Hitting structure: every nonzero a must be hit in identity coordinates or by one
of14 extra columns a·c_j∈{3,4}; replacing a column requires covering the residual
bad set of the removed column and re-verifying all823542 codewords + rebuilding D.
Left as coverage gap.

## w4 new cover (read-only comparison)

Phase40 w4 alt greedy seed20261240, D8609: **R2=1.0352919622439192,
Rphi=1.5555065450925474, R_J=.7942995074086605, Rfull=−.8292007465719813,
Ea=8.181779370661225, C_full=.01852297966988521, target=4.817943919974724**.
Not permuted/mutated by w2 here.  Note our optimized Phase39 G now has R2
.840675 <w4 baseline1.035292 and Rphi1.395717 <w4 baseline1.555507.

## Witnesses (`03_witnesses.json`)

Full 7×21 rows for original G and both best permutations; both verified **rank7**
and **hitting True over all7^7−1=823542 nonzero codewords, bad=0**.

## Bottom line/caveats
Local single-swap permutations improve the general cover's R2/Rphi by ~0.20–0.24
relative to baseline, but all remain far above best direct/n9 values; **no R2/Rphi≤0,
no drop below direct .050201623218 or n9 .006290758767**.  Search only single swaps
(+30 random perms; no multi-swap hillclimb saved), no sign benefit, no column
replacement/GL7; w4 cover not optimized.  No global minimum claim.  All double
precision; no exact certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_perm_sign_search.py` (first run; timed out before save; log kept),
  `02_recover_swaps.py` (saved exact perms), `03_witnesses.py`
- `outputs/01_perm_sign.json` absent (timed out before save); `02_best_swaps_recovered.json`,
  `03_witnesses.json`, `04_summary.json`, `perm_sign.log`, `recover.log`, `witnesses.log`
