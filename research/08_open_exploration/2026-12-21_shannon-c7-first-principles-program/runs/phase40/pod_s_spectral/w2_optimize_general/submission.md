# Phase 40 submission — general n21 G order/sign local optimization

**Worker:** c7-s-w2 (task-189, tree-6be26c8968d658d3).

## Baseline (Phase39 w1 G, saved D9533)
R2=1.0823178600289118, Rphi=1.5945807386885908, RJ=.7866850631950673,
Rfull=−.9278915730253501, Ea=8.334282935660704, C_full=.018688330382716525,
target=4.907747566648263.  Validated on saved D.

## Coordinate permutation single swaps (a) — improved!
All210 transpositions + baseline; first run also30 random permutations (241 evals)
same best; recovery rerun211 evals/32.3s saved exact perms.
- **Best R2=.8406751346764949** at perm
  `[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20]` (swap2↔15);
  Rphi=1.4130640373335641, RJ=.5954721217304897, Rfull−.9278915730253501,
  Ea8.334282935660704.  Improves baseline by.24164272535.
- **Best Rphi=1.3957174116133215** at perm
  `[0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20]` (swap1↔15);
  R2=.8582780995533978, RJ=.611601165629609, Rfull/Ea same. Improves by.1988633.
- Both still far above **direct best R2 .050201623218** and **n9 .006290758767**;
  best Rphi still > known **1.053952245671** and n9 .429682791.  No R2/Rphi≤0;
  no drop below direct/n9.
- Extra greedy step in first run timed out before save; recovery stops at one full scan.

## Sign flips (b)
Col0→−col0 on saved D: R2 diff −8.9e−16, Rphi diff +8.9e−16, RJ/Rfull/Ea invariant.
Reflection automorphism ⇒ no metric improvement; hitting/rank preserved.

## Column replacements/GL7 (c)
Not completed before wrap; residual-cover candidate replacement + MITM D rebuild
left coverage gap.  w4 new cover read-only D8609: R2=1.0352919622439192,
Rphi=1.5555065450925474,RJ=.7942995074086605,Rfull=−.8292007465719813,
Ea8.181779370661225,C_full.01852297966988521,target4.817943919974724; not mutated.
Our optimized G beats w4 baseline in both R2 (.840675<1.035292) and Rphi
(1.395717<1.555507).

## Witnesses
`outputs/03_witnesses.json`: full7×21 rows original G and best-R2/best-Rphi perms;
both **rank7, hitting True over all823542 nonzero codewords, bad=0**.

## Caveats
Single swaps+30 random only; no saved multi-swap/GL7/column replacement; w4 cover
unoptimized.  No global minimum claim; all double precision; no exact certificate;
no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_perm_sign_search.py`, `02_recover_swaps.py`, `03_witnesses.py`
- `outputs/02_best_swaps_recovered.json`, `03_witnesses.json`, `04_summary.json`,
  `perm_sign.log`, `recover.log`, `witnesses.log`
