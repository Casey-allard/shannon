# Phase 86 / Pod S / c7-s-w2 — EXHAUSTIVE n12 D153 single-entry/shear/replacement + order probes

**Write scope:** this directory only (`runs/phase86/pod_s_spectral/w2_n12_exhaustive/`).
Own full MITM split6+6 D rebuild for every non-order edit; full hitting2400 for
every candidate; no D-slicing.

## Result: no lower Rphi; baseline survives exhaustive probe; secondary R2/RJ tradeoffs

Baseline K12 rows exact Phase79 w4 factors.n12_current.K; own full MITM:
**D=153, rank4, hitting all2400/0bad, Z=3.2418318034649185,
Rphi=.5590882802865407, R2=.3340663669789756,
R_J=.2517945674526496, Rfull=−.1444046802902026,
Ea=4.029036883450887, target=2.372549157898806,
Cfull=.10772813676838937.**
(assignment Rphi .5590882802896151; ~3.1e−12 float/phi rounding.)
**No genuine Rphi lower; no Rphi≤0.**

## Exhaustive probes (4216 tried; 918 fully evaluated; 1.5s total)
All candidate categories (counts tried / rank4 / hitting pass / full eval):
1. **single_entry** K[r,c]→v all r=0..3,c=0..11,v≠old: **288 tried;288 rank4;
   **123 hitting**;123 full MITM/eval.**  Best entry tied baseline:
   edit [1,11,3] gives Rphi .5590882802865402 (vs base .5407; **−5e−16 pure
   rounding tie, not genuine lower**), R2 .3340663669789752,
   RJ .25179456745264917, D153.
2. **col_shear** K[:,j]+=c K[:,k] all j≠k,c=1..6: **792 tried;792 rank4;
   **357 hitting**;357 evaluated.** Best Rphi ties baseline within5e−16
   (.2865402), no genuine lower; D153 at best.
3. **col_replace_2combo_pm1** K[:,j]=aK[:,k]+bK[:,l] with a,b∈{±1}, k<l≠j:
   **2640 tried;2640 rank4; **34 hitting**;34 evaluated.**
4. **col_replace_unit** K[:,j]=e_r, r=0..3: **48 tried;48 rank4;4 hitting.**
5. **col_scale** K[:,j]=cK[:,j], c=2..6: **60 tried;60 rank4;12 hitting.**
6. **Orders:** all66 single swaps; all24 permutations of each contiguous4-block
   [0..3],[4..7],[8..11] =72;100 random full12 permutations;150 SA moves
   (swap/insertion/reversal); **388 order candidates, all hitting/rank** (D153
   invariant; D permuted, no rebuild needed).  (4!=24 only covers a 4-coordinate
   slice; not all12!, which is huge.)
- **D range across all evaluated edits: [121,183]**; best Rphi candidate D153.
- **918 fully evaluated total** (123+357+34+4+12+66+72+100+150).
- **lower_count=0** (no Rphi below baseline beyond float noise).  Best Rphi
  `.5590882802865402` tied baseline; **not genuine lower**.

## Secondary best orders
- **Best R2 `.13442345045715998`** at perm `[0,1,9,3,4,5,6,7,8,2,10,11]`
  (swap2↔9), Rphi `.6248792615059315`, RJ `.08342930334296605`.
- **Best R_J `.0748744101376424`** at perm `[0,9,2,3,4,5,6,7,8,1,10,11]`
  (swap1↔9), Rphi `.6500220815977924`, R2 `.1470825224157375`.
Both tradeoffs (Rphi higher).

## Validation / propagation
Best Rphi witness (tie) validated full MITM D153,rank4,hitting all2400/0bad,
Rphi .5590882802865402,R2 .3340663669789752,RJ .25179456745264917; full K rows
and EC in `01_exhaustive.json` (`best_validated`).  **No genuine lower, so n33
propagation unchanged: n21(D7721)⊕n12 stays 1.5059860904577516.**

## Caveats
Exhaustive over single-entry, column shear, 2-column ±1 combos, unit/scale
replacements, swaps and 4-block perms; random/SA order not exhaustive12!;
no random dense column replacements beyond those classes; no multi-entry greedy.
All numeric double; no exact rational certificate; no global-min/all-n proof;
no finite-only Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
