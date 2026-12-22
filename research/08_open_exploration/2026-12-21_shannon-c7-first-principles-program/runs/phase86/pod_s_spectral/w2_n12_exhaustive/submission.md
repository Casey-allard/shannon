# Phase 86 submission — exhaustive n12 single-entry/shear/order probes: no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase86).

## Baseline full MITM
K12 exact: **D153,rank4,hitting all2400/0bad,Z3.2418318034649185,
Rphi.5590882802865407,R2.3340663669789756,RJ.2517945674526496,
Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,
Cfull.10772813676838937** (assignment .5590882802896151;3.1e−12 float).
No genuine lower; no Rphi≤0.

## Exhaustive counts4216 tried/918 fully evaluated1.5s
single_entry288 (288 rank4,123 hit/pass); col_shear792 (792,357 pass);
col_replace_2combo_pm1 2640 (2640,34 pass); col_replace_unit48 (48,4 pass);
col_scale60 (60,12 pass); order_swap66 all66; order_4block24(3 blocks)72 all;
order_random100 all; order_SA150 all. D range121–183.
Best Rphi `.5590882802865402` tied baseline (single edit[1,11,3], col_shear/
col_scale ties within5e−16 rounding) — NOT genuine lower; lower_count0.
BestR2 .13442345045715998 at perm[0,1,9,3,4,5,6,7,8,2,10,11],Rphi
.6248792615059315,RJ.08342930334296605; bestRJ .0748744101376424 at
[0,9,2,3,4,5,6,7,8,1,10,11],Rphi.6500220815977924,R2.1470825224157375
(tradeoffs).
Validated best tie: D153,rank4,hitting2400/0bad,Rphi.5590882802865402,
R2.3340663669789752,RJ.25179456745264917. No genuine lower→n33 unchanged
1.5059860904577516.

## Caveats
Exhaustive over named edit classes, swaps, 4-block perms; order random/SA not
exhaustive12!; no dense random replacements/multi-edit greedy; all numeric
double; no exact certificate; no global-min/all-n proof; no finite-only
Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
