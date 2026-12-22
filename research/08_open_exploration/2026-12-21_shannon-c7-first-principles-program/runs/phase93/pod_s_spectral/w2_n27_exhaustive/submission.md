# Phase 93 submission — PARTIAL corrected n27 probes: no lower in14/1458 reached

**Worker:** c7-s-w2 (timeline solve-phase93).

## Correction of initial error
First run wrongly seeded old Phase79 n27 block as K18 → wrong D138039/Rphi2.327;
killed immediately, no results kept/used. Corrected K18 from Phase79 w2
factors.n18new (current D2069) and K9=Kopt A [[1,4,0,5,0,6,1,3,1],
[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]]. **Corrected baseline D97243,rank9,
Rphi1.2391139908855306,R2.6637649222938,RJ.4587596797834932** (assignment
1.2391139908767391443;8.8e−12 float). Baseline hitting factors full bad0.

## Partial completed category
Due prompt wrap only **14 of exhaustive1458 single-entry edits** completed:
14 rank9;14 screen pass; **9 full hitting40M pass;5 rejected full hitting**;
9 fully evaluated full MITM D+stats. **D range93013–103541; lower_count0.**
Best Rphi `.2391139908855298` D97243 tied baseline within8e−16 rounding NOT
genuine lower; validated rank9,full hitting40M bad0,R2.6637649222938,
RJ.4587596797834932. Best observed R2 .6559284129694065 at D93013,
Rphi1.2578320695280887,RJ.45884916883526916 (tradeoff); bestRJ baseline tie.
Full K rows/top archive in `02_archive_top.json`.
**Not reached:** scales162, insertions702, swaps351, shears4212, signs/gauges,
two-entry, block edits/order search.

## Propagation/caveats
No genuine lower/no Rphi≤0; no propagation; n48/n69/n90/n111…n237 unchanged;
n30/n51/n57/n60/n54 unaffected. **Coverage partial only**, not exhaustive.
Script37.1s (32s budget); compiled hit27 removed; source hit27.cpp retained.
No D-slicing.

## Files
- `scripts/01_exhaustive.py`, `scripts/hit27.cpp`
- `outputs/01_exhaustive.json`, `02_archive_top.json`, `03_summary.json`,
  `checkpoint.json`, `run.log`
