# Phase 93 / Pod S / c7-s-w2 — PARTIAL corrected n27 exhaustive local probes

**Write scope:** this directory only (`runs/phase93/pod_s_spectral/w2_n27_exhaustive/`).
Full MITM D27 for every fully evaluated candidate + full hitting40,353,606 via
compiled C++ checker; no D-slicing. **HONEST COVERAGE: only14/1458
single-entry edits were reached before wrap; remaining categories NOT run.**

## Initial construction error (rejected, no results used)
First run mistakenly loaded K18 from old Phase79 `n27_new` rows instead of current
n18 D2069: wrong BASE D=138039, Rphi2.327196764.  It was killed immediately;
nothing from it saved/used.  Corrected K18 from Phase79 w2
`factors.n18new.K_rows` (rows match w1 K18 D2069) and K9 = Kopt A from Phase88
RESULTS (`[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]]`).
**Corrected baseline: D=97243, rank9, Rphi=1.2391139908855306,
R2=.6637649222938, RJ=.4587596797834932, Z14.101930717569086.**
(assignment Rphi1.2391139908767391443; ~8.8e−12 float/phi rounding.)
Baseline hitting by direct-sum theorem (n18 factor full117648 bad0 + n9 factor
full342 bad0) verified in prior phases; rank9; pivots current blockdiag.

## What completed (PARTIAL; budget hit at34.6s)
- **single_entry**: tried **14** of exhaustive1458 (r=0,c=0..?, values until
  budget; exact 14 candidate designs in `02_archive_top.json` — mostly early
  row0 columns; **NOT exhaustive**).
  - 14 rank9; 14 passed 4000-coeff screen; **9 passed full 40,353,606 hitting**
    (C++ full scan; baseline full scan0bad0.8s); 5 rejected by full hitting.
  - 9 fully evaluated with full MITM split13+14 D rebuild + stats.
  - **D range [93013,103541]**; **lower_count=0**.
  - **Best Rphi .2391139908855298** at D97243 (single_entry) vs baseline
    .2391139908855306: −8e−16 pure float rounding tie — **NOT genuine lower**.
  - **Best observed R2 .6559284129694065** at D93013, Rphi1.2578320695280887,
    RJ.45884916883526916 (R2 tradeoff, Rphi higher); best RJ ties baseline.
  - Best validated: D97243, rank9, full hitting40,353,606 bad0,
    Rphi .2391139908855298, R2 .6637649222938, RJ .4587596797834932.
- **Not reached before wrap:** column scales162, all one-coordinate insertions
  702, all swaps351, column shears (4212), sign/gauge samples, two-entry random,
  block edits.  No order search completed.

## Propagation / result
No genuine lower Rphi, no Rphi≤0.  **No propagation:** n27 additive stays
1.23911399087; n48 from2.186011801045, n69 from3.132909611212979, n90 from
4.079807421381099 and n111…n237 unchanged; n30/n51/n57/n60/n54 unaffected.
Script total37.1s (32s search budget); compiled `hit27` binary removed; source
`hit27.cpp` retained. Due prompt wrap, results are **partial** and do not
constitute exhaustive coverage; initial wrong-seed run explicitly discarded.

## Files
- `scripts/01_exhaustive.py` (corrected K seeds; C++ full-hit call)
- `scripts/hit27.cpp` (source; binary removed)
- `outputs/01_exhaustive.json`, `02_archive_top.json`, `03_summary.json`,
  `checkpoint.json`, `run.log`
