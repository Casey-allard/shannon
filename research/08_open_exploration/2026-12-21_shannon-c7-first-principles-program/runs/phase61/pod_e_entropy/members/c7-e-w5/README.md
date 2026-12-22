# c7-e-w5 — Phase 61: D153 baseline and all66/all288 verified; w2 permutation candidate is a NEW n12 Rφ record .5642481330892415 (independent rank4/hitting0/D153)

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-242`. **Harness PASS 4/4** (`outputs/ptc_phase61_report.json/.txt`).

## Baseline D153 verified
K rows `[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]`: **rank4**, pivots [0,1,2,3], **hitting bad0/2400**, **D=153**, Z3.241831803465, Ea4.034708077850, target2.375888712211; **R2=.343297148990822**, **Rφ=.565016543052447**, RJ=.257369186785611, Rfull=−.147573449896414. Matches new D153 record.

## All66 swaps / all288 edits — coverage exact
- **All66 coordinate swaps:** all rank4, D153, hitting bad0; exact Rφ/R2/RJ/Rfull evaluated; **minimum Rφ = baseline `.565016543052447` at pair [3,6]**; max .747123843...; **below baseline count 0**. (Order-dependent R2/Rφ/RJ; Rfull constant.)
- **All288 single-entry edits** (4×12×6): **rankfail 0, hitfail 183, feasible 105**; all105 feasible evaluated exact; **best equals baseline `.565016543052447` at edit [0,0,6→? val6]** (raw edits; many yield same rowspace/order effect); **below baseline count0**; no Rφ≤0.
- **w2 counts match:** all66 count66,minRφ baseline at [3,6]; edits raw total288/rankfail0/hitfail183/feasible105,unique105; 2740 unique orders,10.32s.

## NEW n12 record verified — w2 permutation candidate
w2 SA best: **order π=[0,1,2,4,5,8,6,9,7,10,11,3]** of D153 RREF. Equivalent RREF rows (lead):
`[[1,0,0,4,0,0,5,0,2,0,1,6],[0,1,0,2,0,0,0,2,1,0,4,5],[0,0,1,0,2,0,0,0,2,3,0,0],[0,0,0,0,0,1,4,0,0,0,0,5]]`.
**Independent exact recompute (own evaluator): rank4, hitting bad0/2400, D=153, Rφ=.564248133089245, R2=.339274190788822, RJ=.255703781954241, Rfull=−.147573449896414.** Matches w2 reported `Rφ .5642481330892415,R2 .3392741907888168` to **3.55e−15 / 5.33e−15**. **Beats D153 baseline `.565016543052447` by `.000768409963` (~0.136%)**; remains **positive and above n9 `.429682791149`** by .134565; no Rφ≤0, no negative R2. This is an **order improvement** of the same D153 plane (D relabeled, Rfull unchanged), not a new subspace; it is the new best n12 tested record.

## Audit
- **w2 `01_d153_search.json`:** current file valid baseline/66/105 counts; flagged earlier invalid transient baseline R2≈4.85/Rφ≈4.967 is **superseded** by current corrected valid file; SA runs10×180 steps, unique orders2740; claimed new best independently verified exact as above. `below_record True`, `any_Rphi_le_0 False`. Correct.
- **w4 `D153_search.json` complete:** baseline valid; swaps66, edits105 (rankfail0,hitfail183); hill iters0 identity; SA1210 trials best identity; but its swap/edit reported min `.565023006027` is **+6.46e−6 above exact baseline** (φ-grid artifact), so w4 did not see the w2 order improvement and no new best in w4; `negative_Rphi=[]`,`below_record=[]`; no false lower claim.
- **w1:** output JSON absent at audit snapshot; pending/no candidate to audit.
- **w3:** theory only (01_D153_theory.json), no numerical candidate claim.

**Conclusion:** D153 baseline and neighborhoods audited; w2 order candidate `.564248133089245` independently validated as **new positive n12 Rφ record** (beats baseline, still > n9, not ≤0); w4 no lower; w1 pending. Stochastic/permutation finite, not global optimality proof; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase61_harness.py`.
