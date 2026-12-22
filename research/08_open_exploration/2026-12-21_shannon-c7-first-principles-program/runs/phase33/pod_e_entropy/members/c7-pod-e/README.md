# c7-pod-e — Phase 33 lead (neither barG nor G3 distribution-free/all-n positive; barG worst-case=G2 short .000944; G3 local n9 margin .006262482274)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-167` · **Phase:** 33 (goal round 32)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`. Corridor unchanged; no unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-167; created phase-33 dir + `PHASE33_BRIEF.md`; reactivated same five workers on distribution-free/all-n support/moment envelope.
2. w1/w3 obstruction: barG worst-case=base G2 exactly (all prefixes support class s=3; any Y∈(0,ln3) realizable by q=(1−2t,t,t)); ΣG2 .019878462866, R_J+ −.000944107234<0 short .000944107234. Actual n9 barG .027110716433/R_J+.006288146333 crystal-specific mixed support classes.
3. w2/w3 G3: moment-dependent not distribution-free positive (constant Y g=G3=0); n9 raw Σ .02708508727192; conservative adj .0270850523742066 w2/RJ+ .00626248227448 (uniform adj RJ+.0062624771718), c3 .000695831364; all7 crystals pass conservative, n15 level10 nodes outside [0,ln3] G2 fallback flagged.
4. w4 original SLSQP OverflowError exp(v/d); salvage docs/adversarial_summary present, no minimizer table. w5 PTC PASS2/2 docs present independently confirms w1–w3, flags w4 partial. w1–w5 docs all present.
5. Synthesized PHASE33_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase33_summary.json.

## Outcome

- **Neither barG nor G3 can be made distribution-free/all-n positive with current info. Obstruction quantified; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound.**
- Missing distribution-free support/moment inequality universal positive margin/c n; KKT/crystal moment bounds; interval cert.

## Files

`README.md`, `submission.json`, `outputs/lead_phase33_summary.json`.
Root: `PHASE33_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE33_BRIEF.md`.
