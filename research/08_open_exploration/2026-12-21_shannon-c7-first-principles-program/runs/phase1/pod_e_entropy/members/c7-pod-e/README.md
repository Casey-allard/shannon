# c7-pod-e — Phase 1 lead (entropy / global minimizers, TRMI & EOH)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-53` · **Phase:** 1
**Roster:** unchanged 6 (`c7-pod-e` + `c7-e-w1..w5`).

## What the lead did in Phase 1

1. Read `PHASE0_SYNTHESIS.md` + updated `PLAN.md`/`DIAGNOSIS.md`; claimed task-53;
   created `runs/phase1/pod_e_entropy/` with `PHASE1_BRIEF.md`; reactivated the five
   existing workers in one batch (no new agents).
2. Recorded the phase-1 correction to the phase-0 summary: at exact strict-local
   KKT S62/S65, **EOH fails but TRMI(1/8) holds**; only EOH is refuted by those
   local points.
3. Independent sharp-constant / interval census (`scripts/lead_phase1_sharp.py`,
   `outputs/lead_phase1_sharp.json`) reading phase-0 exact candidate data and
   scanning the exact n=1 phase-diagram branches:
   - n=1 exact global: TRMI window `[u1,0.6]` min ratio `0.3093796` at `s=u1`;
     EOH `[0.56,0.6]` min `0.6800359` at `.56`; extended `[u1,1)` minima
     `0.1664687` / `0.4812118` at `s_A=(sqrt5-1)/2`.
   - n=2 KKT window minima at s=3/5: TRMI `0.1636008`, EOH `0.4688713`.
   - n=3 p* at s=3/5: TRMI `0.1452883`, EOH `0.4521595` (overall candidate min).
4. Discovered/computed the **certified-global outside-window counterexample for
   both inequalities**: at the n=2 S13 crystal phase certified global by Stage 30
   (`s=.70,.75,.80,.85,.90,.95`), exact rational KKT (`m=1/(9+4/(1+s)^2)`) gives
   TRMI ratios `0.06071..0.06163 << 1/8` and EOH ratios `0.30190..0.30952 << 9/20`.
   Therefore both TRMI(1/8) and EOH(9/20) fail for every interval enlargement
   containing `s>=0.70`; the stated windows are essential. Independently
   recomputed exactly by w1 and w5.
5. Synthesized `PHASE1_RESULTS.md/json`, updated `BLOCKER.md` and `LEDGER.md`,
   `ROSTER.json`.

## Bottom line

No all-n proof of TRMI(1/8) or EOH(9/20) was obtained; no global counterexample
inside the stated windows at n=3/4 was found. Certified-global counterexamples
exist only outside the windows (n=2 crystal s>=.70, s=1 crystals). Global
optimality of n=2 (s<1) and n=3 p* is open (DNN exact floor `vartheta^{-n}`,
gaps 2.58%/3.71%). Missing lemmas M-TRMI* and M-EOH* are stated in root
`BLOCKER.md`. Corridor unchanged; no finite-only Theta claim.

## Files

- `scripts/lead_phase1_sharp.py`, `outputs/lead_phase1_sharp.json`.
- `submission.json`.
