# c7-pod-e — Phase 8 lead (entropy-gap lemma H(p)>=(17/16)L_n)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-88` · **Phase:** 8 (goal round 7)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-88; read PHASE7_SYNTHESIS; created phase-8 dir +
   `PHASE8_BRIEF.md`; reactivated same five workers on the entropy-gap lemma.
2. Verified exact reductions: `I_q<=L_n` ⇒ `H>=(17/16)L_n` ⇒ `nDelta>=L_n/16
   >=I_q/16` ⇒ TRMI(1/16) ⇒ Phase-7 conditional `Theta<=3.3141480544`;
   `H>=H2=L_n+ln(1/q_x)`, so `H2>=(17/16)L_n` ⇔ `q_x<=m_n^{1/16}` ⇔
   `||p||^2<=m_n^{17/16}`; constant `H>=(17/16)n ln theta=1.27421575 n`
   suffices; `H>=(2/3)n ln7=1.29727343 n` stronger and gives TRMI(beta0)
   `beta0=.0817265570919272`; any `H>=L_n+c n` gives beta `<=c/ln theta`,
   beta=1/16 needs `c>=.07495386797`.
3. Compiled candidate margins: tightest u1 hyperplane n=3 `H=H2=ln49`,
   `L=3ln theta`, gap17 `.06917303`, norm margin `.00146167`, qx margin
   `.05337606`; H×H n=6 gap17 `.13834606`, gap23 0; all known window candidates
   pass, outside n2 crystal s=.7 fails (`gap17 −.004812`, gap23 `−.112817`,
   norm/qx fail); H deformation s=.6 non-global KKT saturates H/H2 floors but
   fails TRMI(1/8).
4. Synthesized `PHASE8_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase8_summary.json`.

## Outcome

- **No proof of H>=(17/16)L_n or H>=(2/3)n ln7** for all window global
  minimizers; no certified-global violation. Tightest u1 hyperplane; u1-face H2
  floor `||p||^2<=7^{-2n/3}` is u1-only; nonlinear face and s>u1 global
  minimizers remain open.
- Searches negative: w2 u1 face n=1 all7 vertices, n2 400 LP vertices, n3 357
  points, n4 40 sampled hyperplanes+80,207 products, n5 hyperplanes; w4 global
  n3 FISTA search no lower entropy; pH tie at .5552/.5560 was artifact (direct
  p1⊗p2 lower by 1.699e-6); w3 n=1 face exact pass; w5 PTC PASS 5/5.
- Any proof would yield conditional `Theta<=3.3141480544` via beta=1/16 (and
  any positive beta would give Theta<theta); still conditional/unproved.
  Corridor unchanged; EOH out of scope.

## Files

`README.md`, `submission.json`, `outputs/lead_phase8_summary.json`.
Root deliverables: `PHASE8_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE8_BRIEF.md`.
