# Phase 78 synthesis — D7721 record holds; fake shear candidates refuted

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-78 ledger: 34 candidate entries, **0 solution claims**.

## Current records hold

Deep Pod E/Pod S searches around n21 D7721 `.9468978101681209–.1683643`
found no genuine lower value and no R_phi≤0.  Current n21 D7721 and
n24 `1.0993884731214152–.121775` (D23163) stand.

Pod S w2 found an order-only R_phi rounding tie; its R2 is genuinely
lower by `.000356448987` (`.603222558210` vs `.603579007197`), but RJ is
higher by `.00158834`, so it is a secondary R2/RJ trade-off, not a
record.  Another secondary best-R2 order has R2 `.344581400832`
(positive) and RJ `.191629040819`, but R_phi `1.041579160400` — much
worse, not a record and not negative R2.

## Refuted fake shear “improvements”

Pod E w3 reported 1,251 feasible shears with apparent R_phi values
`.615–.821`, negative RJ and tiny R2.  Its own file had
`all_checks_ok=False` and failed `D_transport_MITM_checks`.  Pod V
rebuilt the four best claimed shears from the baseline and full-kernel
evaluated them: three are baseline-equivalent D7721 codes with
R_phi `.946897810168` and positive R2, not the claimed `.615/.704/.693`
or `.1188`; the fourth has true R_phi `1.138042341231`, worse than
baseline.  These are invalid D-transport artifacts and must not be
used as records, negative-R2 witnesses, or lower-bound evidence.

Pod E w2’s “strictly better” labels were Decimal60 rounding ties to
baseline (Decimal70 identical), not genuine improvements.  No
R_phi≤0, no negative R2 at records, no global/all-n proof; R_phi remains
the sole live positive entropy relaxation.
