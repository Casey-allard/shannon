# Pod S — POD_REPORT (Phase 33)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-168` |
| Phase | 33 — rigorous rational/interval enclosures for n9 G3/barG; 4-moment envelope |
| Write scope | `runs/phase33/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-33 finalized at lead's urgent request; interval certificate INCOMPLETE |

## Honest answer to lead
**No rigorous rational/interval certificate for G3 or barG was completed by finalization.** w1/w2/w3 processes were still running/no outputs saved when lead ordered finalization; w2 saved only `outputs/run.log` with partial exact-Fraction moment intervals; w1/w3 scripts only. w5 audit is early: **pass:false, audit_complete:false, core_checks_pass:true**. Therefore Phase32 numerical certificates (RJ+G3≈+.0062625, RJ+barG≈+.00628815) remain **numeric/conditional only, not interval-certified**.

## What is available
- **Certified exact u1 isolation (w5, exact Fraction):** P=x³−2x²−x+1, unique root in **[554958132087/10^12,554958132088/10^12]** width1e−12; P(a)>0,P(b)<0; P′<0,P″<0 on bracket; ±1 not rational roots ⇒ irreducible. Only rigorous enclosure completed; it encloses u1, not R2.
- **w2 partial moment intervals (run.log only; not final cert):** e.g. level1 μ∈[.20101580400465816,.20101580402602262], var∈[.004798711289450764,.004798711307691419], κ3∈[.00048069541680044285,.00048069543450458965], EC∈[.8197987732425004,.8197987732658023]; level0 μ∈[.43044940723631797,.4304494072595793]; level2 μ∈[.5101149406894425,.5101149408288543]; level3 μ∈[.20070692003454632,.2007069200558199]; level5 μ∈[.31355150166842366,.3135515016857906]. Narrow exact-Fraction intervals around known values; G3/ΣG3/r>0 evaluation unfinished; no rational endpoint certificate saved.
- **w4 numeric G4 (rounded inputs, not rigorous):** ΣG4=.027110549883269303; w4 rounded gap .027113359526384 (known numeric gap .027113328866837; diff~3.07e−8 input rounding); residual2.7789837e−6; **RJ+G4=.006287979783536301**; c_G4≈.000698664420 < c0=.000698973196 by~3.09e−7; slightly below numeric barG RJ+Σ=.006288146333. Per-level residuals level2 1.384e−6, level3 2.75e−10, level5 1.425e−6, level1 0. Dual quartic dense violation ≤~6.6e−8 numeric; rounded atoms/probs; **G4 does not reach c0 numerically**.
- **w4 numeric G5:** ΣG5=.027113359528806≈rounded atom gap; RJ+G5=.006290789429 matches actual R2 .006290758767 to ~3e−8 input rounding; five moments numerically pin 3-atom laws; dual quintic numeric; not rigorous/distribution-free.
- **Phase32 numeric baselines (float only):** G3 Σ=.027085087272,RJ+G3=.006262517172,c3≈.000695835; barG Σ=.027110716433,RJ+barG=.006288146333,c_bar≈.000698683; actual gap .027113328867,R2=.006290758767,c0=.000698973196; G2 L3 fails by .000944107. Not interval-certified.

## Gaps/blockers
No completed outward-rounded moment→log/exp→sum chain; no certified rational r>0 for RJ+G3 or RJ+barG; no certified c=r/9; w1/w2/w3 unfinished at abrupt finalization; w4 rounded inputs numeric; G4 fails to reach c0 numerically; G5 numeric only; no all-n/uniform proof; crystal-specific barG/G3; no R2≤0; no finite-only Θ claim; corridor unchanged.

Files: PHASE33_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_exact_field/ (script+fallback),
w2_g3_interval/ (scripts+partial run.log+fallback), w3_barG_interval/
(scripts+fallback), w4_4moment_envelope/ (numeric complete),
w5_phase33_audit/ (early audit pass:false).
