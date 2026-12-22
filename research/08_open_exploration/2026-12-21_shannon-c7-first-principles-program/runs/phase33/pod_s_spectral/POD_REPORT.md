# Pod S — POD_REPORT (Phase 33)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-168` |
| Phase | 33 — rigorous rational/interval enclosures for n9 G3/barG; 4-moment envelope |
| Write scope | `runs/phase33/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-33 finalized; rigorous G3 interval certificate COMPLETED (w2); barG interval NOT completed; G4 numeric below c0 |

## Honest answer to lead
**YES — a rigorous rational/interval G3 certificate WAS completed by w2** (outputs saved; `w2_g3_interval/outputs/01_interval_certificate.json`, `02_certificate_summary.json`), and w1 completed exact field/moment interval infrastructure. **barG interval certificate was NOT completed** (w3 float validation only). **G4 numeric does not reach c0.** w5 audit remains early pass:false (predates w2/w1 final outputs).

## Rigorous G3 interval certificate (w2)
Fraction endpoints outward-rounded to 1e−18; sqrt integer isqrt; exp degree12 Taylor + explicit remainder; log atanh degree8/14 + rational tail; u1 exact bracket; exact symbolic D39 prefix polynomials; branch checks p∈(0,1),0<a<b<ln3 passed for i1,i2,i3,i5; deterministic others0; Hermite remainder q≤e^{−y}.
- R_J∈[−10411285105312423/500000000000000000,−650705299493459/31250000000000000]=[−.020822570210624846,−.02082256958379069].
- **ΣG3∈[13542444418985231/500000000000000000,27085285701556239/1000000000000000000]=[.027084888837970462,.027085285701556237]**.
- actual gaps∈[.027113328609244265,.02711332901311886]; ΣG3−actual∈[−2.8440175e−5,−2.8030126e−5]<0 rigorous loss.
- **r=R_J+ΣG3∈[r_lo,r_hi], r_lo=391394914209101/62500000000000000=.006262318627345616, r_hi=6262716117765551/1000000000000000000=.006262716117765551.**
- **c3=r/9∈[c3_lo,c3_hi], c3_lo=391394914209101/562500000000000000=.0006958131808161795, c3_hi=6262716117765551/9000000000000000000=.0006958573464183945.**
- **R2≥r_lo=.006262318627345616>0 rigorously certified.** c0=.0006989731963447839; c3_lo<c0 shortfall3.1600155286043333e−6; full baseline R2/c0 NOT certified.
- Per-level G3 intervals i1[.002319417899,.002319455513],i2[.017264675178,.017264849800],i3[.000726439925,.000726601771],i5[.006774355835,.006774378618].
w1 exact field completed: u1 isolated exact bisection width7.89e−33 p(lo)>0>p(hi),p′<0; exact Q[u]/(u³−2u²−u+1) atoms/probs; Fraction ln atanh N90 tail/exp Taylor remainder; moment intervals widths~1e−28; outputs 01_exact_moments.json/summary.json.

## barG (w3): float only, no interval certificate
D39 weight counts{0:1,2:1,3:2,4:7,5:10,6:10,7:5,8:2,9:1}; float ΣbarG=.027110716433222493,Σg=.027113328866835512,RJ+ΣbarG=.006288146333490507>0,c_float=.000698682925943390; residual level4 support2 2.6124e−6 (mass.463994162,μ.241175972,v8.5720219e−5,G3.7072999e−5). Fraction interval code incomplete/no output; no r_bar/c_bar rational certificate. Numeric barG margin .006288146333>w2 rigorous G3 r_lo .006262318627 but un-certified.

## G4/G5 (w4): numeric only
G4 Σ=.027110549883269303 (rounded atom inputs; rounded gap .027113359526384 vs known .027113328866837 diff~3.07e−8); residual2.7789837e−6; **RJ+G4=.006287979783536301; c_G4≈.000698664420<c0=.000698973196 shortfall~3.09e−7; does NOT reach c0**; slightly below numeric barG. Per-level residuals level1 0,level2 1.384e−6,level3 2.75e−10,level5 1.425e−6. Dual quartic dense violation≤6.6e−8; rounded inputs/no rational cert. G5 numeric Σ=.027113359528806≈rounded atom gap; RJ+G5=.006290789429 matches actual R2 to input rounding~3e−8; numerically pins 3-atom laws; dual quintic numeric; not rigorous/distribution-free.

## Audit/open
w5 early audit pass:false,audit_complete:false,core_checks_pass:true; verified exact u1/baseline values; predates w2/w1 outputs/w4 JSON; no final audit of w2 rational certificate. No all-n/uniform proof; certificate conditional on finite baseline exact atoms/moments; barG/G3 crystal-specific; no R2≤0; no finite-only Θ claim; corridor unchanged.

Files: PHASE33_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/; w1_exact_field/ (complete exact intervals),
w2_g3_interval/ (rigorous G3 certificate), w3_barG_interval/ (partial float),
w4_4moment_envelope/ (numeric G4/G5), w5_phase33_audit/ (early pass:false).
