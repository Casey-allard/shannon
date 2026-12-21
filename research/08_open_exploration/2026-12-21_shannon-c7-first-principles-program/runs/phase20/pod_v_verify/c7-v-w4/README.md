# c7-v-w4 — Phase-20 audit: c_cap retracted, Bellman LP equivalence, harmonic V, NO SOS/Handelman certificate, tangent C0* local only

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-131`
Window 2026-12-21 18:09–18:15 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 7 candidates (`C20-01`, `E20-01..02`, `S20-01..03`, `ALL20-01`) |
| [submission.md](submission.md) | full phase-20 audit report |
| `scripts/audit_n6_mixture.py` | independent direct sparse n6 mixture C_full/R_full/pure H×H control |
| `outputs/audit_n6_mixture.out` | independent receipt |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase20.** **Corrections:** (1) **c_cap `.01914983` / Rfull `.11489899` for mixture `0.8H×H+0.2H2×H2` REFUTED** (p_y double-count); true `Cfull .199885639488`, `Lambda .341564751682`, `target 1.206808258269`, **`Rfull .403201620267`**, `Rfull/n .06720027>c_H .02708374`; c_cap retracted, H remains tightest tested; independent `audit_n6_mixture.out` matches corrected Pod E to1e-12. (2) Phase19 “no fixed C0 known-point obstruction” overstated; **C0*=.404881769889 passes known benchmarks incl uniform6 .0398916, p_outer .00222476**; my prior audit repeated it—corrected.

**Bellman:** finite-DAG equivalence valid: `W_A/W_B` harmonic; `V=W/ρ^{n−i}` gives `TV=ρ³V`; arbitrary super-solution root≤1 terminal≥1 equivalent to target, not shortcut; LP min root `=Eproduct/ρ^n`; roots A/B at cH all≤1 tested (p1 .837013, p1².700590, p2 .819230/.813225, p1³.586403, H1, Hdef.918173, uniform.131395, corrected mixture A.711868/B.786078); no strict low-degree V/uniform proof; V1 fails pointwise but harmonic fixes. **SOS/Handelman: NO actual certificate/LP/SDP/dual gap/PSD/rational; w1 586 orbit vars NOT assembled; w2 59,340 monomials/5.16M invariant vars not run; no Q<0 separation.** Tangent C0* local: known values positive, H tangent LP +2.5146266578>0 (HiGHS,res7e-13), rays/random/SLSQP/39 candidates positive; no global proof/B&B/Hessian. No Pod A/L/T; roots E/S present honest; w5 pass with gaps; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; `α(C7⁴)=108` never upper; corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no Θ bound. See `submission.md`.
