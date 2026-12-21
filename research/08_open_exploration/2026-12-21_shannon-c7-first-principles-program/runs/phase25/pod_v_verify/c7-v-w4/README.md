# c7-v-w4 — Phase-25 audit: slice-face REFUTED, no X-slice identity/amortized induction, level1 P2 SOS numerically infeasible no cert, d5/module2 pending

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-145`
Window 2026-12-21 18:41–18:45 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E25-01..02`, `S25-01..03`, `ALL25-01`) |
| [submission.md](submission.md) | full phase-25 audit report |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase25; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

**Pod E — slice-face REFUTED:** H n3 all7 first+7 last slices are uniform affine lines in F7² (nonface **crystals `R_J=R2=Rφ=0`**, energy `1/7=.142857` vs face `θ^{−2}=.090852`, residual `.05201`); p2 all7 slices nonface supports2–4 energies `.448–.680` vs `.301417`, slice RJ `[.185725,0,.041478,.041478,0,.185725,.399924]`; S62/S65/p* 0/7 face; Hdef/S20 nonface; H×H slice `line⊗H` n5 `R_J=.081251`; `H^m` slice `(m−1)*.081251`; only products/uniform slices face. **No X-slice identity:** chain rule residual≤`6.66e−16` but suffix conditional is Y-row-weighted `p_yzW`; weighted slice R_J below parent H `0 vs .081251`, p2 `.120482 vs .234697` (w3/w4 authoritative; w2 `.110084` differs), S62 `.134870/.210745`, S65 `.146831/.232442`, p* `.167577/.252734`, uniform `1.407199 vs 2.110798`; naive gaps negative p2 `−.073006`, H `−.300025`, S62 `−.104051`, S65 `−.103813`, p* `−.032707`, Hdef `−.308208`, S20 `−.052540`; H energy excess `.052` far below `.300` deficit; candidate `RJ≥Σw slice` held10 tested but no lower bound on slice sum; H×H per-n deficit `2c_H=.054167`; B1 mixing negative H `−.037884` while slices0, B2 `+.047051`; **no amortized mixing/Y-prefix potential/all-n proof; no counterexample.**

**Pod S P2 higher-degree:** corrected level1 SOS SDP **CLARABEL infeasible145.6s, SCS infeasible25.3s; no Gram/dual/Farkas saved** (numerical only not rigorous proof/no Q<0). w3 alt check w1/w4 arrays agree `L` diff `2.06e−11`, A diff0, poly identity max error `1.79e−13`; tangent Hessian at sampled vertices all negative (`−66.51..−3.765`) concave evidence only. d5 orbits `7639` cols cumulative `8532`, d6 `67224` cumulative `75756`; **d5 LP/module2 scripts no outputs/solver at cutoff; w5 pass=false pending**; no Q<0/no global proof/no certificate. Pod E root honest, w5 PTC PASS, w2 weighted discrepancy flagged; Pod S root absent cutoff18:44:25; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
