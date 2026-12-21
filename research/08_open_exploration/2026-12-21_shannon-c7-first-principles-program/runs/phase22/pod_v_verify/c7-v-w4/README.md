# c7-v-w4 — Phase-22 audit: new valid B2≤R_J, K2/TK R2-only correction, wider searches negative, Handelman Phase21 numerical caveat

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-136`
Window 2026-12-21 18:23–18:28 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 8 candidates (`E22-01..04`, `S22-01..03`, `ALL22-01`) |
| [submission.md](submission.md) | full phase-22 audit report |
| `scripts/audit_moment_ordering.py` | independent B2/K2/TK vs R_J ordering audit |
| `outputs/audit_moment_ordering.out` | receipt |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase22; no Q_H² updates.** New valid mean-Taylor **`B2=Σ[z_i+z_i²/2]−target`**, `z_i=1−E C_i`, satisfies **`B2≤R_J`**; positive all16 tested **min H `+.0470507426`**; B1 fails H `−.037884`, quadratic mean-curvature `.084935` flips; B3 `.070388`, B4 `.077602`→RJ `.081251`. **Correction:** `K2=B2+½ΣVar=ΣE[(1−C)+(1−C)²/2]−target` and raw `TK` are valid **R2-only** lower bounds, **NOT R_J**; **K2>R_J in 9/15 w3 rows (13/19 w5)**: p1 `.220217>.2049999`, p2 `.265648>.2346965`, S62 `.250644>.2107446`, p* `.301609>.2527339`; variance cannot rescue RJ (H Var0); w1 old “RJ>=TK” stale; w3/root corrected. Wider RJ search 449pts+w1 min H `.0812512111`, no RJ≤0/no below-H; nonproduct n6 λ.8 RJ `.51496632`; analytic pointwise B2 term `h(p)<0 p>.75187`, deterministic rows z0 energy positive; no KKT/potential compensation proof; no negative counterexample. Pod S Q/Rfull broader search no Q<0/Rfull≤0/belowH; best H `.002224737470`; 8 hyperplane orbits+780 products positive lowest `.03989162`; numeric only. **Phase21 full586 Handelman Farkas numerical only, not exact certificate:** `ε_q~1.13e−5,ε_A~1.09e−11,||y||₁~108` comparable to margins; my Phase21 audit overstated valid/strict—corrected; no exact rational/no Q≥0 proof/no Q<0 counterexample. No Pod A/L/T; roots E/S present; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; `α(C7⁴)=108` never upper; corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no Θ bound. See `submission.md`.
