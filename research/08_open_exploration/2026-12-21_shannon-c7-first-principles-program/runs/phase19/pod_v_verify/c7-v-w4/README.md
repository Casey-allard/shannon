# c7-v-w4 — Phase-19 audit: Bellman V=1 refuted pointwise, canonical super-solution equivalence, tangent cubic C0/SOS

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-128`
Window 2026-12-21 18:03–18:07 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 7 candidates (`E19-01..03`, `S19-01..03`, `ALL19-01`) |
| [submission.md](submission.md) | full phase-19 audit report |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase19.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Pods E/S/V only; no Pod A/L/T; E/S roots absent cutoff.

**Bellman (Pod E):** **V=1 contraction refuted pointwise:** p1 future-all5 prefixes `C=1`, `M=1` vs `ρ³=.6096729`, ratio **1.6402238**; positive-probability triple at p1³ prob `.027384`, count>1=7/prob.1591; V1 fails p1³,p1⊗p2,p2,p*,S20,S62,S65 etc; K-path fails H/Hdef/H×H ratio1.26776. Only V1 pointwise; root averages positive; no R_full≤0/Θ counterexample. **Canonical equivalence:** `W_A=E[remaining∏C]`, `W_B=E[remaining∏q]` eigenvalue1; scaled `V=W/ρ^{n−i}` gives `T V=ρ³V`; root `V=W(root)/ρ^n≤1` iff target; any super-solution terminal≥1 root≤1 equivalent to bound, not shortcut. A (E Z) vs B (C_full) roots differ p2 etc; no proof/no counterexample.

**Tangent cubic (Pod S):** `R_full≥L_C0=1−lnC0−C_full/C0−T` valid equality C=C0; correct scaled `Q_correct=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a`; assigned formula mis-normalized, w2 README stale but numerics normalized. H interval `[.40290885,.90558964]`; five-point intersection `[.40290885,.40582437]`, `C0*=.40488175`, minL `.00222474>0` finite only; n6 uniform6 C `.00228768` & p_outer `.01753829` intervals disjoint ⇒ no universal C0; w2 **NO SOS/moment certificate**; finite P3 scans Q>0/no Rfull≤0. V1 Bellman & tangent routes finite/open; no Θ bound. See `submission.md`.
