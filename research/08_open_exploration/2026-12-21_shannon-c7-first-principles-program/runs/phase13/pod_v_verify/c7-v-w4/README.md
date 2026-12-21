# c7-v-w4 — Phase-13 audit: Pod S m5/higher theta-tight quotients & Pod L m4 exact alpha closures

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-111`
Window 2026-12-21 17:01–17:12 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 11 candidates (`S13-01..S13-07`, `L13-01..L13-03`, `ALL13-01`) |
| [submission.md](submission.md) | full phase-13 audit report |
| `scripts/audit_m5_claims.py` | m5 theta table count + all14 ILS witnesses conflict-free check |
| `scripts/audit_m4_alpha.py` | m4 alpha witnesses + no16/kOptimal statuses audit |
| `outputs/` | captured stdout |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited Pod S/Pod L phase13; no theta-tightness proof; no `α(C7⁴)=108` misuse in verified exact per-graph results.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no Θ bound.

**Pod S:** exact m5 lines `2801`/admissible `2680`/14 orbits. w2 numeric Lovasz theta all14: **12 θ-tight target `57.42037978586719`**, non-tight only `(0,0,0,1,2)` θ=`36.517283269`=θ³ and `(0,0,1,1,3)` θ=`54.996518237`; dual gaps ≤`7.92e-10`; **w5 independently re-solved9/14, remaining5 w2-only**; θ′ m5 missing; exact algebraic θ open. α ILS lower witnesses sizes28–38: **all14 independently verified conflict-free**; exact α open, α/θ≤.7668. **Lift theorem proved one-way:** `Θ(C7)^m≥|H|Θ(Q_H)`, `α^H(C7^{mn})=|H|^nα(Q_H^n)`; if `θ(Q_H)=θ^m/|H|` and `Θ(Q_H)=θ` then `Θ(C7)=θ`; no theta-tightness. m6 d2: only `H3⊕H3` hits θ target27.21453, α=21 ratio.7716; `K49⊠C7²` ratio.9085 but θ11.0069 far below target. Screening negative.

**Pod L m4 exact per-graph α:** `(1,1,1,3)=15` (no16 kInfeasible148s + verified15 witness), `(1,1,1,2)=15` (no16 kInfeasible245s + verified15), `(1,1,2,2)=14` (w3 kOptimal14 + w1 no16 kInfeasible85s + verified14), `(0,1,2,3)=14` (w3 kOptimal14); prior `(1,1,2,3)=15`,`(0,0,1,2)=10`. Unresolved: `(0,1,1,2)` deg68 lower14, w4 ge15 timed out, upper17/16 ⇒ not exact; `(0,1,1,3)` deg74 14≤α≤15. **Never use α(C7⁴)=108 upper**; authority108≤α≤112 Lean114; per-graph MILPs independent. m4 θ: six Lovasz-tight17.307456, five θ′-tight; deg68 θ′=17.180196<θ; non-tight deg74 θ16.576864/θ′15.367. w2 alpha table stale; early lead kOptimal size343 invalid flagged. Pod S root present honest; w5 partial; Pod L root absent cutoff; Pod A absent. H3/closure unchanged; no Θ bound. See `submission.md`.
