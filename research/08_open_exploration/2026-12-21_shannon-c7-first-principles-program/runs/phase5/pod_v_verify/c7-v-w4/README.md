# c7-v-w4 — Phase-5 audit: H3 constant for rho2 (Pod S) and G_p lower bounds (Pod A)

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-77`
Window 2026-12-21 15:13–15:22 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 16 candidates (`S5-01..S5-09`, `A5-01..A5-06`, `ALL5-01`): claims, laws, exact checks, verdicts, gaps |
| [submission.md](submission.md) | full phase-5 audit report |
| `scripts/audit_h3.py` | 21-set, exact C bounds vs theta(Q)/4, rho2(Q) dual provenance |
| `scripts/audit_paley13.py` | independent MILP α(P13)=3, α(P13²)=13 for strongest C lower bound |
| `scripts/audit_gp.py` | p*=0.12381820485 threshold arithmetic; pinching inequality truncated retest |
| `outputs/` | captured stdout of all checks |

## FINAL ANSWER
**No complete proof exists in audited Pod S/Pod A material; corridor unchanged**
`3.2588407547461085 < Theta(C7) <= 3.3176672073940954`.

**H3 universal constant C remains OPEN.** No upper bound on C is proved or even
numerically claimed; only size-dependent `C(G,H)<=min(|G|,|H|)` (w3) is proved.
**`C<1.3041886882` is NOT proven** — it was the Phase-4 conditional hypothesis, not
an upper bound, and is now **numerically excluded**: exact 21-set in Q² gives
`C>=21/rho2(Q)² >= 21/4.006566105809835² = 1.30820157991 > theta(Q)/4 = 1.30418868819`
(exact arithmetic; `rho2(Q)<=4.0065661` is a NUMERICAL rounded-dual upper, float PSD
margin 8.24e-6, not exact rational; if rho2(Q)=4 then C≥21/16=1.3125). Exact fallback
disjunction: `[rho2(Q)>=4.0128]` or `[C<theta(Q)/4 fails]` remains formally unresolved.
`C=5/4` dead numerically. **C5 exact calibration C≥5/4.** **Paley13**: I independently
verified `alpha(P13)=3`, `alpha(P13²)=13` by MILP; `rho2(P13²)=13` exact sandwich,
`rho2(P13)≈3.00000000006` SCS numeric ⇒ `C≥13/9≈1.44444` (conservative 3.01 ⇒1.43486),
strongest numerical lower bound. No unbounded-ratio family; no C upper.

**Closure:** constant H3 ⇒ `rho2(G^n)<=C^{n−1}rho2(G)^n`, `Theta(G)<=C rho2(G)` all G,
`C>=sup_G Theta(G)/rho2(G)`. With `C>=1.3082`, `F2(Q)<=C rho2(Q)` gives `4C>=5.2328>
theta(Q)=5.21675`, so H3 no longer yields `F2(Q)<theta(Q)`; Phase-4 route dead
practically/numerically. H3 larger C open.

**Pod A G_p:** block identity `G_p(C7)>=7^p` closes `p>=log7θ=.6162986961`. Pinching
DP (Rotfel'd–Thompson) improves to `G_p(C7)>=theta` for **p>=p*=.12381820485186351**,
`p*=log2((sqrt(25+8θ)−5)/2)`, witness partition K2⊔2K1 vs independent3; only
`0<p<p*` open. No `G_p<theta` strict point; no Theta bound. **w5 naive “violation:
True” for pinching is a false positive** from float ~1e-16 singular values raised to
p<1; thresholded retest max ratio ≤.999999; pinching stands (rank-sharpened candidate
constant false is separate). No new fractional Haemers/Q_H upper<θ; no finite-only
Theta overclaim. Pod A root PHASE5_RESULTS appeared 15:20 EST and was read; consistent, no overclaim. See `submission.md`.
