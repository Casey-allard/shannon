# c7-v-w4 — Phase-14 audit: Pod E sequential row-entropy wildcard & Pod S m=4 Q_H² code/upper claims

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-114`
Window 2026-12-21 17:24–17:30 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 15 candidates (`E14-01..E14-08`, `S14-01..S14-06`, `ALL14-01`) |
| [submission.md](submission.md) | full phase-14 audit report |
| `scripts/audit_sequential_phi.py` | independent sequential conditional rows + φ(C) enumeration |
| `scripts/audit_m4square_codes.py` | independent G baseline, α15 witness, product225, lift/cliques |
| `outputs/` | captured stdout |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited Pod E/Pod S phase14; no certified counterexample to the sequential entropy wildcard; no Q_H² code >225.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`. `α(C7⁴)=108` never used as upper (only `108≤α≤112`).

**Pod E:** sequential identity/definitions independently verified (p1/uniform/H match w1/w4 to ≤5e-16). φ(C) two-valued enumeration; `φ≥−lnC≥1−C`. 76+21 points all **Rphi>0**; minimum `Rphi=.15249066` at H n3 u1, `c=.05083022`; R2 `−lnC` min `.081251`, `c2=.0270837`; **`1−C` bound fails at H** `R1=−.037884`. Product/tensor additivity exact `Rphi=m·c>0`. Per-coordinate proof impossible (deterministic levels; g(p)<p ln1/s high p). **S65 w4 outlier wrong** (`m=.0287704456,Rphi=.42944103`) corrected to `m=.0287654725,Rphi=.43965000`. **Uniform positivity UNPROVED; no counterexample; conditional TRMI/Theta only.**

**Pod S:** `G=Q_(1,1,2,3)` α=15 exact; product A×A=225 conflict0 (my audit); H² lift49×225=11025 in C7^8; targets226→11074,248→12152 not reached. Finite ILS/row-fibre search no>225; exact **α(G²)∈[225,299] open**; θ=θ′=17.307456; θ(G²)=299.548, θ′(G²)=θ² via tensor ⇒ no Schrijver improvement; earlier w4 bug corrected, S_size typo81 flagged; rowfibre LP321.5625/MILP dual320 weak; inertia/Hoffman weak; private-neighbor sampled46 no gain; no product-optimal proof/theta-tightness. Pod E/S roots honest; w5 partial late outputs; no Θ bound. See `submission.md`.
