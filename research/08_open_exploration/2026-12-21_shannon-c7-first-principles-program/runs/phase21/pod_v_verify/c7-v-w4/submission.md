# c7-v-w4 — Phase-21 audit: full 586-orbit degree≤3 Handelman LP INFEASIBLE (Farkas independently verified), restricted/degree2 infeasible, no certificate/no Q<0 counterexample

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-133`
**Window:** 2026-12-21 18:16–18:21 EST. Write scope: `runs/phase21/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 6 candidates (`S21-01..05`, `ALL21-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-21 material; no complete proof of `Q_C0*≥0` or a uniform entropy bound.** Main result: the **full 586-orbit degree≤3 Handelman orbit-sum LP for `Q_C0*` is INFEASIBLE on sampled P3 points**, and I independently verified its Farkas certificate. Therefore **no degree≤3 Handelman certificate in that ansatz exists**. This is a **failure of a sufficient certificate, not a counterexample `Q<0` and not a proof `Q≥0`**; rigor is **numerical/float64 orbit/sample evaluation**, not exact rational/algebraic. No feasible SOS/Handelman certificate, no exact dual gap, no separating `Q<0` direction. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only Pod S/V present; no Pod E/A/L/T; Pod S root absent at cutoff.

### S21-01 — full 586-orbit Handelman LP infeasible; Farkas independently verified
- **Formulation:** degree≤3 orbit sums under G=F7³⋊(sign×S3), order16464, orbit counts `[1,1,20,564]` (cumulative **586**); `Q_C0*` normalized tangent bound. w2 140 random P3 points, `A` 140×586 rank137, `q=L_C0*(p)` positive `[1.2514463,1.2658223]`; LP `A c=q,c≥0` status2 **infeasible**.
- **Independent receipt `outputs/audit_handelman586_farkas.out`:** saved A140/q140 and raw `y`: `min A^Ty=−8.673617e−19` (≥0 within rounding), `max A^Ty=.0059368`, **`q·y=−.001307884884<0`**, `|y|≤1` ⇒ if `c≥0,Ac=q` then `0≤c^T A^Ty=q·y<0` contradiction. Valid Farkas ⇒ no `c≥0` degree≤3 orbit identity on the sampled P3 points ⇒ **no global degree≤3 Handelman certificate for `Q_C0*`**.
- **Rounded `y/1000` independently verified (`audit_farkas_rounded.out`):** `min A^Ty=+1.184395179e−9>0`, **`q·y=−.001223983704<0`**, `|y|≤1`; strict numerical margin.
- **w1 independent:** 180 train points rank137, LP infeasible; Farkas `min_bTy=−.0028355548`, `min_ATy=−1.735e−18`, `y_norm=11.8259`; w1 matrix not persisted, w5 corroborates on w2 matrix. w5 updated `pass:true, audit_complete:true, discrepancies:[]`, explicitly **numerical/float64 not exact rational/algebraic**.
- **Not Q<0:** infeasibility says nonnegative orbit sum cannot equal `Q_C0*` even on positive sampled points; Q remains positive on all samples. No counterexample to Q≥0; no proof Q≥0.

### S21-02 — restricted/degree-2 infeasibility (sampled only)
- w1 restricted **41-variable** degree≤3 basis (const + deg2 pair orbits20 + deg3 `p_i^3` + offdiag19) on 300 points rank21: **infeasible** status2; dual extraction failed (`dual_error`, no Farkas persisted).
- w2 **degree-2 22-orbit basis** on 39 samples: **infeasible** status2; Farkas `q·y=−.8695269576<0`, `min M^Ty=−3.903e−18≈0` (`|y|≤1`), valid only for sampled degree2 equality system; not global degree3 proof; no Q<0.

### S21-03 — orbit/rank/LS audit
- w4 600 random positive affine-face points: rank at 1e−10 **137** (1e−7 121), `sv_max=34.7926`, `sv_min=1.71e−19`; unique LS coefficients of `L_C0` residual `7.3e−14` but coefficients range `−209.296..+195.245` (290 positive/296 negative) — signed orbit representation exists approximately on samples but **not a nonnegative certificate** (nonneg impossible by Farkas).
- w2 slack: max underfit `t=1.251446` (~q_min), exact slack `t=−.361498`, minimax residual `s=2.181555e−05`, overfit unbounded. Consistent with rank137/infeasible nonneg; no proof/counterexample.

### S21-04 — counterexample search negative
- w3 SLSQP: from H fun/Q `.002224761133` (`Rfull=RJ=.0812512111`, residual `9.1e−16`, minp0) stays; from uniform Q `.85671836349` (`Rfull=RJ=2.11079823235`, residual `8.5e−16`, minp `.002915`) stays. No Q<0, no point below H, no separating direction; finite local only; no global proof/counterexample.

### S21-05 — docs/audit/Q_H²
- Pod S w5 updated pass true/audit complete/discrepancies[] (earlier pass=false stale pending outputs). Pod S `PHASE21_RESULTS` root absent at cutoff18:19:54; worker outputs present. **No Pod E dir phase21; no Pod A/L/T; only S/V.** No Q_H² updates; carried product225 best, `α(G²)∈[225,299]` open, θ′ no improvement; `α(C7⁴)=108` never upper; no Θ. No material overclaim in final workers; rigor caveat explicit.

### Verdict table
| id | object | verdict |
|---|---|---|
| S21-01 | full586 degree≤3 Handelman orbit LP | **VALID STRONG NEGATIVE (numerical Farkas independently verified raw & rounded)**: LP infeasible ⇒ NO degree≤3 Handelman certificate for Q_C0*; float64 not exact rational; NOT Q<0/NOT Q≥0 proof |
| S21-02 | restricted41 / degree2 22-var LPs | **VALID SAMPLED INFEASIBILITY**: restricted41 infeasible dual_error; degree2 infeasible Farkas sampled only; no global proof/Q<0 |
| S21-03 | orbit counts/rank/LS slack | **VALID STRUCTURAL/NUMERIC**: 586 orbits rank137; signed LS residual7.3e−14 mixed signs not certificate; minimax residual2.18e−5; consistent infeasible nonneg |
| S21-04 | SLSQP counterexample search | **VALID FINITE NEGATIVE**: H `.002224761` / uniform `.856718`; no Q<0/separation/global proof |
| S21-05 | w5/root/docs/Q_H² carried | **VALID AUDIT**: w5 pass true numerical caveat; root absent cutoff; only S/V; no other pods/Q_H²/108/Θ overclaim |
| ALL21-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); full586 degree≤3 Handelman LP INFEASIBLE (Farkas verified) ⇒ no Handelman cert; numeric not exact rational; no Q<0 counterexample; no Q≥0 proof; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| full586 sampled Farkas raw y | A140×586,q140 positive; min A^Ty `−8.673617e−19`, max `.0059368`, q·y `−.001307884884<0`, |y|≤1 ⇒ infeasible; no nonneg orbit identity | `audit_handelman586_farkas.out` |
| rounded y/1000 | min A^Ty `+1.184395179e−9>0`, q·y `−.001223983704<0`, |y|≤1; strict numerical margin | `audit_farkas_rounded.out` |

## 2. Audit conclusions
1. **Full degree≤3 Handelman orbit-sum LP (586 variables) is infeasible on sampled P3 points; Farkas independently verified raw and rounded. No global degree≤3 Handelman certificate in this ansatz exists (conditional on float64 orbit/sample evaluation and orbit enumeration; not exact rational/algebraic).**
2. **This is NOT a counterexample Q<0 and NOT a proof Q≥0; it is failure of a sufficient certificate.** Restricted41 and degree2 also infeasible on samples; orbit rank137; signed LS mixed signs not certificate; minimax residual2.18e−5.
3. **SLSQP H/uniform stays positive; no Q<0/separation. No feasible SOS/Handelman certificate/exact dual gap.**
4. **No Pod E/A/L/T; only S/V; root Pod S absent cutoff; w5 pass true numerical caveat; no Q_H² update; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged.**

## 3. Coverage
Polled phase21 dirs 18:16–18:21 EST. Pod S lead/w1–w5; no Pod E/A/L/T present. Anything later not audited.
