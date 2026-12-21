# c7-v-w4 — Phase-21 audit: full 586-orbit degree≤3 Handelman LP INFEASIBLE (Farkas independently verified); no certificate/no Q<0 counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-133`
Window 2026-12-21 18:16–18:21 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`S21-01..05`, `ALL21-01`) |
| [submission.md](submission.md) | full phase-21 audit report |
| `scripts/audit_handelman586_farkas.py`, `audit_farkas_rounded.py` | independent Farkas verification |
| `outputs/` | receipts |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase21; no complete proof of Q_C0*≥0 or uniform entropy bound.** **Main result:** full **586-orbit degree≤3 Handelman orbit-sum LP** for `Q_C0*` is **INFEASIBLE on sampled P3 points**. I independently verified Farkas: A140×586, q140>0; raw y `min A^Ty=−8.673617e−19`, **`q·y=−.001307884884<0`**; rounded y/1000 `min A^Ty=+1.184395179e−9>0`, `q·y=−.001223983704<0`, |y|≤1. Hence no c≥0 degree≤3 orbit-sum identity matches Q_C0* on samples ⇒ **no global degree≤3 Handelman certificate in this ansatz**. w1 independent M180 rank137 infeasible Farkas `min_bTy=−.0028355548`; w5 updated **pass true, audit complete, discrepancies[]**, numerical/float64 caveat explicit. **NOT a counterexample Q<0 and NOT a proof Q≥0**; failure of sufficient certificate only; no exact rational/algebraic interval.

Restricted41 w1 LP infeasible (dual_error, no Farkas persisted); degree2 22-var w2 LP infeasible Farkas `q·y=−.869527`, sampled only. Orbit counts degrees0..3 `[1,1,20,564]=586`, rank137; w4 signed LS residual `7.3e−14` but mixed signs −209..+195 not certificate; minimax residual `2.18e−5`. SLSQP H `Q=.002224761133` / uniform `.85671836349`, no Q<0/separation/counterexample. No feasible SOS/Handelman cert/exact dual gap. Only Pod S/V phase21; no Pod E/A/L/T; root Pod S absent cutoff18:19:54; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; `α(C7⁴)=108` never upper; corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no Θ bound. See `submission.md`.
