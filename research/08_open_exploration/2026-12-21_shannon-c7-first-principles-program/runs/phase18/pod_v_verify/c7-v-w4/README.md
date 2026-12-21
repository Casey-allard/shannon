# c7-v-w4 — Phase-18 audit: R_full validity correction, R_J/R_full direct searches, Q_H² carried

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-125`
Window 2026-12-21 17:54–17:58 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`C18-01`, `E18-01..02`, `S18-01..02`, `ALL18-01`) |
| [submission.md](submission.md) | full phase-18 audit report |
| `scripts/audit_rfull_valid.py` | independent R_full proof values/sign correction |
| `outputs/audit_rfull_valid.out` | receipt |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase18.** **Correction:** `R_full=−ln C_full−target` **is a valid lower bound `R_full≤H−L`** via `H(K_x)≥−lnC_x` (Rényi-2) and Jensen `E[−lnC_x]≥−lnE[C_x]=−lnC_full`. `R_full`/`R2` **unordered**; earlier arbitrary-joint sign reversed (`R2−R_full=+.056048`). My Phase17 audit/root mislabeled R_full empirical — corrected here. `R_J` valid Jensen `≤R2`. Direct searches: all `R_J/R_full` positive; **min `.0812512111` at H u1** (`c=.02708374`); p1 `.20499990`; p2 `RJ .23469653, Rfull .26091468`; H×H `.16250242`; uniform `.70359941/1.40719882/2.11079823`; no `RJ≤0`/`Rfull≤0`; no lower point; n6 H×H+mixtures above baseline. Pod S SLSQP near H `R_J .081251211036` (5e-11 numeric tolerance), ray slopes positive; random vertices/mixtures above H; w5 independent audit PASS. No uniform proof; no counterexample; roots Pod E/S absent cutoff; no Pod A/L; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; `α(C7⁴)=108` never upper; corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no Θ bound. See `submission.md`.
