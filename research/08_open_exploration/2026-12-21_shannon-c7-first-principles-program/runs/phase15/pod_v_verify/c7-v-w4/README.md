# c7-v-w4 — Phase-15 audit: support-size bound refuted; root correction/stale docs; Rphi/Q_H² carried status

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-116`
Window 2026-12-21 17:32–17:37 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`V15-01..V15-04`, `ALL15-01`) |
| [submission.md](submission.md) | full phase-15 audit report |
| `scripts/audit_support_bound.py` | independent synthetic + HxH global support-bound counterexample verification |
| `outputs/` | captured stdout |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited Phase15 material; the new support-size bound `H(Y|X)≥E[L(a)]` is REFUTED (direction error).** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no Θ bound. `α(C7⁴)=108` never upper.

**Counterexamples (independently verified):**
- Synthetic n3: X const, a uniform{0,1,2}, Y deterministic: `E L=1.425555373 > H(Y|X)=ln3=1.098612289`.
- Actual global minimizer `H⊗H` n6 at u1: `E L=2.196964795 > H(Y|X)=1.488143365` (excess `.708821430`); `Sgap=1.296890701` is NOT lower bound on actual gap `.588069271`.
- Direction: `H(Y|X)>=H(Y|X,a)` true, but support gives `H(Y|X,a)<=E L(a)` (upper, not lower). Sgap empirical only; κμ algebra heuristic-only.

**Root/docs:** Pod E `PHASE15_RESULTS.md/json` final already corrected/retracted support bound (no remaining root overclaim); stale `PHASE15_BRIEF`, w1/w4 READMEs, w5 early report still assert it—ignore and ledger-correct. Sgap diagnostics positive min p1 `.024414`; min Λ `.129620` p*; no uniform Λ bound. Valid Phase14 `Rphi/R2` positive tested unproved; no counterexample. No Pod S/L/A phase15; only Pod E/Pod V; Pod V linear-K/conditional audits prior; no new Q_H² claims; phase14 Q_H² product225 best/no≥226, α(G²)∈[225,299] open, θ′ no improvement. No Θ proof. See `submission.md`.
