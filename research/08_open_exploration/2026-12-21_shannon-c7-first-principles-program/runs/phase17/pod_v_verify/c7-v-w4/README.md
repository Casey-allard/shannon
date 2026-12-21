# c7-v-w4 — Phase-17 audit: Jensen R_J valid, R_full empirical, n6 nonproduct R_phi barrier/R2 open, induction/Q_H² status

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-122`
Window 2026-12-21 17:47–17:52 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 8 candidates (`E17-01..E17-05`, `S17-01..S17-02`, `ALL17-01`) |
| [submission.md](submission.md) | full phase-17 audit report |
| `scripts/audit_sequential_phi.py`, `audit_rrep.py` | phase14/16 independent receipts copied |
| `outputs/` | captured receipts |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase17; no new Q_H² claims.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Pods E/S/V only; Pod S root absent cutoff.

**Pod E:** **new valid Jensen bound `R_J=Σ−ln(E C_i)−target≤R2`**; positive all tested; **min `.0812512111` at H u1** (c `.02708374`); next H×H `.16250242`, S20 `.19338871`, p1 `.20499990`, p2 `.23469653`; no `R_J≤0`; not ordered vs R_rep; tensor additive; **uniform proof/induction potential absent**; pointwise delta negative at H levels2,3, grouped −.300024; prefix positivity empirical only. **`R_full` full-row candidate empirical only, NOT proved bound:** aggregate≤R2 all32 rows but per-x fails11/21 p2 and arbitrary counterexample diff−.056048; root honest. No uniform Rphi/R2/RJ proof; no certified counterexample.

**Pod S n6:** H×H best tested `Rphi .3049813/R2 .1625024`; nonproduct `p_outer` uniform `H6=ker(1,2,3,1,2,3)` support16807 global u1; generic Rphi right derivative **+∞** via `φ(1−ε)~(ε/2)ln(2/ε)`; tested nonproduct mixtures all above H×H; **R2 derivative along p_outer−p0 uncomputed/global H×H optimality unproved**; no Rphi≤0. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open. No Θ bound; H3/closure unchanged. See `submission.md`.
