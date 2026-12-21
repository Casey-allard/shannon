# c7-v-w4 — Phase-16 audit: R_rep Jensen collapse, E[Z] identity failure, R_phi/R2 optimization, Q_H² carried

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-119`
Window 2026-12-21 17:40–17:45 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 8 candidates (`E16-01..E16-03`, `S16-01..S16-04`, `ALL16-01`) |
| [submission.md](submission.md) | full phase-16 audit report |
| `scripts/audit_rrep.py` | independent actual E[Z]/R_rep/Jensen vs candidate identity |
| `outputs/` | captured stdout |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase16; no new Q_H² claims.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper.

**R_rep (Pod E):** `Z=∏C_i`, `R_rep=−lnE Z−target`; Jensen `R_rep≤R2≤Rphi≤H−L`; uniform `R_rep≥cn` ⇒ conditional TRMI/Θ only. **Proposed identity `E Z=m^{-2}Σp_xp_y²W²` REFUTED at p2:** actual `.617499500040` vs candidate `.612973524595` diff `.004525975445`; candidate is full-row collision, not sequential product; fails43/51 w2,11/22 w4; candidate overestimates Rrep. Actual Rrep positive all tested; **min `.0812512111` at H u1** (c `.02708374`); next H×H `.16250242`, Hdef `.16662106`, S20 `.20374654`, p1 `.20499990`, p2 `.25355816`; uniform `.703599/.1.407199/2.110798`; product additivity exact; no negative; **uniform proof OPEN**. Independent receipt `outputs/audit_rrep.out`.

**Pod S:** H n3 u1 remains sampled min `Rphi .15249066 / R2 .08125121` among P3 vertices/mixtures/SLSQP/local lines; slopes positive; no `Rphi≤0`/lower point. H boundary non-C²; interior-mixture Hessian all Rphi negative huge (`−54638..−3261`) not counterexample/no convexity proof; n6 nonproduct mixtures untested. Pod E root honest; Pod S root absent cutoff; w5 PASS; no Pod A/L; Q_H² carried product225/`α(G²)∈[225,299]` open; no theta-tightness/Θ. See `submission.md`.
