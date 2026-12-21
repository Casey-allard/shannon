# c7-v-w4 — Phase-1 Pod V audit of Pod L & Pod E

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-57`
Window 2026-12-21 13:10–13:50 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 28 candidates (`L1-01..L1-13`, `E1-01..E1-15`) with pod, files, claims, laws checked, exact checks, verdicts, gaps, prior-art |
| [submission.md](submission.md) | full phase-1 audit report (verdict table, receipts, corrections) |
| `scripts/PHASE1_RUBRIC.md` | phase-1 audit rubric (TRMI/EOH/L*/weighted-C5/PV-CORR-WC5-01) |
| `scripts/auditlib.py`, `check_witness.py`, `check_entropy_laws.py` | phase-0 tools copied for phase-1 checks |
| `scripts/verify_entropy_points.py` | exact Fraction recomputation of TRMI/EOH ratios at n=1, n=2, n=3 p* |
| `scripts/verify_conditional_bounds.py`, `verify_conditional_improved.py` | independent recomputation of conditional Theta bounds (phase-0 and w3-improved) |
| `scripts/verify_crystal_s13.py` | exact n=2 S13 crystal outside-window counterexample ratios |
| `scripts/verify_flat_rep.py` | numeric check of Pod L w3 flat representation G1/rank/handle |
| `scripts/verify_quotient_tight.py` | independent verification of w5 Q_H for H=<(1,2,3)> (|S|=26, alpha=4, theta=theta^3/7) |
| `scripts/verify_systematic_code.py` | exact box-avoidance verifier for w2 systematic B matrices |
| `scripts/build_submission.py` | regenerates submission.json |
| `outputs/` | captured stdout of all independent checks |

## FINAL ANSWER
**No complete proof exists in either pod.** Corridor unchanged
`3.2588407547461085 < Theta(C7) <= 3.3176672073940954`. Pod L proved new valid
fragments (weighted-theta compression ceiling, perfect-conflict no-go, m=1
singleton-only classification, defect tautology) and finite targets (49-vertex
Q_H with theta=theta^3/7, alpha=4; `Theta(Q_H)=theta(Q_H)` would give
Theta(C7)=theta — open). Pod E proved universal all-n/all-p lemmas, corrected
S62/S65, retracted a sign-errored non-crystallinity lemma, refuted both
TRMI/EOH outside stated windows at global n=2 crystal s>=.70, and left
TRMI(1/8)/EOH(9/20,1/2) OPEN with conditional bounds 3.3093664483/3.3165633946.
Weighted-C5 correctly labelled NOT A PROOF ROUTE; TRMI/EOH unaffected.
See `submission.md` for all receipts and fixes.
