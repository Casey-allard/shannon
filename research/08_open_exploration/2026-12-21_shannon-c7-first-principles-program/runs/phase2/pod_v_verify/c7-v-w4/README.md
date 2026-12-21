# c7-v-w4 — Phase-2 Pod V audit (Pod L Q_H priority; Pod E TRMI)

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-63`
Window 2026-12-21 13:51–14:14 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 28 candidates (`L2-01..L2-13`, `E2-01..E2-15`): files, claims, laws checked, exact checks, verdicts, gaps, prior-art |
| [submission.md](submission.md) | full phase-2 audit report (verdict table, receipts, corrections) |
| `scripts/PHASE2_RUBRIC.md` | phase-2 rubric (Q_H priority, TRMI/EOH, weighted-C5 compliance) |
| `scripts/audit_qh.py` | rebuild all 8 Q_H; |S|, alpha (MILP), theta SDP + abelian LP, spectrum/Hoffman |
| `scripts/audit_qh_iso.py` | brute-force GL(2,7) isomorphism (all 8 one class), 735 independent 4-sets |
| `scripts/audit_q_counts.py` | independent-set counts 1,49,539,1372,735,0,0; rational theta bound check |
| `scripts/audit_lift980.py` | rebuild 20-set lift to 980-word C7^6 code and exact zero-conflict check |
| `scripts/replay_k1_n2_rational_cert.py` + `_replay_k1_lib.py` | replay of w2 K1 n=2 exact rational PSD certificate |
| `scripts/verify_entropy_points.py`, `verify_conditional_improved.py`, `verify_crystal_s13.py` | exact TRMI/EOH ratios, conditional bounds, n=2 crystal receipts |
| `outputs/` | captured stdout of all independent checks |

## FINAL ANSWER
**No complete proof exists in Pod L or Pod E; corridor unchanged**
`3.2588407547461085 < Theta(C7) <= 3.3176672073940954`.
Pod L: `Q_H` theta-tightness OPEN; all 8 isomorphic to one 49-vertex
`Q=Cay(Z7^2,S_H)`, `|S|=26`, `alpha=4`, `theta(Q)=theta^3/7=5.216754752740532`;
`alpha(Q^2) in [20,27]`, `alpha(Q^3) in [80,141]`; all standard upper screens
equal theta or weaker; no strict obstruction; conditional
`Theta(Q)=theta(Q)=>Theta(C7)=theta` unproved.
Pod E: TRMI(1/8) OPEN (no all-n proof; no in-window global counterexample;
certified-global failures only outside window at n=2 crystals s>=.70 and s=1);
new all-n spectral/Schur–Horn identities valid but weak; S8/RENYI(3/2) unproved;
K1 n=2 exact rational lower bound `.092765173` (gap .527%), K1 n=3 incomplete,
KKT-MILP incomplete; p* global open; EOH not revived; weighted-C5 compliance
confirmed; mixed-LM unchanged. See `submission.md` for receipts and the w3
crystal data-label correction.
