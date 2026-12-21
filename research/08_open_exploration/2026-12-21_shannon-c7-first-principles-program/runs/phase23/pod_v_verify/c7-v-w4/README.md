# c7-v-w4 — Phase-23 audit: exact p2 values, P2 R_J/B2 search negative, B1 empirical, n2 Handelman numeric, SOS SDP unsolved, Q baseline p2 corrected

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-139`
Window 2026-12-21 18:29–18:34 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 8 candidates (`E23-01..03`, `S23-01..04`, `ALL23-01`) |
| [submission.md](submission.md) | full phase-23 audit report |
| `scripts/audit_n2_d4_farkas.py` | independent n2 Handelman d4 Farkas check on stored A,b |
| `outputs/audit_n2_d4_farkas.out` | receipt |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase23; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

**Pod E:** **exact p2** support21, `W^{⊗2}p2=θ^{−2}1` all49 exact in Q(u1), EC0/EC1 exact coefficients, 70-digit `R_J=.23469653145681188`, `B2=.22611466941223177`, target `.22851885825988036`; known p1²/uniform/S20 verified. R_J/B2 P2 search **negative**: p2 min sampled `.2346965315/.2261146694`; 1200+150 vertices/mixtures/rays/w2 340 points no below-p2/no negative; slopes `1.1038–1.557`; SLSQP/Powell p2. **B1=Σz−target positive all250 P2 samples min `.17877708`**; if prove B1≥0 on P2 implies RJ>0, but unproved; fails H so no global H argument; 199/199 segments concave-like unproved; vertices incomplete; no SOS/interval/concavity proof.

**Pod S:** n2 Handelman d3 85 cols,d4 893 cols sampled LP **numerically infeasible**; d4 rounded `y/1000` independently verified on stored float A,b: `b·y=−.000182585974`, `min Aᵀy=+1.2566071259e−8`; **no exact interval/rational cert**, d3 matrix unsaved; no actual Handelman certificate/no Q<0. **SOS SDP assembled 2925×16250 (16250 gram vars,50 blocks25,A_nnz391950) NOT solved**: no status/objective/eigenvalue/residual, gap null, certificate false; L sample values positive only. **Q p2 baseline false:** w4 vertex support23 `Q=.159996678354 < p2 .161684456312` by `.00168778`; w5 reconstructs saved p, flags lead baseline false and corrects; no Q<0; p2 first-order feasible cone `+1.6971559>0`; Hessian projected kerA finite-diff all negative (`−59.906..−5.940`, boundary), no global proof/lift. Pod E root honest w5 PTC PASS5/5; Pod S root absent cutoff18:31:50; w5 pass true discrepancies baseline/d3-d4 numeric/SDP pending; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
