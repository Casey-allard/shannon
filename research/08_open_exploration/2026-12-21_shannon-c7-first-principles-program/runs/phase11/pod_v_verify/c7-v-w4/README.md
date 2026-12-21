# c7-v-w4 — Phase-11 audit: Pod A CE/entropy claims, n=2 global certification, exact rational bounds, root/docs

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-103`
Window 2026-12-21 16:28–16:35 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 11 candidates (`A11-01..A11-09`, `S11-01`, `ALL11-01`) |
| [submission.md](submission.md) | full phase-11 audit report |
| `scripts/audit_ce_uniform.py` | independent CE check at uniform u1 global minimizers n=1..3 |
| `scripts/audit_n2_kkt.py` | independent exact n2 KKT/dual/tangent Hessian verification |
| `scripts/audit_n2_rational_bound.py` | independent exact check of w5 PSD+N rational lower bound |
| `scripts/audit_entropy_ce.py`, `audit_n1_collision.py`, `audit_face_dims.py` etc | phase9/10 receipts copied |
| `outputs/` | captured stdout |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited Pod A/Pod S phase-11 material; no certified counterexample to entropy gap or n2 global minimizer.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no unconditional Θ.

- **CE uniform positivity REFUTED (main):** uniform p=1/7^n at u1 is global minimizer; CE RHS n1 `+.382019891`, n2 `−.086832451`, n3 `−.590250355`, n4 `−1.039214`, n5 `−1.435941` (→−∞), actual gaps `.746648n>0`; CE theorem valid pointwise but route insufficient. Independently verified (`audit_ce_uniform.out`). Hyperplane CE `.117456` < weak target `.224862` < strong target `.294035`.
- **n2 exact KKT (VALID local only):** `.56 m=.0911629981345412`, `.58 .0922653877108960`, `.60 .09325707016762995`; exact rational positive p, support residual0 exact, dual slacks positive exact, tangent Hessian PD min `.124271482/.109743941/.096264535`; strict local minima. w1 JSON residual_max/.181 and tangent_eig_min~0 are script report bugs; true residual0 and true tangent min positive (root correct).
- **n2 global OPEN:** w5 exact rational PSD+N all-window lower bound **`m2(s)≥.0908519569864053`** independently verified (s0<u1, N≥0 exact, P Gram PSD, identity exact); 1.53e-8 below θ^-2, gap≥.000311 to .56 candidate. K1 `.56 .091080363` numeric, `.58 .091954596` numeric, `.60 .092765173` exact prior; K1 gaps 8.26e-5/3.11e-4/4.92e-4. DNN floats solver-dependent not rigorous; root DNN table shorthand inaccurate but §1/w5 correct. w2 own K1 SOS infeasible likely bug, not used.
- **Entropy gap:** no proof any positive c/β or `H≥(17/16)L`; no certified counterexample; exponential collision `q_x≤e^{-cn}` sufficient unproved; R2 row bound dominated by H2.
- **Supporting:** w1 260 multistarts no lower; orbit size98/stabilizer4, `.58/.60` same orbit/.56 distinct; translation average worse. Pod S corroborates CE insufficiency (n4/n5 negative, other n3 points negative). H3/closure unchanged; no Θ bound. See `submission.md`.
