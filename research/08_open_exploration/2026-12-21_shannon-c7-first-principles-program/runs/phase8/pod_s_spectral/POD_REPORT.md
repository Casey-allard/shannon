# Pod S — POD_REPORT (Phase 8)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-89` |
| Phase | 8 — u1-face entropy floor via Fourier/kernel structure |
| Write scope | `runs/phase8/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-8 complete |

## Verdict
No proof and no counterexample for the u1-face entropy floor
`H(p)≥(2/3)nln7` on `P_n=ker R_n∩Δ`. Face OPEN. Fourier reformulation
`{p≥0,Σp=1,\hat p=0 on B^n\{0}}`, B={0,±1,±2}, ranks5^n−1, face dim
7^n−5^n; vertex characterization. Clean sufficient **Rényi-2 target
`||p||₂²≤7^{-2n/3}`** ⇒ H≥H2≥(2/3)nln7 ⇒ u1-face Δ≥.0980115451,
R≥.0817265571>1/16. Holds in all n≤3 samples; equality at n=3 hyperplane
(`||p||²=1/49`, H=2ln7). n=1 all 7 vertices min H=1.52764; n=2 4000+ samples
min H=2.846534 (floor2.594547), max ||p||²=.063173<.074680; n=3 random H≥4.43.
Linear relaxations (max-atom, even autocorrelation LP) max at θ^{-n} > collision
target, hence too weak. No s>u1 extension (only conditional reduction).

## Key results
- w1: Fourier/face reformulation; n1/n2 vertex sampling; Rényi2 probes;
  uncertainty obstructions.
- w2: n2 min H2.9022/max collision .0613; n3 random H≥4.43; no counterexample;
  products/convexity; exact missing lemma.
- w3: exact vertex criterion; n1 all vertices; n2 min H2.8465 max ||p||²
  .063173; n3 hyperplane equality; structured mixtures; Rényi2 n2 attempts
  (majorization too weak .090795).
- w4: Frank-Wolfe/sampling; max-atom and autocorrelation LP =θ^{-n} too weak;
  polynomial/uncertainty/marginal obstructions.
- w5: independent face ranks/dims/equivalence and report audit pass.

## Blockers
B1 entropy floor/collision bound for all P_n; B2 n=2 global cert; B3 nonlinear
polynomial method; B4 s>u1 global minimizers; B5 no Θ claim.

Files: PHASE8_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/(outputs/n2_*.npy probes),
w1_face_fourier/, w2_entropy_search/, w3_extreme_face/, w4_poly_uncert/,
w5_phase8_audit/.
