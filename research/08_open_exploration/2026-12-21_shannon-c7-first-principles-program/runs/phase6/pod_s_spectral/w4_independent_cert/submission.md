# Submission — c7-pod-s/c7-s-w4, Phase 6 (task-80)

**Scope:** `runs/phase6/pod_s_spectral/w4_independent_cert/` only. Prior dirs read-only.

## Result

Independent rational/interval dual certificate for the 25-block translation-Fourier Lasserre-2 SDP of Q proves:

**`rho2(Q) <= U = 200610879565423044961 / 50000000000000000000 = 4.012217591308461 < 4.0987803`** (margin `0.0865627087`).

Certificate details:
- denominator `D=100000`, integer diagonal shift `2`;
- 25 blocks: one 13×13 trivial block + 24 realified 24×24 character-pair blocks;
- all `Z_b=N_b/D + (2/D)I` are rational symmetric PSD; **exact Fraction LDL^T** verifies all 589 pivots positive (min pivot `6.666657862760902e-06`), full pivot sequences saved;
- block entries stored as exact integer combinations of `cos(2πk/7), sin(2πk/7)`; certified rational intervals (denom 10^15) from rational Machin π + Taylor remainder bounds;
- dual objective interval exact `200001/50000 = 4.00002`; stationarity residual bound `609879565423044961/50000000000000000000 = 0.0121975913084609`; `U = 4.00002 + residual = 4.012217591308461`;
- proof uses `|x_U|<=1` for all independent |U|<=4 from PSD moment matrix.

Independent verifier rebuilds Q, translation orbits and Fourier blocks from scratch (no import of solver), rebuilds exact algebraic blocks, checks matrix symmetry, runs exact rational LDL^T, recomputes all rational intervals and confirms `U=4.012217591308461`.

## Q² 21-set and theorem

Phase-3 `q2_21set.json` independently verified: 21 unique points, encoding matches `indices_Q2`, all 210 pairs nonadjacent, **0 conflicts** ⇒ `alpha(Q²)≥21`.

H3 `rho2(G⊠H) <= C rho2(G)rho2(H)`. If `C <= 5/4`, then
`21 <= alpha(Q²) <= rho2(Q²) <= C rho2(Q)² <= (5/4) U² = 20.122362500006336 < 21`, contradiction.
So **H3 with C≤5/4 is rigorously impossible**. Any H3 constant must satisfy `C ≥ 21/U² = 1.304476...`; any `C < theta(Q)/U = 1.3002173...` would imply conditional `F_2(Q)<theta(Q)`. H3 remains open; no finite-only Theta(C7) claim.

## Calibration

- C5: exact α=2 (HiGHS status0), exact prior rho2=2, α(C5²)=5 ⇒ forced C≥5/4=1.25; theta=√5.
- G27: exact α=6 (HiGHS status0); theta SDP 9.00000009; rank(I−A)=7 numeric ⇒ H_f≤7 quality.
- No new C7 finite-level claim; theta(C7)=3.3176672073940954, theta(Q)=5.216754752740535.

## Files

`README.md`, `submission.md`;
scripts: `rigorous_trig.py`, `01_solve_round_cert.py`, `02_independent_verify.py`;
outputs: `rho2_dual_certificate.json` (integer matrices + intervals), `verification.json` (full LDL pivots + interval check), `theorem_and_calibration.json` (theorem + calibration).

## Closing

Second, independent, rigorous route to `rho2(Q)<4.0987803` completed with coarse denominator 1e5 and large margin; `C<=5/4` H3 is contradicted; no all-n Theta bound claimed.
