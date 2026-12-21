# Phase 24 / W4 — corrected P2 SOS polynomial, discrepancy diagnosis, reconstruction theory

**Worker:** `c7-pod-s/c7-s-w4` (task-140, tree-6be26c8968d658d3)
**Write scope:** `runs/phase24/pod_s_spectral/w4_cert_theory/` only.

## 0. Bottom line

- Built and verified the **corrected P2 cubic** `L_C0*(z)` on `p=u+Bz`,
  `u=1/49`, `B=null(W2)`, with the true adjacency-count matrix
  `A_ind=(C7 adjacency)⊗1+1⊗(C7 adjacency)`.
- Found the exact Phase-23 w2 bug: `A1=M7−I` equals `u1·A_ind`, so its target
  was `T_old=u1·T_true`; consequently `L_old=L_true+(1−u1)T_true`. This exactly
  reproduces all w2 numbers (`uniform 1.234902` vs true `.959181`,
  `p1² .507013` vs `.384306`, `p2 .263385` vs `.161684`).
- **Correction to lead note:** the w2 face parametrization was actually valid:
  `u=uniform` satisfies `W2 u=θ^-2 1` (verified `0.0908519722822` all entries),
  `B=null_space(W2)`, dim24. No wrong affine subspace; only `A1/Tcoef` was
  wrong. Corrected polynomial and 2925×16250 sparse identity matrix saved
  for w2/w1: `Lcoeff_corrected.npy`, `A_sos_corrected.npz`.
- No corrected SOS SDP solve was performed here (w1/w2 coordinate). Designed
  rational/interval PSD reconstruction path; lift to P3 remains only products
  and does not settle nonproduct H/p_outer. No finite-only Θ(C7) claim.

## 1. Corrected P2 data and direct identity

Constants: `u1=1/(2cos(π/7))`, `θ=7/(1+2u1)`, `m=θ^-2=.0908519722822`,
`C0*=.40488174868787347`, `L=1−lnC0*−C_full/C0*−T`,
`C_full=m^-2 Σ p_x p_y² W_xy²`, `T=(ln(1/u1)/m)Σ p_x p_y W_xy a(x,y)` with
`a(x,y)` = number of adjacent coordinates (0,1,2). `W=W1⊗W1`,
`W1=I+u1A(C7)`; `A_ind` must be unweighted adjacency count, not `M7−I`.

`p0=u=1/49` is in the affine face: `W2 p0 = θ^-2 1` exactly (verified).
`B=null_space(W2)` (49×24); `p=u+Bz`.

We constructed all 2925 coefficients of `L(z)` on monomials `z^α`, `|α|≤3`:
- constant+target quadratic from `WA=W*A_ind`;
- cubic `C_full` via `W2=W*W` and `G2=Σ W2_xy B_y B_y^T`;
- direct identity checked at 5 random `z`: absolute errors
  `0,1.8e-16,1.2e-15,1.6e-15,3.1e-16`.
- `L` coefficient range `[-59.691065620526786, 65.94872600888426]` (stored `Lcoeff_corrected.npy`).
- SOS identity matrix `A_sos_corrected.npz`: shape `(2925,16250)`,
  nnz `391950`, 50 blocks of size25 as in Phase23 w2 ansatz.

True values (correct target):

| point | C_full | T_true | R_full | L_true | L_old(w2 bug) |
|---|---:|---:|---:|---:|---:|
| uniform n2 | .131764601 | .619539452 | 1.407198822 | **.959181065** | 1.234902060 |
| p1² | .503727011 | .275720995 | .409999807 | **.384305579** | .507012966 |
| p2 | .612973525 | .228518858 | .260914676 | **.161684456** | .263384915 |
| w4 support23 vertex | .570917273 | .334079562 | .226431399 | **.159996678** | .308676071 |

`T_old=u1 T_true`, `L_old=L_true+(1−u1)T_true`; differences match w2 outputs
to 1e-12. **The nullspace/face was not invalid.** (Lead's note about
`Wu=θ²/49` likely used θ²/49=.224631 by mistake; actual row sum/49=.090852=
θ^-2.)

Output: [01_corrected_P2_poly.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_s_spectral/w4_cert_theory/outputs/01_corrected_P2_poly.json>).

## 2. Rational/interval reconstruction strategy (if SDP feasible)

If corrected SDP `G_b⪰0`, `A vec(G)=L` is feasible (w1/w2):
1. Solve numerically (CLARABEL/SCS) with corrected A,L; obtain Gram blocks
   `G_b` (50×25×25) and min eigen margin δ.
2. Treat `u1` as cubic algebraic `u1³−2u1²−u1+1=0`; all rational polynomial
   coefficients of `L,A` lie in `Q(u1)` (C0* rational `C0≈.4048817487` and
   `lnC0*, ln(1/u1)` are transcendental—enclose by rigorous rational intervals
   via Machin/atanh series and algebraic interval arithmetic on Q(u1)).
3. Rationalize Gram entries `G_b` with common denominator `D` (round to
   nearest integer/D), keep symmetry; verify polynomial identity coefficient-wise
   in interval/algebraic arithmetic. Residual vector `r= A vec(G)−L` has
   rigorous interval enclosure; if `G_b` remains PSD by exact rational LDL^T
   (Phase6 method, all pivots positive) and residual norm/interval is dominated
   by PSD margin times bounds on `p_i(z)`, then `L(z)≥0` on P2 is rigorously
   certified. Alternatively repair residual by a small rational SOS slack.
4. No numerical Gram was solved/returned in this run, so step 3–4 not executed;
   `A_sos_corrected.npz`/`Lcoeff_corrected.npy` ready for w2.

## 3. If infeasible / reduced ansatz

No corrected SDP status here. If infeasible, dual Farkas `y` with
`A^T y≥0` (on Gram entries), `b·y<0` gives separating PSD dual / a signed
measure on P2; would certify distance from quadratic-module cone. Symmetry
group G2 order392 (Phase23 w4 orbit counts degree≤3 `[1,1,10,73]`) can reduce
blocks/variables by averaging PSD Grams under G2; an invariant SOS ansatz may
turn infeasible certificate question into small rational LP/SDP. Not attempted.

## 4. Lift

Same as Phase23: a P2 certificate covers only products `P2⊗P1` in P3 and tensor
powers P2⊗P2 etc; P3 nonproduct points H (L=.002224737), p1⊗p2, p1³ and P6
p_outer are not covered. No lift to the hard P3/P6 directions.

## 5. Files

- [scripts/01_corrected_P2_poly.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_s_spectral/w4_cert_theory/scripts/01_corrected_P2_poly.py>)
- [outputs/01_corrected_P2_poly.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_s_spectral/w4_cert_theory/outputs/01_corrected_P2_poly.json>)
- [outputs/Lcoeff_corrected.npy](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_s_spectral/w4_cert_theory/outputs/Lcoeff_corrected.npy>)
- [outputs/A_sos_corrected.npz](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_s_spectral/w4_cert_theory/outputs/A_sos_corrected.npz>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_s_spectral/w4_cert_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
