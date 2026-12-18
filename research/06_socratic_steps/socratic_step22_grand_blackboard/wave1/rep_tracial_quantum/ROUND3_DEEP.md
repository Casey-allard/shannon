# Step 22 — ROUND 3 DEEP DIVE: seat rep_tracial_quantum (H22-repTQ-1, tracial n=4)

**Seat:** rep_tracial_quantum · **Round:** 3 · **Date:** 2026-12-16 · **Anchor:** 110162c
**Goal:** actually compute Tracial_NC(C7^4) via the B4-Wedderburn reduction; validate n=3; guard C5.
**Status at write time (17:13 ET):** n=2 and n=3 reduced SDPs SOLVED and validated; n=4 blocks built
(25.6 s) and the CLARABEL solve is RUNNING (pid, log below). n=4 value not yet read out.

## 0. Headline

- **The B4/B3 isotypic-basis machinery works.** Reduced SDP solved to match the full SDP:
  * n=2: **10.30137002** (previous independent value 10.30136962; diff 4e-7; Clarabel Solved, 0.12 s).
  * n=3: **35.24365523** vs Stage-29 35.24365683 (diff 1.6e-6); AND the solution passed an
    independent full-matrix check: full M (317x317) eigmin -4.8e-10, full L (344x344) eigmin -5.2e-10,
    M diagonal = rho2 to 9e-13, L symmetric exactly. [Numerical, dual-consistent]
- **n=4:** B4 isotypic bases built for A (2321) and X0={border}+V (2402): 19 irreps each, block_err
  <= 1e-13, orth <= 5e-14. Reduced SDP: nvar=3,192 (1+30+3,161), 38 blocks (19+19), svec 20,072,
  max block 60. blocks built 25.6 s. CLARABEL solve launched; **no n=4 value yet**.
- **One false lead, corrected (important caution).** With only the B2 generators (swap(0,1), sign flip 0),
  the B3 basis was not the isotypic decomposition: the "reduced" SDP gave **36.51728358 = theta^3**
  (a relaxed value), and the corresponding solution FAILED the full-matrix check (M eigmin -0.0086,
  L eigmin -0.0050). Adding the missing generator swap(1,2) fixed the basis: the SDP dropped to
  35.24365523 and the full matrix check passed. The 36.517 result was an artifact and is retracted.
- C5 gate: not run (same construction applies; n=1 C5 would give 2). W32.3 not applicable (not a
  Delta(G) spectral point). G27 not run in this seat.

## 1. What was built (files in this seat dir)

### 1.1 B_n characters (r3_bn_chars.py -> r3_bn_chars_n{2,3,4}.json)
Class algebra of B_n: 10/20 conjugacy classes (n=3/4), structure constants, simultaneous diagonalisation
of the class-sum multiplication matrices -> eigenvalues omega_lambda(C_j), dims d_lambda, characters
chi_lambda(j) = d_lambda omega_lambda(j)/|C_j|. Verified: sum_j |C_j| chi_lambda(j) chi_mu(j)/|G| = delta
(err <= 6.7e-16), chi(e)=d (<=9e-16), sum_lambda d_lambda chi_lambda(g)=0 for g!=e. Dims agree with
the known B3/B4 lists (1,1,1,1,2,2,3,3,3,3 | 1,1,1,1,2,2,3,3,3,3,4,4,4,4,6,6,6,6,8,8).

### 1.2 Isotypic bases (r3_iso_build.py -> r3_iso_n{2,3,4}_{A,X0}.npz, logs)
For each irrep lambda of B_n (d_lambda, multiplicity m_lambda from the permutation character):
- Q_lambda = orthonormal basis of P_lambda = (d/|G|) sum_g chi_lambda(g) rho(g) (randomized range finder,
  4 QR steps; projector residual <= 1.8e-15).
- d=1: E_lambda = Q_lambda (any orthonormal basis of the isotypic component works, commutant = all sym).
- d>1: take T = sum_{r} sum_g (R(g) q_r)(R(g) q_r)^T with r = ceil(m/d)+2 independent Gaussian q_r;
  T = I_d (x) B has simple spectrum generically -> eigenspaces E_j (dim d) -> for j>=2 solve
   A^(j)_g U_j = U_j A^(1)_g  (g in generators; nullspace by SVD; polar retraction) -> F_j = W_j U_j;
   H = Q [F_1...F_m] (columns j*d+alpha), E_lambda = H[:, ::d] (alpha=0 slice).
- Verification: V^T R(g) V = block (x) I_d for all generators to <= 1e-13 (n=4), 1e-14 (n=3).
- Generators: swap(0,1), sign-flip 0, and (n>=3) swap(1,2). (The missing swap(1,2) was the cause of
  the 36.517 artefact above.)
- Files: r3_iso_n4_A.npz (9.0 MB), r3_iso_n4_X0.npz; logs r3_iso_build.log (n=2,3),
  r3_iso_build_n4.log.

### 1.3 Reduced SDP (r3_sdp_min.py)
Variables: rho1; rho2 orbit values for B_n-orbits of A\{0} (n=2: 7, n=3: 16, n=4: 30);
M values for S3 x B_n triple orbits of "allowed" pairs (all pairwise differences non-adjacent):
n=2: 43, n=3: 423 (matches Stage-29's 423), n=4: 3,161. nvar = 1 + nr2 + ntri
(51, 440, 3,192). Boundary equalities (x=0 or y=0 or x=y): 8, 17, expected 31.
Constraints: block PSD for the anchored M and the bordered complement L; rho2 >= 0.
Blocks: block_lambda = bconst + sum_v x_v B_lambda[:,v]; M block = E^T O_v E (triple orbits);
L block: rho1 coeffs, rho2 via FFT correlation C(d)=sum_x E[x]E[x-d]^T grouped by difference orbit,
triple part -M, constant = e0 e0^T.
Clarabel form: min -7^n rho1 s.t. A x + s = b with ZeroCone(eq), NonnegativeCone(nr2),
PSDTriangleCone(m_lambda) blocks (ordering checked: svec = column-major upper triangle [00,01,11,02,12,22],
off-diag sqrt(2)).

### 1.4 Two block-coefficient bugs found and fixed (both found by direct E^T L E comparisons)
- X0 index set: must be (border) union V, 50 = 1+49 points. Earlier [zero]+V duplicated the vertex zero
  (identity of X0[0] and X0[1]); fixed: X0[0] = border (fixed by B_n), X0[1:] = V (V[0]=vertex zero).
  (Curiously the multiplicities were the same either way; but the action was not a permutation.)
- L0x at the vertex x=0: L[0,zero] = rho1 - rho2(0) = 0 (not rho1); in block coordinates the correction is
  C_rho1 -= a0 a1^T + a1 a0^T with a0=E[0] (border), a1=E[1] (zero vertex triple-vector). A naive
  "C_rho1[0,1] -= 1" is wrong (that is an entry in the block basis, not the full-space basis).
With both fixes: blocks at a B4-averaged classical feasible point equal E^T L E to 1e-15; the n=2 SDP
goes from wrong to 10.30137002.

## 2. Validation summary

| n | SDP value | prior/expected | check |
|---:|---:|---:|---|
| 2 | **10.30137002** | 10.30136962 (R1 reconstruction) | Clarabel Solved, 0.12 s; blocks = E^T L E |
| 3 | **35.24365523** | 35.24365683 (Stage29 Thm S29-A1.3) | Solved 2.2 s; full M eigmin -4.8e-10, full L eigmin -5.2e-10 (independent full-matrix check) |
| 4 | running | extrapolated 118.8-119.1 (root 3.301-3.304) | n/a yet |

Also note: the n=3 reduced solve is consistent with the corrected n=2 (`1.6e-6 relative) and the n=3
solution satisfies the original (un-reduced) moment constraints — so the reduction is trustworthy.

## 3. n=4 status (running job)

Command (launched 17:12 ET):
  cd /home/callard/shannon && OMP_NUM_THREADS=8 [OPENBLAS_NUM_THREADS=8] nohup .venv/bin/python -B \
    research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r3_n4_run.py \
    > .../r3_n4_run.log 2>&1 &
  PID 1034846 (bash wrapper) / 1034847 (python); log: r3_n4_run.log.
Progress at 17:13: orbit data + blocks built in 25.6 s (L lam 19 logged); solve_sdp stage in progress
(building 20,072 x 3,192 dense A, then csc -> Clarabel). Peak RAM observed `14 GB.
On completion the script writes r3_n4_solution_x.npy, r3_n4_result.json and does the direct full-matrix
check (full M 2321x2321 and full L 2402x2402 eigmin) -> r3_n4_fullcheck.json.
If CLARABEL fails/stalls: keep the block data, rerun solve_sdp with SCS or with max_iter/verbose; or
report the block-level partial result. No other jobs are running (n=4 iso build finished; n=3 verify done).

## 4. What to expect; verdict

- Extrapolations from n=1..3 (a_n = 3, 3.2095747, 3.2786391; Aitken 3.312586) gave predictions
  root_4 in [3.301, 3.304] (TN4 118.79-119.11) in Round 2.
- Bracket: 108 <= Tracial_NC(C7^4) <= 121.1522; root_4 in [3.22371, 3.317667].
- If the solve returns root_4 near 3.301-3.304: the sequence continues its geometric approach to
  `3.3126 (below theta). If root_4 >= `3.31: the sequence is heading to theta. If root_4 < 3.28:
  would be surprising (monotonicity: a_4 >= a_3).
- H22-repTQ-1 state: **tested (n=2,3 validated; n=4 running)**. Highest-value next: read n=4 result;
  if root_4 < theta, next step is n=5 + a limit argument.

## 5. Files (new this round; seat dir)

- r3_bn_chars.py, r3_bn_chars_n{2,3,4}.json
- r3_iso_build.py, r3_iso_build.log, r3_iso_build_n4.log, r3_iso_n{2,3,4}_{A,X0}.npz
- r3_sdp_min.py (build_blocks + solve_sdp), r3_n4_run.py, r3_n4_run.log (running)
- validation/debug: r3_verify_n3_sol.py (full-matrix check), r3_check_n3_point.py, r3_check_n3_vsD.py,
  r3_debug_*.py (engineering log of the bug hunt), r3_svec_order_test*.py, r3_clarabel_test*.py
- r3_n3_solution_x.npy (n=3 optimum), r3_n4_solution_x.npy (when done).
- No commits; writes only inside this seat dir; CPU only; <=8 threads.
