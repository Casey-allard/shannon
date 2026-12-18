# W6-06 — Gamma3 exactification on the true full face/dual; full-H parity-3 fallback

**Timeline:** tree-bba8c42c2ad1a828 · task w6-gamma3 · **shared task:** task-59 · Wave 6 · 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_GAMMA3.md` only; no other repo file modified; no commit.  
**Inputs read:** `WAVE5_INTEGRATION.md`, `WAVE5/W5_GAMMA3.md`, `WAVE4/W4_GAMMA3.md`, `WAVE2/W2-CH02.md` §§1–3,13 (erratum/repair state), `WAVE2/W2_CH02_VERIFY.md`; wick scratch `/tmp/w2ch02`, `/tmp/w4g3`, `/tmp/w5g3`.  
**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both `Theta(C7)<vartheta(C7)` and `Theta(C7)=vartheta(C7)` remain open. **No corridor claim; no admission; no ledger/crossref edit.**

---

## 0. BOTTOM LINE

**W6-06 outcome: UNRESOLVED / NOT CERTIFIED.** No exact rational feasible point and no exact rational dual witness were obtained for corrected sparse Gamma3 at s=3/5; therefore neither the W6-06 PASS condition (exact rational feasible certificate) nor its KILL condition (exact rational dual witness L with L(P_A)<0) is met, and **no KILL is declared**.

The main new W6 product is the **full H-invariant parity-3 Gamma3 construction** (104 H-irreps, 58,287 block parameters) with an independently verified coefficient map, plus first SCS runs of the full-H and true-face SDPs. Those runs did not converge to a certificate-feasible point. The lead closed the task out while the sparse S-space face SDP was still descending.

| item | status after W6-06 | evidence |
|---|---|---|
| parity-3 H-irrep block table at s=3/5 | **BUILT (exact integer construction)** | 63 three-subset orbits; 104 blocks: 34×49, 20×(28,21), 3×(25,24), 6×(16,12,12,9); Σm(m+1)/2 = 58,287; Σm² = 113,487; matches W2-CH02 §2.2 exactly |
| parity-3 coefficient map | **BUILT + direct-polynomial verified** | `map_parity3` 7,639×58,287, nnz 73,359, values all integer multiples of 392, row coverage 7,620/7,639; random-PSD direct evaluation rel. diff 1.94e-15 |
| full H Gamma3 parameter count | **exact count** | 94,891 parity-1 + 58,287 parity-3 + 5,061 parity-5 = 158,239; 109 PSD blocks + 7,639 equality rows |
| full-H Gamma3 SDP (numerical) | **RUN; NOT CONVERGED; no point returned as certificate** | SCS hit 1,800 s time limit at iter 4500: `optimal_inaccurate`, pri res 0.167, gap 1.06e-4, parity-3 block eigmin −2.71e-4 (99/104 blocks negative), c≥0 numerically |
| sparse active-equality-only SDP (diagnostic) | **solved but NOT a relaxation of the original** | optimal in 134 s; block eigmins −3e-9..−1.5e-8, residual 9.7e-7; but all-5,061 sq slacks min **−16.913**, 2,371 negative => inactive inequalities essential |
| sparse true-face S-space SDP (W5 AS model) | **SCS descending; stopped at lead closeout** | iter 3000: pri res 1.87e-6, dua 1.21e-7, gap 1.23e-4, obj 6.14e-5 (eps 1e-7 not reached); no returned S |
| exact rational feasible point | **NOT OBTAINED** | none |
| exact rational dual witness | **NOT OBTAINED** | none |
| full H including parity-3 | **BUILT / FIRST NUMERICAL RUN DONE** | see §1–2; not certified |
| W2-CH02-4 / W4 exact certificate | **RETRACTED (unchanged)** | no revival |

**One-line result.** Parity-3 H-invariant Gamma3 is now explicitly built and verified (58,287 parameters); the full-H SDP and the corrected sparse true-face SDP were run numerically but did not converge to a certificate; the sparse membership remains **UNRESOLVED**, with no KILL.

---

## 1. NEW EXACT CONSTRUCTION — FULL H PARITY-3 SECTOR

### 1.1 Orbit/stabilizer and character decomposition (exact)

- `G = Aut(C7 □ C7)` = D7 wr S2, order 392 (same permutation construction as W2-CH02 Appendix A).
- 3-subsets of the 49 vertices: **63 G-orbits**, orbit sizes 392×34, 196×23, 98×6 (18,424 = C(49,3) total), stabilizers 1×34, C2×23, V4×6.
- For representative T, the parity-3 fibre is `V_T = span{x_T y_l : l ∈ Z7²}` (49-dim permutation module of G_T on the 49 vertices). All stabilizers here are abelian (1, C2, V4), all characters real ±1.
- Character projectors `Pχ = (1/|G_T|) Σ_{g∈G_T} χ(g) ρ(g)` (49×49); multiplicities `mχ = tr Pχ`. Exact multiplicity distribution: `49` for the 34 trivial-stabilizer orbits; `(28,21)` ×20 (C2); `(25,24)` ×3 (C2); `(16,12,12,9)` ×6 (V4).
- Basis: integer vectors `u_i = |G_T| Pχ e_j` (pivot columns of `Pχ`), so `u_i` has entries in {0,±1}. Total basis nnz over 104 blocks 4,791 (≈49 per orbit); rank checked = mχ; `g u_i = χ(g) u_i` checked for all `g∈G_T`.
- Block totals: 104 H-irreps; Σm = 3,087; Σm² = 113,487; Σm(m+1)/2 = **58,287**; Σ d·m = 392·49 over the 34 trivial orbits etc = 902,776 = parity-3 dimension. Exactly reproduces the W2-CH02 §2.2 table.

### 1.2 Coefficient map `map_parity3`

For each 3-subset orbit (representative T, characters χ, basis u) and each block entry `B_ij` (`i≤j`; off-diagonal symmetric weight 2), the map column is the orbit-summed y-monomial coefficient vector of

`Σ_{cosets g} Σ_{i,j} B_ij (g u_i)(g u_j)`  where `g u_i = Σ_l u_i[l] x_{gT} y_{g l}`.

Implementation: 63 orbits, one representative per distinct gT (sizes sum to 18,424); monomial row lookup by dense 49^5 table (all 2,869,685 sorted degree-5 y-monomials).

- Shape **7,639 × 58,287**; **nnz = 73,359**; per-column nnz histogram: 45,375 columns with 1 entry, 11,832 with 2, 1,080 with 4;
- entry range [−1,568, 3,136]; **every value is an integer multiple of 392** (max |v mod 392| = 0); sum |v| = 59,913,280;
- row coverage **7,620 / 7,639**; the 19 uncovered rows are exactly the support-≤2 degree-5 y-monomials (1 support-1 row + 18 support-2 rows). All 5,061 squarefree rows are covered.
- Reproducible artifact: `/tmp/w6g3/map_parity3.npz` (rows, cols, vals, ncol), sha256 `b9e9a9ecc2340eb5c2670e1d235b585a94f03307ec04521d70262d2c838d45c0`; block metadata `/tmp/w6g3/blocks3_meta.pkl` (sha256 `dfab5c2f9efe37739715d18d76650703f2d60e7eee7e6fd288c0d66e7015e68f`); bases `/tmp/w6g3/blocks3.pkl` (sha256 `51c016e66939377c67cb2eafe9d7fa3da7ebe0bbef6f3426b2bf9768b61b0cf0`).

### 1.3 Verification of the map (independent direct evaluation)

With random positive-semidefinite blocks `B = A A^T` (fixed seed) and a random `x ∈ R^49`: direct polynomial evaluation

`Σ_{cosets g} y_{gT} q_g^T B q_g`,  `q_g = U^T y_g`,  `y = x²`

was compared with `Σ_r c_map[r] S_r(x)`, where `c_map = map3·B` and `S_r(x) = Σ_{γ∈orbit r} y^γ` (all 2,869,685 monomials enumerated on the 7,639 rows). Relative difference **1.94e-15**. A single-block coefficient-level check over all its 409,836 monomials also matched (per-row coefficient constant within orbit, 0 mismatches). So the parity-3 map is verified against the same y-monomial/G-orbit convention as `map_parity1` (whose row-normalised convention is validated in W2).

### 1.4 Full H assembly

Full H-invariant Gamma3 parameters (matches W2 exact counts):

`94,891` parity-1 block entries (blocks 181,156,156,132,300) + `58,287` parity-3 block entries (104 blocks above) + `5,061` parity-5 squarefree scalars = **158,239**.

The equality system used: 7,639 normalized rows `(map1 y1 + map3 y3)/osize_r + c_r = a_r` (c on the 5,061 squarefree rows), equivalently `Aeq [y1;y3;c] = a`; `Aeq` 7,639×158,239 with nnz 570,493. Both maps are in the orbit-summed convention; dividing by `osize_r` gives per-monomial coefficients and the target `a` (`target_a.npy`; exact `a_num/a_den` from the W2 bundle).

---

## 2. FULL-H SDP NUMERICAL RUN (SCS 3.3.2, wick CPU)

`cvxpy` 1.9.4, solver SCS 3.3.2 (sparse-direct-mkl-pardiso), wick 32 cores, CPU only. Variables 158,239; equality rows 7,639; 109 PSD blocks (5 parity-1 + 104 parity-3) + 5,061 nonnegative scalars. CVXPY reported 309,983 scalar constraints; SCS nnz(A)=728,732. Settings `eps_abs=eps_rel=1e-5`, `max_iters=20000`, `time_limit_secs=1800`.

| iter | pri res | dua res | gap | obj | time (s) |
|---:|---:|---:|---:|---:|---:|
| 0 | 3.78e+01 | 3.04e+00 | 5.33e+03 | 2.66e+03 | 13.6 |
| 250 | 2.38e−01 | 9.72e−04 | 8.80e−04 | 4.40e−04 | 63.6 |
| 500 | 1.16e−02 | 4.38e−04 | 2.65e−04 | 1.33e−04 | 113 |
| 750 | 9.52e−03 | 5.23e−04 | 1.03e−04 | 5.13e−05 | 172 |
| 1250 | 2.92e−03 | 8.85e−04 | 5.02e−05 | 2.51e−05 | 275 |
| 1500 | 8.99e−03 | 1.06e−03 | 4.20e−05 | 2.10e−05 | 327 |
| 2000 | 1.31e−02 | 1.16e−03 | 7.74e−05 | 3.87e−05 | 489 |
| 2750 | 3.51e−04 | 9.09e−04 | 3.53e−05 | 1.77e−05 | 893 |
| 3250 | 2.35e−02 | 6.02e−04 | 8.16e−05 | 4.08e−05 | 1150 |
| 4000 | 3.74e−02 | 3.54e−04 | 4.67e−05 | 2.34e−05 | 1560 |
| 4500 | 1.67e−01 | 2.75e−04 | 1.06e−04 | 5.30e−05 | 1810 |

Termination: `status: solved (inaccurate - reached time_limit_secs)` (CVXPY `optimal_inaccurate`), total 1.81e3 s = setup 13.3 s + solve 1800 s (lin-sys 878 s, cones 166 s).

**Final iterate is NOT feasible (not a certificate).** Residual max 0.16716, norm 0.21679. Block eigmins: parity-1 `[−4.36e−5, −7.84e−6, −1.05e−5, −1.25e−5, −4.78e−5]`; parity-3 minimum **−2.7147e−4** with **99 of 104** parity-3 blocks having a negative eigenvalue; `c` min 0, no negative c. Saved iterate (diagnostic only) `/tmp/w6g3/fullH_feas_sol.npz`, sha256 `a0bda031a47e4b0aff13a19d845913012454079281f09d5ca19f27d544da46c4`. Conclusion: the full-H SDP is numerically hard for SCS in 30 min at this scale; no claim about its feasibility, no certificate.

---

## 3. SPARSE TRUE-FACE EXACTIFICATION ATTEMPTS (NO CERTIFICATE)

### 3.1 W5 full-face S-space model solved by SDP (AS s = beq, S⪰0)

Uses W5's true-full-face model exactly: active rows = 2,578 nonsquarefree + 2,501 squarefree with μ>1e−9 (= 5,079); `W = rint(1000 U)` from the top r∈{5,5,5,5,10} eigenvectors of the dual blocks; `Q` sparse nullspace of W^T (`dlist=[176,151,151,127,290]`, 88,851 S-variables); `AS` 5,079×88,851 with nnz 10,858,380; `beq = a[active]`.

SCS (CVXPY) feasibility: variables 88,851; constraints 93,930 (5,079 equalities + 5 PSD blocks of dims above); SCS nnz(A)=10,947,231; eps 1e−7; `max_iters=20000`. Iterates:

| iter | pri res | dua res | gap | obj | time (s) |
|---:|---:|---:|---:|---:|---:|
| 0 | 4.64e+01 | 9.24e+00 | 3.18e+05 | 1.59e+05 | 24.6 |
| 250 | 1.73e−04 | 2.02e−04 | 6.83e−05 | 3.42e−05 | 146 |
| 500 | 2.88e−04 | 2.95e−05 | 3.08e−03 | 1.54e−03 | 256 |
| 1000 | 3.31e−05 | 2.16e−06 | 1.46e−03 | 7.28e−04 | 517 |
| 1500 | 4.60e−05 | 8.09e−07 | 7.31e−04 | 3.65e−04 | 744 |
| 2000 | 7.69e−06 | 2.81e−07 | 2.86e−04 | 1.43e−04 | 994 |
| 2500 | 3.42e−06 | 1.74e−07 | 1.78e−04 | 8.90e−05 | 1240 |
| 3000 | 1.87e−06 | 1.21e−07 | 1.23e−04 | 6.14e−05 | 1480 |

Stopped at the lead's closeout after ~iter 3000 (eps 1e−7 not reached). CVXPY returns no point on interruption, so no candidate S was inspectable/rounded. The trajectory is **NUMERICAL** and does not certify feasibility. This is the first actual SDP solve of W5's S-space model (W5 ran LSQR/local searches only); the gap is decreasing slowly at ~2–3× per 1000 iterations. No exactification conclusion.

### 3.2 Active-equality-only diagnostic SDP — feasible but NOT a valid relaxation

With the same active set (5,079 equalities: A_active 5,079×94,891, nnz 300,394; only the 5 parity-1 PSD blocks; no nonnegativity/inactive constraints), SCS eps 1e−7:

- status **optimal** in 133.8 s; residual max 9.710e−7; block eigmins `[−8.00e−9, −4.35e−9, −7.44e−9, −3.04e−9, −1.48e−8]`.
- BUT all-5,061 squarefree slacks: **min −16.913**, **2,371 negative**; active slacks min −1.022e−7.

So satisfying the 5,079 approximate active equalities plus PSD is easy; the omitted 2,560 squarefree inequalities are essential and badly violated. This rules out dropping inactive constraints from the exactification plan; the active-only point is not a feasible point of the original problem (saved only as diagnostic `/tmp/w6g3/active_sol_y.npy`).

### 3.3 Exact arithmetic setup and peeling (exact, no certificate produced)

- `map_parity1` exact integer scaling rechecked: `V = K·49/8` with integer `K`, max round error **0.0** (Kmax 16). `map_parity3` integer (multiples of 392).
- Exact target: `a = a_num/a_den` from the W2 certificate bundle (agrees with `target_a.npy` to 7.5e−15); the seven denominator values are `[38362775, 76725550, 153451100, 230176650, 460353300, 920706600, 4603533000]`, lcm **4,603,533,000**.
- Combined (parity-1 + parity-3) map, restricted to the 2,578 nonsquarefree rows, has shape 2,578×153,178 (nnz 110,926); singleton-column peeling removes **2,578 / 2,578 rows, 0 remaining** (0.2 s). This extends W5's 5,079-row parity-1 peel and the W4 4,988-row peel to the full parity-3 columns.
- No exact rational point was available to round: the W4/W5 rounding failures (negative slacks ~−7.6e−10, eigmin ~−6.5e−9) were not overcome. No exact rational PSD check was run because no candidate existed. **No exact rational feasible certificate and no exact rational dual witness were produced.**
- No correction to W5's exact structural counts: active squarefree support 2,501, active row set 5,079, face 6,040 independent equations, peel 5,079/0 remain, 89,812 free columns remain valid (parity-3 map only adds columns, so the parity-1-only counts are unchanged).

---

## 4. STATUS REGISTER / ACCEPTANCE

| ID | status after W6-06 | note |
|---|---|---|
| W6-06 PASS: exact rational feasible certificate | **NOT MET** | no rational feasible point / exact PSD-slack certificate |
| W6-06 KILL: exact rational dual witness | **NOT MET** | no exact L with L(P_A)<0; no KILL |
| corrected sparse Gamma3 at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | numerical only |
| full H parity-3 block construction | **BUILT (author-exact integer construction)** | 104 blocks, 58,287 params, map verified |
| full H Gamma3 SDP | **RUN, NOT CONVERGED** | SCS time limit at iter 4500, `optimal_inaccurate`, no feasible iterate |
| full-face S-space SDP | **RUN, STOPPED AT CLOSEOUT** | iter 3000 gap 1.23e−4, pri res 1.87e−6; no returned point |
| active-equality-only diagnostic | **solved but NOT feasible** | inactive slacks min −16.9 / 2,371 negative |
| exact peeling for full equality system | **exact** | 2,578 nonsq rows peel with parity-3 columns |
| corridor | **unchanged** | no corridor claim |

No KILL is declared. No exact certificate is declared. No ledger admission, crossref node or commit is produced by this task.

---

## 5. ARTIFACTS / REPRODUCIBILITY (wick `/tmp/w6g3`, all outside repo)

- `step1_groups.py`, `groups3.pkl` — G, 3-subset orbits, stabilizers.
- `step2_blocks.py`, `blocks3.pkl` — character projectors, integer bases U, multiplicities.
- `step0_lut.py`, `mon_lut.pkl` — all 2,869,685 degree-5 y-monomials → 7,639 orbit rows.
- `step3_map3.py`, `map_parity3.npz`, `blocks3_meta.pkl` — parity-3 map and block metadata.
- `verify_map3.py`, `verify_map3_full.py`, `debug_map3b.py`, `debug_eval.py` — direct polynomial / coefficient checks.
- `solve_fullH.py`, `solve_fullH.log`, `fullH_feas_sol.npz` — full-H SDP and diagnostic iterate.
- `solve_active.py`, `solve_active.log`, `active_sol_y.npy` — active-equality-only diagnostic SDP.
- `solve_sface.py`, `solve_sface.log` — W5 S-space full-face SDP run (stopped at iter ~3000).
- `peel_combined.py`, `peel_full_nsq.pkl` — combined parity-1+3 nonsquarefree peeling (2,578 peeled).
- `dual_face_probe.py` rechecked the W2 dual blocks' ranks 5,5,5,5,10 and `a·ν = −1.7338947e−9` (dual near-compatibility sign by W4/W5, unchanged).

Only this report was written in the repository; no W5/W4/W2 file was modified; no compiled binary or repo scratch file was left; no commit.

---

## 6. WHAT REMAINS (hand-off)

1. **Finish the full-H SDP or resolve its conditioning**: SCS at 1,800 s had gap 1e−4 and pri res 0.17, so 30 min is insufficient; needs a longer/unbuffered run or a better-conditioned (rescaled/derived) formulation. Until converged it says nothing about feasibility.
2. **Continue the S-space true-face SDP** from eps 1e−7 (or use a proximal/newton refinement). Its slow but steady decrease (gap 1.2e−4 at iter 3000) is numerical; if it converges, check the un-enforced inactive slacks c_J≥0 and then attempt exact rounding+peeling.
3. **Exact dual witness**: still no rational dual λ with D(λ)⪰0, λ_sq≥0, a·λ<0; the W5 dual repair stops at G≈5.1e−6 (347 negative eigenvalues). A true interior dual-feasibility SDP (or rationalisation of a better dual) remains open.
4. **Do not claim** any Gamma3 membership, full-H feasibility, KILL, or corridor movement from these numerical runs.

*End of W6-06 — task-59, tree-bba8c42c2ad1a828. No commit.*