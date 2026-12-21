# PHASE6_RESULTS.md — Pod T (task-82, tree `tree-6be26c8968d658d3`)

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Phase-6 dir:** `runs/phase6/pod_t_tensor/` · **Roster:** same 6 = lead `c7-pod-t`
+ `c7-t-w1`..`c7-t-w5` (no new agents).
**Verdict: no corridor move; no `Q(T)=3` witness, no certified `Q~(T)<theta`,
no new admissible `H` with `H(T)<theta`. Phase 6 discovered that ALL nine
remaining hard candidates have a mode-swap symmetry; the symmetry-reduced
40×40 Krawczyk sealed four more: E77_0, E77_10, E77_11, E77_24 (all accepted
by exact-rational audits, Pod V + w1 + w5). Remaining certificate-less hard
set is 5: E77_6, E77_13, E77_16, E77_28, F567_O34_allones.**

## 0. New Phase-6 results

### 0.1 Mode-swap symmetry of the remaining nine (lead discovery)

Lead bitmask check `agents/c7-pod-t/scripts/symmetry_automorphisms.py`
(`outputs/symmetry_automorphisms.json`), independently reproduced by w5
(`symmetry_reproduction.json`):
- **E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28** (all hard
  77 supports) are invariant under **swap of modes 0 and 1** (`swap01`):
  exactly 2 mode automorphisms (identity + (1,0,2)), 2 vertex dihedral autos.
- **F567_O34_allones** is invariant under **swap of modes 1 and 2** (`swap12`:
  identity + (0,2,1)), 2 vertex dihedral autos.
- For every candidate the 64 target equations split into **exactly 40 orbits**
  under the mode swap: **16 fixed rows + 24 pairs (48 rows)**, i.e. 24 rows are
  exact duplicates of 24 others.

**Symmetric ansatz:** for swap pair `(a,b)`, take the two swapped-mode maps
equal (`M,M`) and the remaining mode map `C` free: **56 variables**. The target
`D4` is symmetric, so all 64 equations reduce to **40 distinct equations**.
This is the analogue of the Phase-2 O34 F357/F367 repaired 40×40 Krawczyk.

### 0.2 Symmetric Krawczyk40 — four new exact seals

w3 implemented the symmetric 40×40 Krawczyk (all 40 distinct symmetric
equations; 40 independent columns of the 40×56 Jacobian; 16 variables fixed;
float outward-rounded intervals, r=1e-10; xstar56/free/fixed persisted in
`agents/c7-t-w3/outputs/p6_krawczyk40_all.json`). Passes:

| candidate | status | w3 float margin | w1 exact margin | Pod V exact margin | other |
|---|---|---|---|---|---|
| **E77_0** | PASS, accepted | 9.993839e-11 | 9.999910681917045e-11 | **≈2.818239176955363e-7** | w1 full 64×84 rank 64/64 at centers |
| **E77_10** | PASS, accepted | 9.888617e-11 | 9.998524162628312e-11 | **≈2.3831774050962228e-7** | w1 full64×84 64/64; w2 exact rational symmetric cert |
| **E77_11** | PASS, accepted | 9.995604e-11 | 9.999931378503973e-11 | **≈7.665708610264802e-8** | w1 full64×84 64/64 |
| **E77_24** | PASS, accepted | 9.975826e-11 | 9.999801810966952e-11 | **≈7.93874187594596e-8** | w1 full64×84 64/64 |

All four: exact swap symmetry of the tensor verified; the 40 selected rows
match the 40 distinct orbits and cover all 64 rows by exact partner bijection;
exact 40×56 Jacobian rank = 40 mod two large primes; exact-rational Fraction
interval Krawczyk inclusion holds on all 40 distinct equations (r=1e-10 for
w1; Pod V used r=1e-6, center den 1e6, B den 1e8). ⇒ real
`(A⊗B⊗C)T=D4` exists ⇒ **`Q(T)≥4` and `H(T)≥4` for every admissible
`(M1)-(M3)` `H`**. Additionally w1 found the **full 64×84 maps-only Jacobian
rank = 64** at the persisted rational centers for all four, so the full general
submersion/generic-stratum dominance criterion also holds at these points
(`Q≥4` on a nonempty Zariski-open dense subset of the support stratum).
- **w2** independently found a **new exact rational symmetric certificate for
  E77_10** (swap pair (0,1); A=B=M rows `[0,0,0,0,0,0,1]`,
  `[0,1,1,0,1,0,0]`, `[0,1,1,1,1,0,0]`, `[0,1,0,0,0,1,-1]`; C rows
  `[1,1,-1/2,0,-1/2,0,0]`, `[0,-1,-1/2,1,-1/2,1,0]`,
  `[0,-2,-1,1,1,2,0]`, `[0,1,-1/2,0,-1/2,0,0]`; exact
  `(M⊗M⊗C)T = D4` over Q; `certificates_phase6.json`). Redundant with the
  Krawczyk40 proof.

**Consequence:** remaining certificate-less hard set after Phase 6 = **5
candidates: E77_6, E77_13, E77_16, E77_28, F567_O34_allones.**
(Phase-4/5 sealed: E77_2,7,8,9,17,20,30; E77_0,10,11,24 now; all P3 hard.)

### 0.3 Remaining five: symmetric Krawczyk40 no-pass / numeric only

- w3 fast scan on the rest: E77_6, E77_13, E77_16, E77_28, F567_O34 — rank 40
  reached only at **high residual ~1e-5** (not solutions); statuses
  `NO_REFINED_RANK40_PASS` / `RANK40_FOUND_HIGH_RESIDUAL_NO_PASS`. No pass.
- w1 converged symmetric 56-var scans (12 random starts; residual <1e-9):
  E77_6 max rank 39 (9/12), E77_13 max 39 (9/12), E77_16 max 39 (11/12),
  E77_24 max 40 (accepted), E77_28 max 39 (8 converged), F567_O34 max 39
  (6 converged). Lead probe independently: E77_6 max 39, E77_16 max 39 (full
  rank 40 hits for E77_13 were not converged solutions; w1 converged max 39).
- General non-symmetric maps-only numeric ranks from Phase 5 remain ≤60 for
  these (no rank-64 point): E77_6 59, E77_13 59, E77_16 59, E77_28 56,
  F567_O34 59. No general Krawczyk64 route either.
- w2 symmetric exact rational search: row dictionary of 127 nonzero 0/1
  overlapping rows + signed rows support≤3 = **442 rows**; 2500 random M rows
  per candidate + 4000 more for the remaining eight → only E77_10 certificate,
  none for E77_6, E77_13, E77_16, E77_28, F567_O34. Earlier fixed exhaustive
  symmetric block/partial-partition scans had no cert for these nine.
- All five remain **numeric-only** (tiny D4 residuals ~1e-16; no exact
  certificate, no `Q=3` signal, no rank-40/64 Krawczyk pass).
- E77_6 note: w3 recorded `maxrank 40` yet `NO_RANK40_SYMMETRIC_POINT` —
  rank-40 numeric points existed only at high residual; treated as no pass.

### 0.4 Extended D4-failure screen — COMPLETE (w4), no confirmed failure

- `extend_screen_full.json`: all **594 candidates** processed; **57 flagged**
  (>1e-11 low-budget RMS), all algebraic coefficient families
  (`prod_linear`, `poly_ijk`, etc.) on size-7 blocking supports (nnz 14,
  offdiag 7; exact ranks mod 2,3,5,7,101 all 7).
- `refine_all.json`: **55 flags refined** (10 starts/max 350 iters): max RMS
  `2.202e-8`; **51/55 ≤1e-11**; four remain above 1e-11:
  `alg_77_1_poly_ijk` `2.20e-8`, `alg_77_19_prod_linear` `7.87e-9`,
  `alg_p3_16_prod_linear` `2.17e-10`, `alg_77_5_prod_linear` `1.58e-10`; next
  largest `alg_77_9_prod_linear` `1.8e-12`. (57th flag `77rec30_rnd1` at
  `1.0807e-11` was not in the 55 refinement batch; open.)
- `refine_outliers.json`: `alg_77_29_poly_ijk` resolved to
  `2.84922393266885e-16` (20 starts); the script then hit a numpy-int64 bug
  before handling the other outliers — those outliers remain open/unrefined.
- All resolved flags are shallow-optimization/conditioning false alarms (w5
  independently found P3 variants at ~1e-16). **No confirmed numerical D4
  failure; no `Q(T)=3` signal.** Full screen stats: 594/594 processed; RMS
  min `1.58e-17`, median `4.82e-15`, max `2.3056e-3` (low-budget algebraic
  flags).
- `functional_probe_p6.json`: cut-combination entropy candidates fail M1 on
  the same restriction counterexample (`H_min=2^{min_i H_i}`: `1.4355 →
  1.5449`, increases; `H_max`/`2^{sum H_i}` do not increase on that example,
  not validated); **no new valid `H`**.

### 0.5 Worker results / audits

- **w1** exact-rational Krawczyk40 audits ACCEPT for E77_0, E77_10, E77_11,
  E77_24 (margins ~9.9999e-11, 9.99852e-11, 9.99993e-11, 9.99980e-11 at
  r=1e-10; full 64×84 maps-only rank 64 at all four centers); own bounded
  symmetric scan (§0.3); E77_0 note: some rank-40 numeric points are
  ill-conditioned and fail Krawczyk — w3's well-conditioned xstar essential.
- **w2** new exact rational symmetric certificate E77_10 (§0.2); symmetric
  LS residuals `5.2e-16..4.1e-15` saved for 9; direct rationalization failed;
  row-dictionary signed search (442 rows) 6500 trials each for remaining 8 →
  no cert (§0.3).
- **w3** implemented symmetric 40×40 Krawczyk; passes E77_0, E77_10, E77_11,
  E77_24; persisted xstar56/free/fixed; remaining five no pass (§0.3),
  high-residual rank-40 note.
- **w4** full 594-candidate screen, 57 flags, refine 55 + outlier issue
  (§0.4); functional probe fail M1; symmetry check; no `Q=3`/new H.
- **w5** independently reproduced all 9 symmetries (40 orbits = 16 fixed + 24
  pairs); exact-rational Fraction audits ACCEPT E77_0, E77_10, E77_11 (exact
  margins ~9.99991e-11, 9.99852e-11, 9.99993e-11; swap symmetry covers all 64
  rows); Pod V + w1 also accepted E77_24; **F2 bonus substantiated (F2-only)**:
  exhaustive 2^14 F2 cyclic-tridiagonal nonzero-diagonal matrices rank
  distribution {4:49, 5:2226, 6:9235, 7:4874}, min 4 ⇒ all-`T` `Q≥4` over F2
  on size-21 slice strata rel(0,±1) and rel(±1,0) (no claim over other
  fields). Pod V Phase-5 notes reconciled: F2 bonus now substantiated;
  w3 screen README stale statuses superseded; no .npy in phase-6 dir; carried
  errata retained.
- **Pod V `c7-v-w1`** exact-rational Fraction audits ACCEPT E77_0, E77_10,
  E77_11, E77_24 (own margins ≈2.818239176955363e-7, ≈2.3831774050962228e-7,
  ≈7.665708610264802e-8, ≈7.93874187594596e-8; receipts
  `runs/phase6/pod_v_verify/c7-v-w1/outputs/krawczyk40_phase6_exact_audit.json`
  and backups).

## 1. Updated blocker (ML-P6)

> **ML-P6.** Exhibit a sound C7-fitting tensor `T` with plain subrank `Q(T)=3`
> and certified `Q~(T) < theta(C7)=3.3176672073940954` — equivalently an explicit
> restriction-monotone multiplicative normalised `H` with `H(T)<theta` (weaker
> `<3.5`); **or prove `Q(T)≥4` (or `Q~(T)≥7/2`) for every sound C7-fitting
> tensor**, or at least for the five remaining certificate-less hard candidates:
> **E77_6, E77_13, E77_16, E77_28, F567_O34_allones**.

Current rigorous lower bounds (cumulative):
- exact rational `D4` certificates: P3rec0,1,5,7,12,14 (coordinate); P3rec2,3,4
  block; P3rec6,8,10,11,13,15 block; P3rec9 partial block; E77_2,7 (block /
  partial); E77_17 (block + Pod V Krawczyk64); E77_10 (symmetric rational +
  Krawczyk40); coordblock_p3_23_ones; O7; T_Q4 (`Q=Q~=4`); 16 Phase-1 points;
  w1 weighted points;
- Pod V-accepted Krawczyk64: E77_9, E77_20, E77_8, E77_30, E77_17;
- symmetric Krawczyk40 accepted: E77_0, E77_10, E77_11, E77_24 (all with full
  64×84 maps-only rank 64 at centers ⇒ generic stratum dominance too);
  O34 F357/F367 repaired 40×40 symmetric Krawczyk (Phase 2);
- generic `Q≥4` on Zariski-open dense subsets: full 77-support spaces,
  E77_9,20,8,30,17,0,10,11,24 support strata;
- all-`T` coordinate-sealed: support with ≤6 nonzero off-diagonal triples
  (support ≤13) for P3 and all three 77 families; 11 Phase-1 coordinate-sealed
  sparse strata; T_cover stratum; w5 F2-only size-21 slice strata rel(0,±1)
  and rel(±1,0) (substantiated by exhaustive F2 rank distribution);
- dense/generic P3 ≥21 offdiag, 77 ≥35, P4 generic monomial seals.
- **No all-`T` proof beyond ≤6 off-diagonal triples** (w4 final Phase 5; size-7
  escape-free blocking supports open; draft |O|=7 argument not claimed/audited).

## 2. Errata / audit reconciliation kept

- Retracted: w2 Phase-4 block/random-AB negative scan (`eval_M` bug); w3
  original 36×36 O34 Krawczyk; w5 containment tangent-only; combined-rank
  criterion; w4 border/Koszul LBs not subrank bounds; PHASE2 combined-rank
  wording; w4 rank-count slip (10+2=12); w4 draft |O|=7 all-T conditional
  extension (not claimed/audited).
- Corrected this phase: F2 slice bonus substantiated F2-only (w5 evidence;
  previously reported-unverified); lead stray `.npy` removed (no binaries);
  w3 Phase-5 README/screens stale statuses superseded by accepted results.
- w1 note: exact Krawczyk40 audits at r=1e-10; Pod V used r=1e-6 with own
  rational centers/B; both accept.
- No finite-level-only Θ claim. Corridor unchanged:
  `3.2588407547461085 ≤ Θ(C7) ≤ theta(C7)=3.3176672073940954`.

## 3. Files

- `COMMON_BRIEF_P6.md`, `PHASE6_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`.
- `agents/c7-pod-t/{scripts,outputs}`: `symmetry_automorphisms.py`,
  `sym_rank_probe.py`; outputs `symmetry_automorphisms.json`,
  `sym_rank_probe.json`.
- `agents/c7-t-w1/`: `audit_krawczyk40_w3_E77_{0,10,11,24}.json`, logs,
  `sym_rank_scan.json`, README/submission.
- `agents/c7-t-w2/`: `certificates_phase6.json`, `symmetric_ls_phase6.json`,
  `symmetric_signed_search_phase6.json`, README/submission.
- `agents/c7-t-w3/`: `p6_krawczyk40_all.{json,log}`, `p6_fast_rem.log`,
  `p6_refine_rank40.log`, README/submission.
- `agents/c7-t-w4/`: `extend_screen_full.json`, `refine_all.json`,
  `refine_outliers.json`, `functional_probe_p6.json`,
  `symmetry_check_p6.json`, README/submission.
- `agents/c7-t-w5/`: `symmetry_reproduction.json`, `exact_audit_sym40_E77_0.json`,
  `exact_audit_sym40_E77_10.json`, `exact_audit_sym40_E77_11.json`,
  `F2_slice_strata_evidence.json`, README, `OBSTRUCTION_P6.md`,
  `CLAIM_LEDGER_P6.md`, submission.
