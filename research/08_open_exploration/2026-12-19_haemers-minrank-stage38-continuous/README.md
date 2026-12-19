# Haemers minrank, Stage-38 H-quotient audit, and non-lattice continuous packing

| Field | Value |
| :--- | :--- |
| Status | **closed — requested minrank target already closed in prior record; Stage-38 full graph still open; no continuous zero-overlap found** |
| Started | 2026-12-19 |
| Question | Can minrank break theta on C7² (R/C/Fp)? Is the 2401-vertex H_(1,1,2,2,3) quotient open? Can a non-lattice continuous 5D M=368 packing reach zero overlap? |
| Files | `checks/minrank_ap_only.py`, `minrank_search.py`, `finite_field_status.json`, `h11223_cpsat.py`, `h11223_cpsat_warm.py`, `continuous_packing.py` |

## 0. Headline

1. **The rank≤11 minrank target is already closed in the prior record.**
   `cycle18/algebra/cycle18_algebra.md` Thm A18.1 (`I_α`-anchored
   zero-pattern CP-SAT): `minrank_D(C7^2) >= 12` over every field and every
   division ring (`r=11 INFEASIBLE`, `r=12 OPTIMAL`).  Any fitting matrix with
   nonzero diagonal can be anchored on an independent set: after scaling the
   diagonal to1, `U_I W_I^T = I_{|I|}` forces full row rank, and an invertible
   right basis change gives `U_I=W_I=[I | 0]`.  Thus the anchored bound is a
   universal minrank lower bound.  Hence **no rank ≤11 matrix over R, C, F_2,
   F_3, F_5 or F_7 can exist**, and the sqrt(11)<theta route was already dead.
   Likewise `minrank_D(C5^2) >= 7`, so the requested C5² **rank-5**
   calibration is impossible; Cycle-8's explicit 14-clique cover / rank-8 fit
   is the relevant C5² calibration.
2. **Our independent numerical search is consistent with the closure.**
   On C7, AP finds rank4 exactly (`tail≈9e-12`) but not rank3.  On C7², 40
   starting points per rank for both R and C stall at Frobenius
   `tail = sqrt(7), sqrt(5), sqrt(3)` for r=11,12,13 respectively; no zero fit.
   These are numerical distances, not a new proof.
3. **Stage-38:** the **full 2,401-vertex** `H_(1,1,2,2,3)` independence
   number remains OPEN in the current repo (`[343,378]` in
   `STAGE38_REPORT.md`).  However the **343-vertex 1D quotient target ≥53 is
   already closed** by Stage 35: all 1,153 independent 1D lines / 125 spectral
   classes were exhausted and `alpha(Q343*) = 49` (exact); no quotient class
   reaches 53.  Our CP-SAT on the full 2401 graph (600 s cold / 600 s warm)
   got only303 / 339 with bound470, so it neither improved the known343 lower
   bound nor closed the gap.
4. **Continuous non-lattice packing:** no zero-overlap configuration.
   For 5D M=368, eight scrambled-Sobol starts (Adam 800 + L-BFGS-B) have best
   overlap loss **124.539351** (min pair L∞ =1.239838 at that point; the best
   min-pair among starts is1.291911, seed0).  For 6D M=1120, one start gives
   loss **724.046492**, min pair L∞=0.962560.  No lead.

## 1. Front 1 — Haemers minrank

### 1.1 Prior closure (do not re-run)

- `research/01_spectral_and_upper_atlas/c7_new_math/cycle18/algebra/cycle18_algebra.md`
  §1.2, Thm A18.1: `divring_zp` CP-SAT gives
  `minrank_D(C5^2)=7` (r=5,6 INFEASIBLE), `minrank_D(C7)=4` (r=3
  INFEASIBLE), `minrank_D(C7^2)>=12` (r=11 INFEASIBLE), over every field and
  every division ring D.
- The hypothesis in the brief that C5² "must find rank5=theta(C5)^2" is
  therefore wrong.  Cycle-8 (`cycle8/algebra/cycle8_algebra.md`) finds an
  explicit rank-8 fitting matrix for C5²; the anchor lower bound is7, so
  minrank_F(C5²) is not5.  A rank-5 calibration cannot succeed.
- If the closure theorem is read as anchored-only: anchoring is WLOG for any
  fitting matrix.  Scale rows/columns to diagonal1.  For an independent set
  I of size α, M_{II}=I with off-diagonal zeros, so with M=UV^T we have
  U_I V_I^T=I_α; both are full row rank.  Choose invertible S with
  U_I S=[I 0]; then V_I S^{-T}=[I 0] too.  Thus every fitting matrix has an
  anchored representation.  The r=11 obstruction is universal.

### 1.2 New numerical residual table (AP, 40 seeds per rank)

`tail` is the Frobenius distance `||M_aff - M_r||_F` from the affine fit
(`diag=1`, forbidden nonedges0) to the rank-r matrix after each alternating
projection; 0 would be an exact fit.  R and C results agree to shown digits.
Full data: `checks/minrank_ap_only_results.json`.

| graph | r | R tail | C tail |
|---|---:|---:|---:|
| C5² | 5 | 2.132719 | 2.132171 |
| C5² | 6 | 1.239914 | 1.295986 |
| C5² | 7 | 0.626845 | 0.648367 |
| C7 | 3 | 0.525179 | 0.523503 |
| C7 | 4 | **9.4e-12** | **9.4e-12** |
| C7² | 11 | **2.645751 = √7** | 2.645751 |
| C7² | 12 | **2.236068 = √5** | 2.236068 |
| C7² | 13 | **1.732051 = √3** | 1.732051 |

So C7 gives the clean calibration `minrank_R(C7)=4` (rank3 tail0.525>0,
rank4 exact).  C5² does not return rank5; this is consistent with the prior
`>=7` anchored lower bound (and contradicting the requested rank5 line).
For C7² the minima match the prior Cycle-8 Schur-complement trap values
`7,5,3` for r=11,12,13 exactly.

**L-BFGS combined least-squares runs** (objective
`Σ_forbidden M_ij² + Σ_i(M_ii−1)²`, M=UV^T): the multi-start runs were slow
and several SVDs blew up; the reproducible subset in
`minrank_lbfgs_partial_results.json` is C5² r5/6/7 combined residuals
4.4721/4.3589/4.2426 (R), C7 r3/r4 2.0/1.7321, and C7² r11 6.1644 (R).
They are much worse than the AP tails and do not produce an exact fit.  Prior
Cycle-8 L-BFGS RMS residuals for C7² were .059028 (r11), .049888 (r12 R),
.038643 (r13 R), and .031552 (r13 C); r14 was not found by random ALS but is
covered by the explicit14-clique cover.

### 1.3 Finite fields

No new field search was needed once the prior anchored closure was read.
Recorded status is in `checks/finite_field_status.json`:
- `minrank_F(C7)=4` over all fields.
- `minrank_F(C7²) >= 12` over every field and division ring; `<=14` from the
  explicit14-clique cover.
- Prior circulant-only best ranks for C7²: F2=30, F3=36, F5=36, F7=25
  (C/R=25); C5²: F2/F3/F7=16, F5=9.
- Prior non-circulant ALS never found an exact fit at rank≤14 in F2/F3/F5/F7.
Conclusion: rank≤11 over any small finite field is ruled out by the prior
anchored theorem; no new finite-field construction was found.

## 2. Front 2 — Stage-38 H quotient audit

### 2.1 What is open

- `Research/05_exact_theta_stages/stage38_full_frontier_attack/STAGE38_REPORT.md`
  §3 says `alpha(C_7^5[H_(1,1,2,2,3)]) in [343,378]` stays **OPEN**.
  The graph is the 2,401-vertex hyperplane
  `H={x in F7^5: x0+x1+2x2+2x3+3x4=0}`, 34-regular; theta=401.9427, prior
  Stage23 upper378, linear B343 lower343.  No current record found closes it.
- The **1D quotient** target ≥53 is not open.  Stage 35
  `phase2_track3/S35_3_Q343_AND_CORRIDOR.md` reports exhaustive enumeration of
  all1,153 independent1D lines (125 spectral classes); `alpha(Q343*)=49`
  exactly, and all125 classes max49 (sharp bounds 47/50/49).  Hence a 53-set
  in any 343-vertex quotient does not exist, and `53×7=371` cannot be obtained
  from that route.  We therefore did not rerun quotients.

### 2.2 New full 2,401-vertex CP-SAT attempts

`h11223_cpsat.py` (cold, 600 s, 32 workers): status FEASIBLE, value **303**,
best bound **470**.
`h11223_cpsat_warm.py` (same plus B343 as hint, 600 s, 32 workers):
value **339**, bound **470** (CP-SAT did not retain the343 hint; it remains a
valid independent set, verified separately: B343 has343 vertices and0 edges).
No improvement over the known343 lower bound; no proof.  Current actual
interval therefore remains `[343,378]` (our bound470 is weaker than prior378).
The full graph remains OPEN. The cold303 witness is recovered in `witness_h11223_2401_303.npy`; the deterministic B343 witness is in `witness_h11223_B343.npy` (both verified zero-edge).

## 3. Front 2 — Continuous non-lattice packing

Soft loss `sum_{i<j} max(0,2-||x_i-x_j||_{T7,inf})^2`; coordinates in
`[0,7)^d`; 8 scrambled-Sobol starts for 5D M=368 (Adam 800, then L-BFGS-B),
1 start for 6D M=1120 (Adam 600, then L-BFGS-B).  Full data:
`checks/continuous_m368_d5_results.json`, `continuous_m1120_d6_results.json`.

| scenario | starts | best loss | min-pair L∞ at best | best min-pair over starts |
|---|---:|---:|---:|---:|
| 5D M=368 | 8 | **124.539351** (seed4) | 1.239838 | **1.291911** (seed0) |
| 6D M=1120 | 1 | **724.046492** | 0.962560 | 0.962560 |

Initial losses for 5D were 591–684; Adam reduced to124–150 and L-BFGS-B
stopped after0–1 iterations.  **No start reaches zero overlap**, and the
minimum pair distance stays well below2 (`1.29` at best); after rounding to
Z7^5 these configurations would also have violations.  These are numerical
local minima of a nonconvex soft loss, not global floors.

## 4. Lead assessment

- **Minrank/R, C, Fp:** NO LEAD — rank≤11 is already excluded by the prior
  anchored division-ring zero-pattern theorem; our AP residuals √7,√5,√3
  confirm it numerically.  C5² rank5 calibration is impossible (prior lower≥7;
  Cycle-8 rank8 fit).
- **Stage-38:** the full graph is still open `[343,378]`, but the requested
  quotient target≥53 was already closed at49; no new bound from our 2401v
  CP-SAT runs.  No lead.
- **Continuous packing:** NO LEAD — best5D loss124.54, best min-pair1.29
  (versus threshold2), 6D loss724.05.  Non-lattice gradient optimization does
  not approach a zero-overlap packing.
