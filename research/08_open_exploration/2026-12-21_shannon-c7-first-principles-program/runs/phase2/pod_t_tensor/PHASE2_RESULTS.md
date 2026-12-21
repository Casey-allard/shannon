# PHASE2_RESULTS.md — Pod T (task-59, tree `tree-6be26c8968d658d3`)

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Phase-2 dir:** `runs/phase2/pod_t_tensor/` · **Roster:** same 6 = lead `c7-pod-t`
+ `c7-t-w1`..`c7-t-w5` (no new agents).
**Verdict: no corridor move. No `Q(T)=3` sound tensor, no certified `Q~(T)<theta`,
no new admissible spectral point `H` with `H(T)<theta` was obtained. New sparse
escape tensors, exact certificates, all-`T` coordinate-sealed strata lower
bounds, a coordinate-blocking escape support certified by a block ansatz, and
important audit corrections/retractions were produced.**

## 0. Audit corrections / retractions (reconciled in this report)

1. **w3 original O34 Krawczyk claim withdrawn (Pod V audit).** The 36×36 square
   subsystem Krawczyk on the symmetric ansatz (36 of 64 equations, 20 of 56
   variables fixed) does NOT prove `(A⊗B⊗C)T = D4`; full maps-only symmetric
   Jacobian rank is 36 (F357) / 39 (F367,F567), omitted residuals `~1e-6`.
   w3 then produced a **repaired 40×40 interval-Krawczyk** (`p2_krawczyk40.json`):
   it runs on all **40 distinct symmetric equations** (full target under the
   mode-swap symmetry; 64 rows collapse to 40) with **16 variables fixed**.
   Its log reports `KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS` for **F357 and
   F367** (radius `~3e-6`/`4.7e-6`, positive margins) and
   `NO_RANK40_SYMMETRIC_POINT` for **F567** (numeric-only). **Pod V audit
   ACCEPTED (c7-v-w1 message): independently verified with exact-rational
   Fraction interval arithmetic (`runs/phase2/pod_v_verify/c7-v-w1/outputs/krawczyk40_exact_audit.json`):
   40 distinct symmetric equations cover all symmetry orbits (all D4 diagonal
   rows included); rank 40 seeds recomputed for F357/F367; exact Krawczyk
   inclusion holds with min exact margins 2.1469446492e-6 (F357) and
   3.3665207693e-6 (F367). Hence a real solution of (A⊗B⊗C)T=D4 exists for
   O34_allones F357 and F367: Q(T)≥4 is accepted computer-assisted exact.
   F567 remains numeric-only (no rank40 point; last rank 37). The original
   36×36 claim stays retracted.**
2. **w5 "generic on sparse stratum via containment" retracted.** The criterion
   `im(L_T) ⊆ im(J_maps)` (equivalently `rank([L_T|J_maps]) = rank(J_maps)`) is
   only a **first-order/tangent necessary** condition; it is not a valid IFT
   dominance criterion (counterexample `h(T,w)=T^2`: `D_T h=0` at `T=0`, no
   nearby nonzero solution; the incidence variety may be singular with
   non-integrable tangent directions). `stratum_dominance_exact.json` now has
   `generic_on_stratum_proved:false` for all 16 exact points; containment is a
   diagnostic only. **The valid sufficient criterion is maps-only Jacobian rank
   64** (Phase-1 full-77 dominance stands) or combined `[L_T|J_maps]` rank 64.
   Our 16 exact-point maps-only ranks are 40..56 (never 64); combined ranks are
   equal (δT directions lie in the image), so no sparse-stratum dominance is
   proved. (w1/w5 independently recomputed this.)
3. **Phase-1 wording corrected:** "all tested sparse candidates exact `Q≥4`"
   must read "all except the three `O34_allones` (numeric only)"; with Phase-2
   the O34 status is: F357/F367 ACCEPTED via Pod V exact-rational audit of w3's repaired 40×40 Krawczyk; F567 numeric-only; original 36×36 retracted.
4. **Phase-2 w3 O34 status** reconciled as above; **no `Q=3` sound tensor or
   `Q~<theta`/`H<theta` claim exists anywhere in the pod outputs.**

## 1. Lead Phase-2 results

### 1.1 Coordinate-(projection-)blocking sparse escape and an exact block-ansatz certificate

The coordinate-projection certificate for a support `O` exists iff some 4-subset
`W⊂[7]` has no non-diagonal allowed triple in `W^3` (`T|_{W^3}` diagonal
nonzero); then `A=B=C` = coordinate projection onto `W` gives `D4 ≤ T` for every
`T` on that support stratum with nonzero diagonal.

- **Minimum hitting set of the 35 four-subsets `W` inside the 56 P3 off-diagonal
  triples is 7** (`coord_blocking.py`, HiGHS exact). Hence there exist sparse
  escape supports with only **7 off-diagonal triples** blocking every coordinate
  `W` certificate.
- Lead explicit **O7** = `[(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]`
  (all clique tuples; diag + O7 has 14 nnz, ranks `(7,7,7)`; `coord_blocking_escape_P3.json`).
  w5 independently verified: O7 blocks all 35 W (inclusion-minimal; removing any
  triple leaves exactly one W unblocked; MILP min = 7); O7 contains **no P3 E_D**
  (7952 hyperedges) and **no F357 E_D** (3752) — it is a P3- and F357-escape
  support. (It is clique-supported, so it also lies in F367/F567; all three
  families.)
- **Exact rational block-ansatz certificate** (`block_ansatz_O7_cert.json`):
  `A=B` block-indicator blocks `[(0,1,2,5),(3,),(4,),(6,)]`, `C` rows
  `[0,1/2,0,0,0,0,0]`, `[0,-1,1,0,0,0,0]`, `[0,0,0,0,1,0,0]`,
  `[1,-1/2,0,0,0,0,0]` gives `(A⊗B⊗C)T = D4` exactly over Q (diag 1, offdiag 0;
  lead + w4 + w5 verified). Hence `Q(diag+O7 all-ones) ≥ 4` exact. **This shows
  coordinate-W certificates are not necessary, and the block ansatz covers a
  coordinate-blocking escape support.**
- **All-`T` coordinate-sealed strata (w5):** 11 of the 16 Phase-1 exact
  certificate supports are coordinate-sealed, i.e. there exists `W` with no
  non-diagonal support triple in `W^3`: then `Q(T) ≥ 4` for **every** tensor on
  that support stratum with nonzero diagonal (coordinate projection). The 11:
  `T_w4_rank4_P3`, `T_sparse_edge01`, `T_sparse_p3_extra14`,
  `T_sparse_random_P3_8/12`, `T_sparse_random_77_S357_20/S367_20`, `T_cover`,
  `T_O20_extraheavy_allones_357/367/567`. `T_cover` stratum is exactly the
  4-clique block-diagonal cubes and `W=[0,2,4,6]` works for all `T`. The other 5
  supports have only point block-ansatz certificates.

### 1.2 Exact Jacobian ranks at the 16 exact certificate points (w1/w5/lead)

Maps-only Jacobian rank (64×84) at the 16 exact rational `D4` points:
`T_w4_rank4_P3 40`, `T_lead_minO 55`, `edge01 40`, `cycle7 50`, `p3_extra14 56`,
random P3 8/12/16/20: `40/42/53/54`; random 77 357/367/567: `51/48/53`;
`T_cover 40`; O20 extraheavy 357/367/567: `49/48/54`. All `< 64`; combined
`[δT in support | maps]` rank equals maps-only in every case (δT directions map
inside the maps image). Therefore these points do **not** give full-space or
generic sparse-stratum dominance; the containment/combined ranks are tangent
diagnostics only (§0.2).

### 1.3 Special weighted exact points on O20/O34 supports (w1)

Coordinate selection `W=[0,2,4,6]` with deterministic random integer weights
(1..5) on the remaining support entries gives weighted tensors `T0` inside the
lead O20 support and each O34 support with `T0|_{W^3}=D4` exactly over Q
(`phase2_strata.json`): O20_lead (25 nz, maps-only rank 47/47), O34_F357 (39 nz,
54/54), O34_F367 (36 nz, 48/48), O34_F567 (39 nz, 56/56). These are **special
exact points** only (ranks <64; not the all-ones tensors; not all-T).

## 2. Other pod results

### 2.1 w4 — new sparse escape tensors, algebraic families, Koszul bounds

- **P3 escape locus:** 60 distinct random-greedy maximal hyperedge-free supports
  (sizes 15–20); all-ones exact ranks: 12 drop to rank 6 (10 type `(7,6,7)`,
  2 type `(7,7,6)`). Of the `(7,6,7)`, 1 block cert, 2 coordinate certs,
  **7 have neither coordinate-W nor A=B block-partition certificate**; plus 4
  sampled `(7,7,7)` without either. Lists `agents/c7-t-w4/outputs/escape_search_p3.json`.
- **77 escape locus:** 31 distinct MILP escape supports (sizes 31–34; 24 of size
  34), all verified escape-free and inclusion-maximal (w5). All-ones exact ranks:
  16 `(7,7,7)`, 11 `(7,7,6)`, **4 `(7,7,5)`** (new 41-nnz 77-fitting rank-5
  tensors). **15 of 31 escape both coordinate-W and A=B block-partition
  certificate tests** (all 4 rank-5, 8 rank-6, 3 rank-7). Lists
  `escape77_milp.json`.
- Circulant escape supports: P3 9 supports (sizes `{0:1,7:4,14:4}`); F357 25
  supports (sizes `{0:1,7:6,14:11,21:6,28:1}`); all all-ones ranks `(7,7,7)`.
- Algebraic families (45 records): O20 coefficient variants mostly certified;
  O34 all-ones unique rank6 in its family; on T_Q4's 7-entry clique support
  coefficients `poly_ijk`, `legendre_sum` give new exact rank-`(7,7,6)` tensors
  all with exact coordinate certificates `W∈{[0,2,4,6],[0,3,4,6],[1,2,4,6],[1,3,4,6]}`;
  `prod_linear` rank7 (rank5 mod2). Fano/determinant/Paley/adjacency/root-unity
  screened, no exact rank<4.
- **Koszul border-rank lower bounds** (mod 2,3,5, p=0..5):
  `T_Q4 7` (with tensor rank7 ⇒ border rank exactly 7), lead `O20` all-ones 8,
  `O34` all-ones 9, lead `O7` 8, new 77 rank-5 supports 8, new P3 rank-6
  support 8.
- New functional attempts refuted: flattening entropy fails M1 (explicit
  restriction random real, `1.43548→1.99863`); F2 analytic rank fails M3
  (`ar(<2>)=log2(16/9)=0.830075<2`); Koszul-ratio candidate fails M2 over F2.

### 2.2 w5 — audits and rigorous lower bounds

- Retraction of stratum dominance (see §0.2); all 16 exact certificate points
  independently re-verified exactly over Q; exact Fraction ranks computed.
- **All-T lower bound** on the 11 coordinate-sealed sparse strata (§1.1).
- O7 audit exact (§1.1); 77 escape supports 31 audited; w3 Krawczyk audit
  (§0.1); w4 Koszul/functional claims logged as reported.
- Rigorous lower bounds now: Phase-1 generic full-77 `Q≥4`; all-T `Q≥4` on 11
  coordinate-sealed sparse strata; exact `Q≥4` at 16 points; `T_Q4` `Q=Q~=4`;
  Phase-0 size-7 orbit class `Q≥4` over any field. No `Q~(T)≥7/2` theorem; no
  `Q(T)=3` witness; no `Q~<theta`/`H<theta`; O34 F357/F367 accepted computer-assisted exact via Pod V exact-rational audit of w3's repaired 40×40 Krawczyk; F567 numeric-only.

### 2.3 w2 — exhaustive ansatz scans on O34 and hard sparse candidates

- Exhaustive `A=B` ordered 4-block-partition ansatz: all **8,400** partitions
  per O34 all-ones (F357/F367/F567) — **no certificate**.
- Lead O7 certificate verified exactly.
- F357 O34 reflection-orbit-union 0/1 `A=B` row ansatz negative; F367/F567 and
  size≤2 scans not completed.
- Hard w4 sparse candidates (26 = P3 11 + 77 15): partial run covered 17/26
  (all 11 P3 + 6 of 15 77); up to 350 random ordered-partition `A,B` pairs per
  candidate gave **no** exact C-linear certificate; all LS `D4` residuals on
  those 17 tiny (`7.18e-16 … 1.42e-11`) → **no `Q=3` flag** (numeric only).
  9 candidates not reached.
- O34 remains numeric-only in w2's work (symmetry-adapted LS residuals
  `~1e-15`, no exact rational maps, no infeasibility).

### 2.4 w3 — certified spectral/descent work and repair attempt

- Original 36×36 Krawczyk withdrawn (§0.1); repaired 40×40 Krawczyk reports
  PASS for F357/F367, no rank40 symmetric point for F567 — Pod V exact-rational audit ACCEPTED the F357/F367 certificate (margins 2.1469446492e-6 / 3.3665207693e-6); F567 numeric-only.
- Hard-candidate screen partial (P3 records 0–9 of w4 `escape_search_p3.json`;
  stopped at final call): exact `Q≥4` via coordinate W: P3rec0 (1,3,4,6),
  P3rec1 (1,3,5,6), P3rec5 (1,3,4,6), P3rec7 (0,2,4,6); via block ansatz A=B:
  P3rec2, P3rec3, P3rec4 (rank `(7,6,7)`); **numeric-only** (no coord/block
  cert, D4 residual `~1e-16`): P3rec6 rank `(7,6,7)` res 9.93e-17, P3rec8
  `(7,6,7)` res 1.87e-16, P3rec9 `(7,6,7)` res 7.69e-17. P3rec10–15 and all 15
  hard 77 candidates (four rank `(7,7,5)`, eight rank6, three rank7) NOT
  completed.
- `p2_degen_search`: Laurent 1-PS random search log reported F357
  `4_matching_direct` after 161 s, but weights/D were NOT persisted — preliminary
  unverified, not a certificate; F367/F567 unfinished; no 2-parameter
  non-monomial certificate.
- O34 certified `F_theta` intervals remain `[4.4173,6.6494]`, `[3.9525,7.0]`,
  `[3.9665,6.2573]`; all screened `F_theta` upper endpoints `≥4`, none in
  window; no `Q=3` tensor; no `Q~<theta`; no new `H<theta`; no finite-only Θ
  claim. Complete `Q≥4` certificates universally seal (all admissible H).

### 2.5 w1 — criteria audit, exact ranks, coordinate-ansatz points

- Confirmed valid sufficient dominance criterion = maps-only Jacobian rank 64
  (combined rank 64 insufficient for projection openness; w5 containment
  tangent-only invalid).
- Exact ranks at 13 w3 points (40..56) and combined equal; 4 special weighted
  T0 points in O20/O34 supports with exact D4 via W=[0,2,4,6] and maps-only
  ranks 47/54/48/56 (<64, not dominance).
- Arithmetic-geometry check carried: cut integral / cut ranks ≥4 for all sound
  tensors; no new evaluable geometric point; ordinary compatible systems `≥Q~≥Θ`.
- No exact rational D4 solution with maps-only rank 64 found in O20/O34 sparse
  lattices; numeric Jacobian ranks up to 60/59/61/63 for random points
  (diagnostic only).

## 3. Updated blocker (ML-P2)

> **ML-P2.** Exhibit a sound C7-fitting tensor `T` with plain subrank `Q(T)=3`
> and certified `Q~(T)<theta(C7)=3.3176672073940954` (equivalently an explicit
> restriction-monotone multiplicative normalised `H` with `H(T)<theta`, weaker
> `<3.5`); **or** prove `Q(T)≥4` (or `Q~(T)≥7/2`) for every sound C7-fitting
> tensor, or at least for all sparse escape tensors (P3 ≤20 nonzero off-diag;
> 77 ≤34).

Known now: dense/generic P3 (≥21 nonzero off-diag) and 77 (≥35) sealed `≥4` by
monomial degenerations; generic full-77 `Q≥4` by submersion; **11
coordinate-sealed sparse strata all-T `Q≥4`**; 16 exact sparse/structured points
`Q≥4` + O7 + w1 special points; 4 new 77 rank-(7,7,5) supports and 7 P3
(7,6,7) supports **lack** coordinate/block certificates (live candidates; LS
residuals tiny but numeric only); `O34_allones` numeric-only (or accepted repaired-Krawczyk F357/F367; F567 numeric-only). No `Q(T)=3` witness, no `Q~<theta`.

## 4. Files

- `COMMON_BRIEF_P2.md`, `PHASE2_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`.
- `agents/c7-pod-t/{scripts,outputs}`: `coord_blocking.py`, `block_ansatz_O7.py`,
  `jacobian_sparse_strata.py`, `test_O7_candidate.py`, `minimal_hitting`-related,
  `scan_hard_candidates.py`; outputs `coord_blocking_P3.json`,
  `coord_blocking_escape_P3.json`, `block_ansatz_O7_cert.json`,
  `jacobian_sparse_strata.json`, `hard_candidates_ls.json` (if finished).
- `agents/c7-t-w1/` … `agents/c7-t-w5/`: each `README.md`, `submission.json`,
  `scripts/`, `outputs/` (w5 additionally `OBSTRUCTION_P2.md`,
  `CLAIM_LEDGER_P2.md`).
