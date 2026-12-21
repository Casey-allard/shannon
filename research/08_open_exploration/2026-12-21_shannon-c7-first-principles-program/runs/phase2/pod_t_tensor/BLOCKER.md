# BLOCKER.md (Phase 2 update) — Pod T task-59

**Status: no corridor move; no `Q(T)=3` sound tensor, no `Q~(T)<theta`, no new
admissible `H` with `H(T)<theta`. Lower bounds extended; two Phase-2 overclaims
retracted (w3 36-row Krawczyk; w5 tangent stratum dominance).**

## 0. Success criterion

A sound C7-fitting tensor `T` (pattern-fitting: P3-star 63 / one of the three
77-support maximal families F357,F367,F567 / higher connected patterns) and a
genuine restriction-monotone multiplicative normalised `H` with
`H(T) < theta(C7)=3.3176672073940954` (equivalently `Q~(T)<theta`).

## 1. The single missing lemma — ML-P2

> **ML-P2.** Exhibit a sound C7-fitting tensor `T` with plain subrank
> **`Q(T)=3`** (necessary: integer, `3=alpha(C7) ≤ Q(T) < theta < 4`) and a
> certified upper bound `Q~(T) < theta(C7)` — equivalently (Strassen duality
> `Q~ = inf_φ φ(T)`) an explicit restriction-monotone multiplicative normalised
> spectral point/`H` with `H(T) < theta` (weaker target `<3.5`); **or prove
> `Q(T) ≥ 4`** (stronger: `Q~(T) ≥ 7/2`) **for every sound C7-fitting tensor**,
> or at least for all sparse escape tensors (P3 ≤20 nonzero off-diagonal triples;
> 77 ≤34).

## 2. What is proved / rigorously established after Phase 2

1. **All-`H` seal:** any `(M1)` monotone, `(M2)` submultiplicative, `(M3)`
   `H(⟨m⟩)≥m` functional satisfies `H(T) ≥ Q~(T) ≥ Q(T)`; exact `Q(T)≥4` seals
   every admissible `H`.
2. **Dense/generic seals:** P3 ≥21 nonzero off-diag and 77 ≥35 sealed at `≥4` by
   monomial `⟨4⟩≤_deg` (hitting-set bounds 36/56, 36/70). P4 generic sealed.
3. **Generic full-77 dominance (Phase 1, valid):** `Q(T)≥4` on a nonempty
   Zariski-open dense subset of each 77-support space (maps-only Jacobian rank
   64 at exact rational/integer witnesses; implicit-function theorem).
4. **All-`T` lower bound on 11 coordinate-sealed sparse strata (w5):** if a
   support stratum has a 4-subset `W` with no non-diagonal support triple in
   `W^3`, then coordinate projection onto `W` gives `D4 ≤ T` for **every**
   tensor on that stratum with nonzero diagonal ⇒ `Q(T)≥4` for all such `T`.
   Includes `T_cover` stratum, `T_w4_rank4_P3`, `T_sparse_edge01`,
   `T_sparse_p3_extra14`, random P3 8/12, random 77 S357_20/S367_20,
   O20-extraheavy 357/367/567.
5. **Exact `Q≥4` at 16 Phase-1 sparse/structured points + O7 + w1 special
   points:** explicit rational `D4 ≤ T` certificates (w3, w4, w5, lead
   re-verified). O7 (7-offdiag coordinate-blocking, P3+F357 escape, clique
   supported) exact block-ansatz certificate; w1 exact weighted `T0` points in
   O20/O34 supports via W=[0,2,4,6].
6. **`T_Q4` has `Q=Q~=4` exactly** (flattening ranks (7,7,4); `D4≤T` via
   projection; cut rank 4 bounds `Q~≤4`).
7. **Koszul border-rank lower bounds (w4):** `T_Q4` 7 (border rank exactly 7),
   lead `O20` all-ones 8, `O34` all-ones 9, lead `O7` 8, new 77 rank-5 supports
   8, new P3 rank-6 support 8 (mod 2,3,5; p=0..5).
8. **New sparse escape catalog:** 60 P3 maximal escape supports (sizes 15–20;
   12 rank-drop to 6; 7 `(7,6,7)` + 4 `(7,7,7)` with no coordinate/block cert),
   31 77 MILP escape supports (sizes 31–34; 4 rank `(7,7,5)`, 11 rank6, 16
   rank7; 15/31 without coordinate/block cert), circulant escape counts.
9. **Corrections/retractions recorded:** original w3 36-row Krawczyk invalid;
   w5 containment/rank-equality stratum dominance tangent-only invalid; w1/w5
   recomputed maps-only ranks 40..56 <64 at the 16 exact points; combined δT
   ranks equal maps-only. **Repaired w3 40×40 Krawczyk** (all 40 distinct
   symmetric equations, 16 fixed vars) claims PASS for F357/F367 and NO_RANK40
   for F567 — **Pod V exact-rational interval audit ACCEPTED F357/F367**
   (krawczyk40_exact_audit.json; exact margins 2.1469446492e-6 / 3.3665207693e-6)
   ⇒ real D4 restriction, Q(T)≥4 computer-assisted exact for O34_allones F357,
   F367; **F567 remains numeric-only**; original 36×36 claim stays retracted.

## 3. Where the gap is now (live locus)

- **Sparse `P3` escape supports:** ≤20 nonzero off-diagonal triples (support
  ≤27). Hard subcase: supports with no coordinate-W and no A=B block certificate
  — e.g. `P3rec6/8/9` rank `(7,6,7)` (numeric D4 residual `~1e-16`), 4 sampled
  `(7,7,7)`. Need exact certificate or proof `Q≥4` for all such, or `Q=3` member.
- **Sparse `77` escape supports:** ≤34 nonzero off-diagonal triples (support
  ≤41). Hard subcase: 15/31 non-coordinate/block; especially four rank
  `(7,7,5)` 41-nnz tensors, 8 rank6, 3 rank7. Need exact `D4` maps (e.g.
  general `A,B` partitions, symmetry-reduced rational solving, corrected
  Krawczyk if a full-rank (≥64) point exists) or `Q=3`.
- **`O34_allones`:** F357/F367 accepted computer-assisted exact via Pod V
  exact-rational audit of repaired 40×40 Krawczyk (Q(T)≥4); F567 remains
  numeric-only. No exact rational maps (w2 8400 block ansatz/family negative;
  w1 random ansatz negative).
- **General theorem:** `Q(T)≥4` for all sound C7-fitting tensors (or all sparse
  escape) is open. A proof would close the tensor-spectral-point route at
  `H≥4>theta`; otherwise a `Q(T)=3` tensor with `Q~<theta` is required.
- **Higher-order** sparse escape (P4/P5) and non-monomial degenerations beyond
  4-minimizer coordinate weights remain unclassified.

## 4. Dead ends / non-routes (closed)

- Cut ranks / arithmetic Gaussian cut integral / directional chains / two-cluster
  collapse / convex envelope: `≥4` on every sound tensor/placement; envelope U
  supermultiplicative.
- CVZ `F_theta`, Strassen `ρ^θ`, asymptotic slice rank `≥7/2`; integer ranks `≥4`
  (Stage-34).
- Flattening entropy fails M1; F2 analytic rank fails M3 (`ar(<2>)=0.830`<2);
  Koszul-ratio fails M2; fixed-basis support entropy not monotone; monotone
  moment-polytope functionals are sup `F_theta` `≥3.5`.
- Dense/generic P3/77/P4 sealed `≥4`; T_cover every spectral point =4; T_clique
  S30-3C.1.
- Finite-level-only numbers: not spectral points; excluded.
