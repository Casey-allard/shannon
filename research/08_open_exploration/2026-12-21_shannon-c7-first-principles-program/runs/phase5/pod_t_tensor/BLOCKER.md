# BLOCKER.md (Phase 5 update) — Pod T task-76

**Status: no corridor move; no `Q(T)=3` sound tensor, no certified
`Q~(T)<theta`, no new admissible `H` with `H(T)<theta`. Phase 5 sealed ALL
seven remaining hard P3 candidates and three more hard 77 escape tensors
(E77_2, E77_7, E77_17) plus coordblock_p3_23_ones by exact rational D4
certificates; E77_17 also by Pod V-audited Krawczyk64. Remaining
certificate-less hard set: E77_0, E77_6, E77_10, E77_11, E77_13, E77_16,
E77_24, E77_28, F567 O34_allones (9).**

## 0. Success criterion

A sound C7-fitting tensor `T` (pattern-fitting: P3-star 63 / any of the three
77-support maximal families F357,F367,F567 / higher connected patterns) and a
genuine restriction-monotone multiplicative normalised `H` with
`H(T) < theta(C7)=3.3176672073940954` (equivalently `Q~(T)<theta`).

## 1. The single missing lemma — ML-P5

> **ML-P5.** Exhibit a sound C7-fitting tensor `T` with plain subrank
> **`Q(T)=3`** (necessary: integer, `3=alpha(C7) ≤ Q(T) < theta < 4`) and a
> certified upper bound `Q~(T) < theta(C7)` — equivalently an explicit
> restriction-monotone multiplicative normalised spectral point/`H` with
> `H(T) < theta` (weaker target `<3.5`); **or prove `Q(T) ≥ 4`** (stronger:
> `Q~(T) ≥ 7/2`) **for every sound C7-fitting tensor**, or at least for the
> remaining certificate-less hard candidates: **E77_0, E77_6, E77_10, E77_11,
> E77_13, E77_16, E77_24, E77_28, F567_O34_allones**.

## 2. What is proved / accepted after Phase 5

1. **All-`H` seal:** any `(M1)` monotone, `(M2)` submultiplicative, `(M3)`
   `H(⟨m⟩)≥m` functional satisfies `H(T) ≥ Q~(T) ≥ Q(T)`; exact `Q(T)≥4` seals
   every admissible `H` at `≥4>theta`.
2. **All 7 hard P3 sealed exact rational:** P3rec6,8,10,11,13,15 via A=B
   block-partition ansatz; P3rec9 via partial coordinate+block A=B partition
   (w2; w5 verified all 11 Phase-5 certificates exactly; Pod V verified the
   first 8 and was sent the 3 new ones). With earlier P3rec0,1,5,7,12,14
   coordinate and P3rec2,3,4 block (PodV-verified), every P3 hard escape
   candidate in the Phase-4 catalogue is now exact `Q≥4`.
3. **Hard 77 sealed (7 of 15):** E77_2, E77_7, E77_17 exact rational block /
   partial-partition D4 certificates (w2; w5 11/11 exact; Pod V first 8 +
   new 3 requested); E77_17 additionally Pod V-accepted exact-rational
   Krawczyk64 (own min exact margin `≈2.183927373258343e-7`; w1 exact
   `7.714887109662142e-9`; w5 exact `7.396319396551111e-9`; maps-only rank 64
   ⇒ generic `Q≥4` on a Zariski-open dense subset of its 39-dim support
   stratum); E77_9, E77_20, E77_8, E77_30 Phase-4 Pod V-accepted Krawczyk64.
4. **coordblock_p3_23_ones** exact rational block cert
   `[[0,1,2,3],[4],[5],[6]]` (w2; w5/PodV verified) ⇒ `Q≥4`.
5. **O34_allones:** F357/F367 accepted via repaired 40×40 Krawczyk (Phase 2,
   Pod V exact-rational audit); **F567 remains numeric-only** (general maps
   only rank max ~59; symmetric 37–39; no exact/Krawczyk certificate).
6. **All-`T` threshold:** carried Phase-4 theorem only — every sound P3/77
   tensor with **≤6 nonzero off-diagonal triples (support ≤13)** is
   coordinate-sealed ⇒ `Q(T)≥4` for all `T` on that support with nonzero
   diagonal (P3 and all three 77 families; sharp at 7/O7). **No all-`T` proof
   beyond ≤6 was claimed in Phase 5** (size-7 escape-free blocking supports
   open; w4 final only claims carried ≤6). 11 Phase-1 coordinate-sealed strata
   and T_cover stratum remain. w5 bonus: all-`T` `Q≥4` over F2 for size-21
   slice strata rel(0,±1) (exhaustive 2^14 cyclic tridiagonal nonzero-diagonal
   matrices have rank≥4).
7. **Earlier exact lower bounds:** 16 Phase-1 exact rational points, O7,
   T_Q4 `Q=Q~=4`, w1 weighted special points, dense/generic P3≥21 offdiag,
   77≥35, P4 generic monomial seals, generic full-77 dominance (maps-only rank
   64 witnesses), generic `Q≥4` on E77_9/20/8/30/17 support strata.
8. **Remaining certificate-less hard set (9):** E77_0, E77_6, E77_10, E77_11,
   E77_13, E77_16, E77_24, E77_28, F567_O34_allones. w2: exhaustive coordinate,
   exhaustive full A=B block-partition, exhaustive partial coordinate+block
   A=B partition, and 5500 random ordered full/partial general A,B pairs each
   — no certificate (fixed eval_M). Rank searches (w1/w3): no rank-64 point
   found for these nine; max numeric maps-only ranks E77_0 56–61, E77_6 58–59,
   E77_10 56–59, E77_11 60, E77_13 59, E77_16 58–59, E77_24 56–58, E77_28
   56, F567 O34 58–59; w3 rectangular/cokernel interval Newton for r<64 not
   produced (honest). All D4 residuals ~1e-16..1e-15 (diagnostic).
9. **Errata kept retracted:** w2 Phase-4 exhaustive A=B block/random-AB
   "no certificate" scan invalid (eval_M bug); w3 original 36×36 O34 Krawczyk
   invalid; w5 containment `im(L_T)⊆im(J_maps)` tangent-only retracted;
   combined `[δT|maps]` rank-64 not sufficient; w4 border/Koszul LBs are not
   subrank bounds; PHASE2 combined-rank wording invalid; w4 rank-count slip
   fixed (10 `(7,6,7)` + 2 `(7,7,6)` = 12). w4 extended screen partial: 55
   provisional flags, 24 refined all ≤2.17e-10 (most ≤1e-12), w5 4 P3 flags
   refined to ~1e-16 ⇒ shallow-optimization artifacts, no confirmed D4 failure
   / no `Q=3`; remaining 31 flags unrefined/open.

## 3. Live locus after Phase 5

- **Nine remaining certificate-less hard candidates:** E77_0, E77_6, E77_10,
  E77_11, E77_13, E77_16, E77_24, E77_28 (all hard 77 escape supports; incl.
  rank-(7,7,5) E77_6,13,16,28), and **F567 O34_allones**. Need exact
  `D4`/Krawczyk64 (or other exact real certificate), or `Q=3` witness, or
  structural `Q≥4` proof.
- **All-`T` threshold beyond ≤6 off-diagonal triples:** open; size-7
  escape-free coordinate-blocking supports numerous (partial enumeration ≥475
  P3 before stop; full classification open). No all-`T` proof beyond carried
  ≤6; earlier draft |O|=7 conditional reasoning not claimed/not audited.
- **Extended D4-failure screen:** partial (~450/594); remaining 31 provisional
  flags unrefined; full screen open. No `Q=3` signal so far.
- **All-`H`/spectral route:** no new `H` in window. Cut ranks/cut integral,
  CVZ/support/slice ranks, integer ranks, fixed-basis entropy, flattening/Rényi
  entropies, analytic rank, Koszul-ratio all closed. Only sparse `Q~` escape
  (or structural `Q≥4` proof / `Q~≥7/2` theorem) remains on this track.
- **Higher-order P4/P5 sparse escape and non-monomial degenerations:** open.

## 4. Dead ends / non-routes (closed)

- Cut ranks / arithmetic Gaussian cut integral / directional chains /
  two-cluster collapse / convex envelope: `≥4` on every sound tensor/placement;
  envelope U supermultiplicative.
- CVZ `F_theta`, Strassen `ρ^θ`, asymptotic slice rank `≥ H_f(C7)=7/2`;
  integer ranks `≥4` (Stage-34).
- Flattening entropy and Rényi-α flattening entropies (α=2,3,5,∞) fail M1;
  F2 analytic rank fails M3 (`ar(<2>)=log2(16/9)=0.830<2`); Koszul-ratio fails
  M2; fixed-basis support entropy not monotone; monotone moment-polytope
  functionals sup `F_theta` `≥3.5`.
- Dense/generic P3/77/P4 sealed `≥4`; T_cover every spectral point =4; T_clique
  S30-3C.1 (all-ones/dense only).
- Finite-level-only numbers: not spectral points; excluded.
