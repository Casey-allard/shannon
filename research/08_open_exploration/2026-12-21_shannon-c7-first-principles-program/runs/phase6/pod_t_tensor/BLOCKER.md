# BLOCKER.md (Phase 6 update) — Pod T task-82

**Status: no corridor move; no `Q(T)=3` sound tensor, no certified
`Q~(T)<theta`, no new admissible `H` with `H(T)<theta`. Phase 6 discovered a
mode-swap symmetry on all nine remaining hard candidates and used the
symmetry-reduced 40×40 Krawczyk to seal four more: E77_0, E77_10, E77_11,
E77_24 (exact-rational accepted). Remaining certificate-less hard set is 5:
E77_6, E77_13, E77_16, E77_28, F567_O34_allones.**

## 0. Success criterion

A sound C7-fitting tensor `T` (pattern-fitting: P3-star 63 / any of the three
77-support maximal families F357,F367,F567 / higher connected patterns) and a
genuine restriction-monotone multiplicative normalised `H` with
`H(T) < theta(C7)=3.3176672073940954` (equivalently `Q~(T)<theta`).

## 1. The single missing lemma — ML-P6

> **ML-P6.** Exhibit a sound C7-fitting tensor `T` with plain subrank
> **`Q(T)=3`** (necessary: integer, `3=alpha(C7) ≤ Q(T) < theta < 4`) and a
> certified upper bound `Q~(T) < theta(C7)` — equivalently an explicit
> restriction-monotone multiplicative normalised spectral point/`H` with
> `H(T) < theta` (weaker target `<3.5`); **or prove `Q(T) ≥ 4`** (stronger:
> `Q~(T) ≥ 7/2`) **for every sound C7-fitting tensor**, or at least for the
> five remaining certificate-less hard candidates: **E77_6, E77_13, E77_16,
> E77_28, F567_O34_allones**.

## 2. What is proved / accepted after Phase 6

1. **All-`H` seal:** any `(M1)` monotone, `(M2)` submultiplicative, `(M3)`
   `H(⟨m⟩)≥m` functional satisfies `H(T) ≥ Q~(T) ≥ Q(T)`; exact `Q(T)≥4` seals
   every admissible `H` at `≥4>theta`.
2. **NEW symmetric Krawczyk40 seals (Phase 6):** all nine remaining candidates
   have a mode-swap symmetry (E77_0,6,10,11,13,16,24,28: swap01; F567_O34:
   swap12); the 64 target equations collapse to 40 distinct orbits (16 fixed +
   24 pairs). Symmetric ansatz (swapped maps equal M, remaining C; 56 vars)
   with Krawczyk on all 40 distinct equations (16 fixed vars) was accepted
   for **E77_0, E77_10, E77_11, E77_24**:
   - Pod V `c7-v-w1` exact-rational Fraction audits (own margins):
     E77_0 `≈2.818239176955363e-7`, E77_10 `≈2.3831774050962228e-7`,
     E77_11 `≈7.665708610264802e-8`, E77_24 `≈7.93874187594596e-8`;
   - w1 exact-rational audits (r=1e-10): margins `9.999910681917045e-11`,
     `9.998524162628312e-11`, `9.999931378503973e-11`,
     `9.999801810966952e-11`; w5 exact audits for E77_0,10,11 agree;
   - w1 also found **full 64×84 maps-only Jacobian rank = 64** at the persisted
     rational centers for all four ⇒ full general submersion/generic-stratum
     dominance also holds at these points (`Q≥4` on a nonempty Zariski-open
     dense subset of the support stratum).
   - **w2** independently found a new exact rational symmetric certificate for
     E77_10 (M rows and C rows; exact contraction over Q) — redundant.
   ⇒ `Q(T)≥4`, `H(T)≥4` for every admissible `H` on E77_0,10,11,24.
3. **Remaining five (E77_6, E77_13, E77_16, E77_28, F567_O34_allones) are
   numeric-only:** symmetric Krawczyk40 no pass (rank-40 points only at high
   residual ~1e-5 near-solutions); w1 converged symmetric scans max rank 39
   for all five; general non-symmetric maps-only numeric ranks remain ≤60
   (E77_6 59, E77_13 59, E77_16 59, E77_28 56, F567 59) so no general rank-64
   point; w2 signed row-dictionary symmetric search (442 rows, 6500 trials
   each) found no certificate; exact residuals tiny ~1e-16 (diagnostic).
4. **Earlier sealed:** all 7 hard P3; hard 77 = E77_2,7,8,9,17,20,30 + now
   E77_0,10,11,24; coordblock_p3_23_ones; O34 F357/F367 (repaired 40×40);
   E77_9,20,8,30,17 Krawczyk64; O7; T_Q4 (`Q=Q~=4`); 16 Phase-1 points; w1
   weighted points; E77_10 symmetric rational.
5. **All-`T` threshold:** carried Phase-4 theorem only — every sound P3/77
   tensor with **≤6 nonzero off-diagonal triples (support ≤13)** is
   coordinate-sealed ⇒ `Q(T)≥4` for all `T` on that support with nonzero
   diagonal (P3 and all three 77 families; sharp at 7/O7). **No all-`T` proof
   beyond ≤6 was claimed** (w4 final; size-7 escape-free blocking supports
   open; draft |O|=7 argument not claimed/audited). 11 Phase-1
   coordinate-sealed strata and T_cover stratum carried. w5 F2-only bonus
   substantiated: exhaustive 2^14 F2 cyclic-tridiagonal nonzero-diagonal
   matrices have rank distribution {4:49,5:2226,6:9235,7:4874}, min 4 ⇒
   all-`T` `Q≥4` over F2 on size-21 slice strata rel(0,±1) and rel(±1,0)
   (no claim other fields).
6. **Extended D4 screen complete (w4):** 594/594 candidates; 57 provisional
   flags (56 algebraic coeff families on size-7 blocking supports + one random
   at 1.08e-11); 55 refined: 51/55 ≤1e-11; four above (2.20e-8, 7.87e-9,
   2.17e-10, 1.58e-10); one outlier resolved to 2.85e-16; remaining outliers
   unrefined (open). **No confirmed D4 failure; no Q=3 signal.**
7. **No new admissible H:** cut-combination entropy H_min fails M1
   (`1.4355→1.5449`); H_max/2^{sum H_i} not validated; Rényi/entropy M1,
   analytic rank M3, Koszul-ratio M2 all fail; arithmetic cut functionals ≥4.
8. **Errata kept retracted:** w2 Phase-4 block/random-AB negative scan
   (`eval_M` bug); w3 original 36×36 O34 Krawczyk; w5 containment tangent-only;
   combined-rank criterion; w4 border/Koszul LBs not subrank bounds; PHASE2
   combined-rank wording invalid; w4 rank-count slip fixed (10+2=12); draft
   |O|=7 all-T argument not claimed; lead stray `.npy` removed; w3 phase-5
   stale statuses superseded.

## 3. Live locus after Phase 6

- **Five remaining certificate-less hard candidates:** E77_6, E77_13,
  E77_16, E77_28 (hard 77 escape supports; incl. four rank-(7,7,5)? — E77_6,
  E77_13, E77_16, E77_28 are the four rank-(7,7,5) supports!), and
  F567_O34_allones. Need exact `D4`/Krawczyk certificate (symmetric rank-40
  point with residual tending to 0 or another exact rational certificate), or
  `Q=3` witness, or structural `Q≥4` proof.
- **All-`T` threshold beyond ≤6 off-diagonal triples:** open; size-7
  escape-free blocking supports numerous; no proof beyond carried ≤6.
- **Outlier flags:** 4 flags >1e-11 after refinement (largest 2.2e-8) and
  `77rec30_rnd1` unresolved/open; no confirmed D4 failure.
- **Higher-order P4/P5 sparse escape and non-monomial border degenerations:**
  open.
- **All-`H`/spectral route:** no new `H` in window; cut/CVZ/slice ranks,
  integer ranks, entropy/Rényi/analytic rank/Koszul-ratio all closed. Only
  sparse `Q~` escape (or structural `Q≥4` proof / `Q~≥7/2` theorem) remains on
  this track.

## 4. Dead ends / non-routes (closed)

- Cut ranks / arithmetic Gaussian cut integral / directional chains /
  two-cluster collapse / convex envelope: `≥4` on every sound tensor/placement;
  envelope U supermultiplicative.
- CVZ `F_theta`, Strassen `ρ^θ`, asymptotic slice rank `≥ H_f(C7)=7/2`;
  integer ranks `≥4` (Stage-34).
- Flattening/Rényi entropies fail M1; F2 analytic rank fails M3
  (`ar(<2>)=log2(16/9)=0.830<2`); Koszul-ratio fails M2; fixed-basis entropy
  not monotone; monotone moment-polytope functionals sup `F_theta` `≥3.5`;
  cut-combination entropy H_min fails M1.
- Dense/generic P3/77/P4 sealed `≥4`; T_cover every spectral point =4; T_clique
  S30-3C.1 (all-ones/dense only).
- Finite-level-only numbers: not spectral points; excluded.
