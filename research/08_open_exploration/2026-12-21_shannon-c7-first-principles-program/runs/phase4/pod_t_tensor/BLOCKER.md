# BLOCKER.md (Phase 4 update) — Pod T task-69

**Status: no corridor move; no `Q(T)=3` sound tensor, no certified
`Q~(T)<theta`, no new admissible `H` with `H(T)<theta`. Phase 4 sealed one more
hard sparse 77-escape tensor (E77_9, Pod V-audited) and produced a new all-`T`
support-size threshold; F567 O34 and the remaining hard P3/77 candidates stay
numeric-only.**

## 0. Success criterion

A sound C7-fitting tensor `T` (pattern-fitting: P3-star 63 / any of the three
77-support maximal families F357,F367,F567 / higher connected patterns) and a
genuine restriction-monotone multiplicative normalised `H` with
`H(T) < theta(C7)=3.3176672073940954` (equivalently `Q~(T)<theta`).

## 1. The single missing lemma — ML-P4

> **ML-P4.** Exhibit a sound C7-fitting tensor `T` with plain subrank
> **`Q(T)=3`** (necessary: integer, `3=alpha(C7) ≤ Q(T) < theta < 4`) and a
> certified upper bound `Q~(T) < theta(C7)` — equivalently an explicit
> restriction-monotone multiplicative normalised spectral point/`H` with
> `H(T) < theta` (weaker target `<3.5`); **or prove `Q(T) ≥ 4`** (stronger:
> `Q~(T) ≥ 7/2`) **for every sound C7-fitting tensor**, or at least for all
> remaining hard sparse escape candidates.

## 2. What is proved / accepted after Phase 4

1. **All-`H` seal:** any `(M1)` monotone, `(M2)` submultiplicative, `(M3)`
   `H(⟨m⟩)≥m` functional satisfies `H(T) ≥ Q~(T) ≥ Q(T)`; exact `Q(T)≥4` seals
   every admissible `H` at `≥4>theta`.
2. **New accepted exact result — E77_9:** hard sparse 77-escape tensor
   (`escape77_milp.json` index 9, 33 offdiag + 7 diag, ranks `(7,7,7)`, no
   coordinate/block certificate) has an exact-rational-verified real
   `D4≤T` (general maps-only Jacobian rank 64; w1 exact-rational Krawczyk64
   audit margin `9.5567914e-11`; Pod V `c7-v-w1` independent exact-rational
   audit margin `≈3.0577018e-7`) ⇒ `Q(T)≥4` computer-assisted exact.
3. **E77_20:** hard 77-escape tensor (index 20, size 34 offdiag, ranks
   `(7,7,6)`) — Pod V `c7-v-w1` **independently ACCEPTED** with exact-rational
   Fraction interval audit (strict Krawczyk inclusion, min exact margin
   `≈3.58068210279e-7`; E77_9 `≈3.05770179983e-7`; all 64 distinct equations)
   ⇒ `Q(T)≥4` computer-assisted exact.
3b. **E77_8, E77_30:** hard 77-escape tensors (indices 8, 30, size 34, ranks
   `(7,7,6)`) — **w1 exact-rational Fraction interval audit ACCEPTED both**
   (`audit_krawczyk_w3_E77_8.json`, `..._E77_30.json`; exact J rank 64/64,
   inclusion on all 64 rows; min exact margins `9.984913894735075e-11` and
   `9.991614683053245e-11`) ⇒ `Q_C(T)≥4`, all admissible `H≥4`. **Pod V
   `c7-v-w1` independently ACCEPTED both** (exact-rational own intervals: E77_8
   min exact margin `≈4.44709995e-7`; E77_30 `≈4.78762424e-9`). All four
   E77_9,E77_20,E77_8,E77_30 are Pod V-accepted. Maps-only rank 64 at exact
   roots gives
   generic `Q(T)≥4` on Zariski-open dense subsets of the corresponding support
   strata (valid submersion criterion).
4. **O34_allones:** F357/F367 `Q≥4` accepted (Pod V exact-rational audit of
   repaired 40×40 Krawczyk; margins `2.1469446492e-6` / `3.3665207693e-6`);
   **F567 remains numeric-only** (general maps-only rank max ~59; symmetric
   rank 37–39; no exact/Krawczyk certificate).
5. **New all-`T` support-size threshold (w5):** minimum coordinate-blocking set
   = **7** in both P3-offdiag (56 triples) and F357-offdiag (70 triples)
   universes. Hence every tensor with **≤6 nonzero off-diagonal triples
   (support ≤13)** is coordinate-sealed: some 4-subset `W` is untouched by
   support, coordinate projection gives `D4≤T` for **all** `T` on that stratum
   with nonzero diagonal ⇒ `Q(T)≥4` for all such `T` (P3 and all three 77
   families). More generally any support not hitting every `W` is all-`T`
   coordinate-sealed.
6. **Earlier exact lower bounds:** 11 Phase-1 coordinate-sealed sparse strata
   all-`T` `Q≥4`; 16 phase-1 exact rational `D4` points; O7 block certificate;
   w4 T_Q4 `Q=Q~=4`; w1 weighted special points; dense/generic P3 (≥21
   offdiag), 77 (≥35), P4 generic monomial seals; generic full-77 dominance
   (maps-only rank 64). T_cover every spectral point =4.
7. **Complete coordinate screen of 26 hard candidates (w2):** only P3rec0
   (W=[1,3,4,6]) and P3rec1 (W=[1,3,5,13,6]→[1,3,5,6]) admit coordinate
   certificates; other **24 have no coordinate `W`**. w3 `p4_screen_all` adds
   persisted block-ansatz certificates for P3rec2,3,4 (and coordinate W for
   rec5,7,12,14); Pod V verified persisted A=B maps for P3rec2,3,4 exactly.
8. **F567 O34, hard P3/77 numeric-only list:** P3rec6,8,9,10,11,13,15 (rank
   `(7,6,7)`, residual `~1e-16`, maps-only ranks 51–59); E77_0,2,6,7,8,10,11,
   13,16,17,24,28,30 (incl. all four rank `(7,7,5)` supports; maps-only ranks
   56–62); new `coordblock_p3_23_ones` (7 offdiag; no coordinate/block cert;
   numeric residual `~3e-16`). w4 420-candidate D4-failure screen: **zero**
   candidates flagged (`RMS>1e-11`; max `4.54e-12`) — numeric only, no `Q=3`.
9. **Retractions/corrections kept:** w2 phase-4 exhaustive A=B block / random
   general A,B partition-pair "no certificate" scan invalid (code bug eval_M;
   Pod V audit) — retracted/not cited; w3 persisted A=B certificates for
   P3rec2,3,4 independently verified exactly by Pod V; original 36×36 Krawczyk
   invalid; w5
   tangent-containment stratum dominance invalid; combined `[δT|maps]` rank-64
   not a sufficient dominance criterion; w4 border-rank LBs do not lower-bound
   subrank; w3 phase-2 "exact per log" maps now persisted in Phase 4;
   PHASE2_RESULTS "combined rank64" wording invalid; w4 count erratum fixed
   (10 `(7,6,7)` + 2 `(7,7,6)` = 12).

## 3. Remaining live locus (after Phase 4)

- **F567 O34_allones** (numeric-only; general maps-only rank max ~59; symmetric
  37–39; no rank-64 point found; exact rational maps unknown).
- **hard P3:** P3rec6, rec8, rec9, rec10, rec11, rec13, rec15 (rank `(7,6,7)`).
- **hard 77:** E77_0,2,6,7,10,11,13,16,17,24,28 (E77_9,E77_20,E77_8,E77_30 all Pod V-accepted).
- **new hard:** `coordblock_p3_23_ones` (7 offdiag).
- **Higher-order** sparse escape (P4/P5) and non-monomial border degenerations
  beyond 4-minimizer coordinate weights: unclassified.
- **Structural theorem:** `Q(T)≥4` for all sound C7-fitting tensors (or all
  sparse escape tensors) remains open. A proof would close the tensor-spectral-
  point route at `H≥4>theta`; otherwise a `Q(T)=3` tensor with `Q~<theta` is
  required.

## 4. Dead ends / non-routes (closed)

- Cut ranks / arithmetic Gaussian cut integral / directional chains / two-cluster
  collapse / convex envelope: `≥4` on every sound tensor/placement; envelope U
  supermultiplicative.
- CVZ `F_theta`, Strassen `ρ^θ`, asymptotic slice rank `≥ H_f(C7)=7/2`; integer
  ranks `≥4` (Stage-34).
- Flattening entropy and Rényi-α flattening entropies (α=2,3,5,∞) fail M1;
  F2 analytic rank fails M3 (`ar(<2>)=log2(16/9)=0.830<2`); Koszul-ratio fails
  M2; fixed-basis support entropy not monotone; monotone moment-polytope
  functionals are sup `F_theta` `≥3.5`.
- Dense/generic P3/77/P4 sealed `≥4`; T_cover every spectral point =4; T_clique
  S30-3C.1 (all-ones/dense only).
- Finite-level-only numbers: not spectral points; excluded.
