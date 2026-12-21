# PHASE2_BLOCKER.md — Pod A Round 2: the missing G_p lemma(s)

## The single open target

**Missing Lemma (G_p lower bound beyond Θ).** For every `p∈(0,1)` and every
`d≥1` and every `d`-representation `M` of `C₇` (`M_vv=I_d`, `M_uv=0` on all
14 unordered non-edges),
```
(1/d) Σ_i σ_i(M)^p  ≥  θ(C₇) = 3.3176672073940954 .
```
A stronger sufficient statement is **`G_p(G) ≥ H_f(G)` for all graphs `G` and
`p∈(0,1)`**, which would give `G_p(C₇) ≥ 7/2 = 3.5 > θ(C₇)`.

**Falsifier (disproof route).** Exhibit an explicit `d`-representation `M`
(any `d`; non-PSD/non-Hermitian allowed) with
```
Σ_i σ_i(M)^p / d < θ(C₇)   for some p∈(0,1),
```
certified by exact/rational/interval arithmetic. **None was found** in
Phase 2 (nor Phase 1) over all searched families.

## What Phase 2 established

1. **Rank-7 d=2 stratum is closed (proved, w1):** every rank-7 d=2
   representation over C is block-diagonal similar to `N₇`, so `M²=2M`,
   `spec={2⁷,0⁷}`, `∏σ_i≥2⁷`, and `Σσ_i^p/2 ≥ (7/2)2^p > θ`. Any `d=2`
   counterexample must have **rank ≥8**; d=3+ remain open. (Proof: equality
   case of Bukh–Cox Prop. 11/Prop. 4 + factor-space basis change +
   non-edge orthogonality forcing the two lines; see w1 README §2.
   Numerical confirmation: 58/60 corrected random starts give rank7 with
   `‖M²−2M‖∞≤3e−11` and pseudo-det ≥151.3.)
2. **d=2 clique witness is optimal in its similarity orbit (proved, w2):**
   `G_p(DN₇D^{-1}) ≥ (7/2)2^p`, with equality only for unitary-like cases.
3. **All standard inequality routes are proved insufficient** (w2, w3, w4,
   lead): trace/nuclear `7^p d^{p−1}`; rank `≥3.5d`; Fan `σ_i≥1` for
   `i≤3d` ⇒ `Σσ_i^p≥3d`; Frobenius `7^{p/2}d^{p/2−1}`; tensor hierarchy
   `G_p≥Θ_lo`; PSD/Hermitian subclass `(7−2/d)3^{p−1}` (exceeds θ only
   `p≥0.3204`); block-circulant `L_p(d)=(3d−1+(4d+1)^p)/d`. Explicit
   profiles satisfy all these constraints with value below θ: d=2
   `(9,1,1,1,1,1,ε)` gives `(9^p+5)/2<θ` for p≤0.22; d=10
   `(41,1×29,ε×5)` <θ up to p≈0.36; d=20 hierarchy profile through α₄
   gives 3.31672<θ at p=.1. **Block-tridiagonal structure beyond these
   inequalities is required.**
4. **No symmetrization to block-circulant** (w2): cyclic averaging fails for
   `p<1` (explicit d=1 ratio up to 1.75); so the block-circulant restriction
   is a genuine subclass and its all-d optimum is open (conjecture
   `(7/2)2^p`).
5. **Gauge/phase twists** do not help: diagonal unitary `DMD^{-1}` preserves
   all singular values; per-edge flat phase 2×2 block has `σ₁²+σ₂²=4` and
   concavity makes untwisted (4,0) minimal (w1, w4).
6. **Product/pseudo-det routes fail:** valid d=2 representations can have
   nonzero-singular-value product `0.0441<1` (edge block `tI₂`, t=1.1, w3);
   `min σ₇=0.617<1` observed. Under the rank-7 classification the
   pseudo-det≥`2⁷` only holds in the rank-7 stratum, not for rank≥8.

## Candidate next lemmas (Phase 3)

- **(A) Block-identity Schatten lemma (w4, open, numerically supported):**
  for every `M∈C^{nd×nd}` with all `d×d` diagonal blocks `I_d` and
  `0<p≤1`, `Σσ_i(M)^p ≥ d n^p`. Would imply `G_p(G)≥n^p` for all G, hence
  `G_p(C₇)≥7^p`, which exceeds θ for `p≥log₇θ=0.6163` (closes that range;
  lower p still need another argument). No violation in small `(n,d)` tests.
- **(B) rank≥8 d=2 lower bound:** extend the rank-7 classification /
  fractional-Haemers equality analysis to ranks 8..14 (or show the minimum
  over all ranks is attained at rank 7 / at the integral witness). 
- **(C) direct `G_p(C₇)≥θ`:** an inequality using the full cyclic
  block-tridiagonal structure (block determinant/characteristic polynomial,
  inertia, block Schur complement) beyond the insufficient list above.
- **(D) symbol-level block-circulant inequality:**
  `Σ_{m=0}^6 tr((S_m^*S_m)^{p/2}) ≥ (7/2)2^p d` for all `B±`, `d`.
- **(E) explicit rational/integer counterexample** with certified sub-θ
  value — disproof of the G_p lead; none found.

## Exact search status (what not to repeat without new structure)

All of the following returned `≥` the clique witness or failed to improve it:
block-circulant Fourier d=1,2,3,4,5,7 (analytic-gradient L-BFGS); general
complex/real non-block-circulant d=2 multistart L-BFGS incl. ε-homotopy,
perturbations, random block similarities; d=3..6 seeded searches; Hermitian
d=2; rank-deficient alternating projection (d=2 r=7..14, d=3 r=11..21);
weighted fractional-clique-cover polytopes (d=2,4); seeded basins;
differential evolution; 920 random integer/rational d=2,3 matrices; 1120
sparse patterns; 16,640 perfect-matching permutations; 12,480 symmetric
clique partitions; 16,384 signed matchings; 2,000 random phase samples; 0/1
SA over 56 bits; cyclic phase families. Exhaustive negatives are stored in
member outputs.
