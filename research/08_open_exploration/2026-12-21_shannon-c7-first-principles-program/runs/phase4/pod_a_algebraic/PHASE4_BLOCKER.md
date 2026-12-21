# PHASE4_BLOCKER.md — Pod A Round 4

## Q_H: single missing bound below theta

**Target.** Certify an all-n multiplicative upper bound `F(Q_H) < θ(Q_H) =
5.216754752740535` (or a fractional-Haemers/G_p value below it). Any such
certified bound refutes theta-tightness of `Q_H` (not by itself a C7 upper
bound).

**Rigorous bracket to beat:** `√21 = 4.58257569495584 ≤ Θ(Q_H) ≤ θ(Q_H) =
5.216754752740535`; any valid all-n `F` must have
`F(Q_H) ∈ [√21, θ(Q_H))`.

**What is proved for candidate bounds:**
- Fractional Haemers: `√21 ≤ H_f(Q_H) ≤ 49/8 = 6.125`; exact d=1 rank-7
  fitting matrix over all tested fields; F2 group-circulant min rank exactly 7;
  natural/simple fields/rings probes no rank≤5; fractional d=2 rank10 search
  not converged (best residual 4.96; feasible needs <1e-7). No `<θ`.
- G_p: certified upper bound `6.398402` (d=3 clique partition, exact
  rational/Sturm at p=1/200 and 1/20); d=1 `7.068439`, d=2 `6.565911`;
  block-circulant/Fourier ansatz gives 36–48; general/P SD/seeded searches
  ≥ clique-partition. **New lower bound from w4's theorem: `G_p(Q_H) ≥ 49^p`**,
  hence `G_p(Q_H) ≥ θ(Q_H)` for `p ≥ log₄₉ θ(Q_H)=0.42443…`; only
  `p<0.42443` can possibly refute. Window for `p<0.42443`:
  `max(√21,49^p) ≤ G_p(Q_H) ≤ 6.398402`, θ inside. No `<θ`.
- Box secant: numerical `r_+(Q_H)=5` (rank5 strict Gram exists, max nonedge
  dot −0.05910; ranks 3/4 no strict fit found) ⇒ `Φ_box(Q_H)=6>θ`;
  also `1+r_+` is not all-n submultiplicative (Phase 0/1), so even a rank-4
  fit (`Φ_box=5<θ`) would be finite-level only and would not refute
  theta-tightness.
- Schrijver θ′ = θ; θ(complement)=9.3928; fractional clique cover 6.125;
  weighted θ uniform =θ; quantum/projective no lower candidates; analytic/
  slice/partition ranks not computed (no multiplicative lift); no bound <θ.

**Missing objects (Phase 5):**
1. Explicit fractional-Haemers d-representation of Q_H with rank/d<5.21675
   (e.g. d=2 rank≤10, d=3 rank≤15, d=4 rank≤20, d=5 rank≤26 …), or a proof
   `H_f(Q_H)≥θ(Q_H)`.
2. Explicit G_p d-representation with `‖M‖_p^p/d<5.21675` for some
   `p<0.42443` (e.g. optimize clique-partition d≥4, non-clique-rank matrices,
   rational/integer certificate), or proof `G_p(Q_H)≥θ(Q_H)`.
3. Exact `minrank(Q_H)` over a field in [4,7] / rational rank-7 certificate
   over R.

## G_p(C7): remaining lower-bound gap

**Proved (w4, Phase 4):** block-identity Schatten lemma
`Σσ_i(M)^p ≥ d n^p` for all nd×nd M with diag blocks I_d and 0<p≤1 — via
Rotfel'd–Thompson subadditivity + pinching `‖E(M)‖_p^p ≤ n^{1−p}‖M‖_p^p`.
Hence `G_p(G) ≥ n^p` for every n-vertex graph, `G_p(C₇) ≥ 7^p`, and
**`G_p(C₇) ≥ θ(C₇)` for `p ≥ log₇θ = 0.6162986961…`**.

**Still open (Phase 5):**
1. `G_p(C₇) ≥ θ(C₇)` for `0 < p < 0.6162986961` (best lower
   `max(7^p, 3.2588407547461085)`; best upper `3.5·2^p`).
2. `G_p(G) ≥ H_f(G)` for all G,p (would give `G_p(C₇) ≥ 7/2 > θ`; note the
   n^p theorem gives only `7^p→1` as p→0).
3. Rank≥8 d=2 lower bound `Σσ_i^p/2 ≥ θ` (rank-7 stratum classified: all
   block-diagonal similar to N7, value exactly `(7/2)2^p`).
4. An explicit certified d-representation with `G_p(C₇)<θ` (must have
   `p<0.6163` and rank≥8 at d=2 or d≥3) — none found.
5. Exact rational rank-7 certificate for `minrank_R(Q_H)` (numeric residual
   4.4e-9 confirms the exact field constructions only).

## Falsifiers / settled negatives (do not repeat)

- `H_f(Q_H)≥√21` (Θ lower) and `≤6.125`; no field/ring probe gives rank≤5
  d=1; F2 group-circulant min rank 7 (not 1; rank-formula bug fixed).
- `G_p(Q_H)≥49^p` for p≤1 (w4 theorem); `G_p(Q_H)≤6.398402`.
- `G_p(C₇)≥7^p`; p≥0.6163 closed above θ; `G_p(C₇)=7` for p≥1;
  `G_p(C₇)≤3.5·2^p` exact witness.
- Box secant rank5 witness; rank4 not found; Φ_box not submultiplicative.
- Q_H theta' = theta; fractional clique cover 6.125>theta.
