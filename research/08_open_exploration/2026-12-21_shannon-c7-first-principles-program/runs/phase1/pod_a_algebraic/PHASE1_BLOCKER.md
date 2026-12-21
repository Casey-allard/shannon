# PHASE1_BLOCKER.md — Pod A Phase 1: exact missing lemmas / falsifiers

## Active lead — G_p Schatten-p block functional

**Missing Lemma (G_p ≥ θ).** For every `p∈(0,1)` and every `d≥1` and every
`d`-representation `M` of `C₇` (blocks `M_vv=I_d`, `M_uv=0` on non-edges),
```
(1/d) Σ_i σ_i(M)^p  ≥  θ(C₇) = 3.3176672073940954 .
```
A stronger sufficient statement: **`G_p(G) ≥ H_f(G)` for all graphs `G` and
`p∈(0,1)`**, which would give `G_p(C₇) ≥ 7/2 = 3.5 > θ(C₇)`.

**Falsifier (disproof route).** Exhibit an explicit `d`-representation `M`
(any `d`, non-PSD/non-Hermitian allowed) with
```
Σ_i σ_i(M)^p / d < θ(C₇)   for some p∈(0,1),
```
certified by exact/rational/interval arithmetic (singular values, block
conditions). **No such representation was found** in Phase 1 (see LEDGER:
block-circulant d=1,2,3,4,5,7; general d=2 multistart L-BFGS; 7000-sample MC;
d=3 MC; differential evolution; PSD weighted-clique polytopes d=2,4; seeded
basins). Best rigorous upper bound remains `(7/2)2^p`, which approaches
`3.5>θ` as `p→0⁺`; the rigorous lower bound is the corridor
`3.2588407547461085`.

**Why simple proofs fail.**
- `Σσ_i^p` is not lower-bounded by rank when some `σ_i<1`; the Phase-0
  `G_p≥n^p` claim is **not refuted** (w4's first-draft `M=UU*` example is
  arithmetically invalid: its nonzero singular values are `n` with
  multiplicity d, giving exactly `n^p`, Pod V audit `c7-v-w1`). Only the
  trace/nuclear bound `(1/d)Σσ_i^p ≥ n^p d^{p−1}` is proved; `G_p≥n^p`
  remains open (no verified counterexample).
- The abstract singular-value relaxation with only trace `Σσ_i=7d`, Fan
  product of top `3d` singular values `≥1`, and rank `≥7d/2` **admits**
  `Σσ_i^p/d<θ` at d=2 for `p∈[.05,.2]` (numerical; nonconvex). So a proof
  needs genuinely block-tridiagonal/representation structure, not just
  singular-value inequalities.
- PSD-subclass structural facts (`‖M‖≤3` from block row sums, `tr=7d`,
  rank≥7d/2) may be useful, but general complex `M` is allowed and no
  PSD-ification reduction is proved.

**Candidate next steps (Phase 2).**
1. Prove `G_p(G) ≥ H_f(G)` (e.g. via tensor/exterior-power rank or a
   fractional-Haemers duality), or a cycle-specific dual certificate.
2. Prove a stronger structural inequality for block-tridiagonal
   `C₇`-representations bounding the sub-unit singular-value mass.
3. Certify infeasibility numerically by interval/SDP hierarchies on a
   normalized restriction, or find the sub-θ matrix if it exists.

## Target 1 — Θ_box power law (prior-art closure; missing compression only)

**Prior-art status.** `Θ_box`, `Φ_box=1+r_+`, the sign-rank identity,
co-hom monotonicity, torus law, the block-simplex lift, and the rank-10/41
witnesses are Stage-27 / Stage-18 art. `Φ_box(C₇⁴)≤147` (rank 146) is new
Phase-1 finite computation; it does not beat θ (root 3.482).

**Missing Lemma (MSL / power law, unchanged from Phase 0).** There exist
`c<θ(C₇)` and infinitely many `n` with
```
1 + r_+(C₇^{⊠n}) ≤ c^n ;
```
sharp target `r_+(C₇^{⊠2k}) ≤ 11^k−1` (giving `Θ_box≤√11<θ`). Falsifier:
`liminf_n (1+r_+(C₇^{⊠n}))^{1/n} ≥ θ(C₇)`.
Stage-27 names the missing sub-lemma as **non-factorized
projective/tropical compression** (Sub-Lemma 3.2); Phase 1 confirms that the
block-simplex/clique-cover factorized family cannot supply it.

**Exact Phase-1 no-go results for the factorized family.**
- `\barχ(C₇³)=49` exactly (slice counting + explicit cover).
- Block-simplex gives `r_+(C₇⁴)≤146` (verified integer witness), not `≤120`.
- Even fractional clique covers give rank lower bounds exceeding 120:
  split `C₇³⊠C₇` with `s=2`: `3·42.875−1=127.625`; split `C₇²⊠C₇²` with
  `s=10`: `12.25·10+11.25=133.75`.
- Iterated clique covers: `Φ_box(G⊠H) ≤ \barχ(H)Φ_box(G)` and
  `ρ=lim \barχ(C₇^b)^{1/b} ∈ [3.5, 49^{1/3}≈3.659]`, so
  `limsup_n Φ_box(C₇^n)^{1/n} ≤ ρ`, never below θ. **The factorized lift
  branch is closed as a sub-θ route.**
- Lower bound audit: `r_+(G) ≥ α(G)−1` is the only proved lower bound;
  `r_+(C₇⁴) ≥ 107` (prior α(C₇⁴)=108); no spectral improvement; the
  rank-constrained SDP infeasibility test at ranks `107..120` was **not run**
  (`c7-a-w3` delivered nothing).
- Truncation to ranks 145..107 of the rank-146 witness is strictly infeasible
  (positive non-edges), and a 20-iteration k=120 L-BFGS run did not reach
  feasibility (`max nonedge +5.72e−6`). Rank `≤120` is neither constructed
  nor proved impossible.

## Falsifiers already settled in Phase 1 (do not re-run)

- `\barχ(C₇³)=49` exact; `\barχ(C₇²)=14`; slice recurrence
  `q_{b+1}≥⌈7q_b/2⌉`.
- `r_+(C₇⁴)≤146` exact integer witness; `r_+(C₇⁴)≥107`.
- Aut-symmetric ranks: 16 (n=2), 74 (n=3), 448 (n=4); wreath rank-16
  counterexample to the recorded "floor 24".
- `G_p(C₇)≤3.5·2^p` exact certificate; all rational interval values >θ;
  `G_p(C₇)≥3.2588407547461085` rigorous; `G_p≥n^p` false (corrected).
