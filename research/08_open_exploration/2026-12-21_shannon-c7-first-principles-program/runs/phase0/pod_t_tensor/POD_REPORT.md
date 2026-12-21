# POD_REPORT.md — Pod T: non-product C7-fitting tensors and geometric tensor spectral points (Phase 0)

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Timeline tree:** `tree-6be26c8968d658d3` · **Shared task:** `task-47` (owner `c7-pod-t`)
**Pod dir:** `runs/phase0/pod_t_tensor/`
**Roster:** 6 = lead `c7-pod-t` + exactly five direct workers `c7-t-w1`..`c7-t-w5`
(`ROSTER.json`; no backups, no extra agents this phase).

## 1. Headline (honest)

**No corridor move. No pair `(T non-product, H genuine spectral point)` with
`H(T) < theta(C7)=3.3176672073940954` was constructed; no `H(T)<4` in fact.**

What was produced: a complete definition-first analysis of the right tensor class
(sound **pattern-fitting** tensors, `P3`-star 63 support; `P4` 189), exact
catalogues of the candidate functionals and their proved value floors, several
new exact obstruction theorems, exact calibration on C5/G27/K2/C7, and the exact
single missing lemma (a non-additive, sub-slice-rank asymptotic-subrank-type point
on a sparse `P3` escape tensor). The arithmetic-tensor-geometry paper was read and
its definitions developed; its computable geometric object (the Gaussian cut
integral) is proved to be `>=4` on every sound C7-fitting tensor, so it cannot
beat theta; its ordinary compatible systems are genuine spectral points but the
paper's evaluation theorems cover only abelian code tensors (only the diagonal
code tensor is C7-fitting) and scored exterior powers (no 7-dim order-3 sector).

## 2. Scope correction (important for the whole program)

`DIAGNOSIS.md`'s parenthetical "C7-fitting = zero outside cliques, nonzero
diagonal" is the **closed `K3`/clique-fitting sub-case** (49 support triples). Its
tensors are sealed at `>=4`: `T_clique` by the prior Stage-30 monomial
degeneration `⟨4⟩≤_deg T_clique`; `T_cover` is GL-equivalent to `⟨4⟩` so every
semiring spectral point equals 4. The actual prior open frontier is the larger
**sound pattern-fitting class** (`gen1_proposal.md` §3.1, `W1-TENSOR-03`): for a
connected pattern graph `T` on the modes, `T(u_1,...,u_s)=0` unless
`u_i ≈ u_j` for every edge `{i,j}` of `T`, with nonzero diagonal. On `C7`, the
`P3`-star support has **63 triples** (49 clique + 14 extra `(u,u±1,u∓1)`), the
unique maximal `⊠`-closed 3-mode support family; `P4`-path has 189. All results
below hold for every sound family; the live class is the pattern-fitting one.
See `ADDENDUM_T_FITTING.md` (added ~12:55, after the initial brief).

## 3. The exact object and its laws (summary of `OBJECT.md`)

- **Tensor:** sound pattern-fitting `T` (preferred: `P3`-star-fitting 3-tensor on
  `V=Z/7`, 63 allowed entries, 56 off-diagonal parameters after diagonal
  normalisation; or `P4` 189, ...). Non-product = not a simple tensor / not a
  direct sum of rank-1 blocks / not the closed clique or clique-cover tensors.
- **H:** restriction-monotone `(M1)`, multiplicative/submultiplicative `(M2)`,
  normalised `H(⟨m⟩)≥m` `(M3)`. Ordinary spectral points `φ` (restriction-monotone
  semiring homomorphisms; `H=a log φ`; `H(D_I(q))=Δ(I) log q` in the arithmetic
  paper) satisfy these; every ordinary spectral point is degeneration-monotone
  (w1).
- **Capacity implication:** for every sound `T`, `Λ_S^{⊗s}(T^{⊗n}) = Σ_{x∈S}
  T(x,...,x)^n e_x^{⊗s}` is a nonzero-diagonal `⟨|S|⟩`, so
  `α(C7^n) ≤ H(T)^n`; hence `Theta(C7) ≤ H(T)`. Any winning `H(T)` must therefore
  lie in the window `(3.2588407547, 3.3176672074)` and be non-integer.
- **Catalogue of H's:** cut flattening ranks `R_S` (and their convex/geometric
  combinations, including the arithmetic paper's Gaussian cut integral) ≥4;
  CVZ quantum functionals `F_θ` ≥3.5 (Stage-34); Strassen support functionals
  `ρ^θ` ≥3.5; asymptotic slice rank ≥3.5; slice/partition/tensor/border/
  flattening ranks ≥4 (integers); the only open candidate is the non-additive
  asymptotic subrank `Q̃` (or a new non-slice-rank spectral point). `Q̃=inf_φ φ(T)`;
  `∃H: H(T)<θ ⇔ Q̃(T)<θ` (w5: no connectedness needed).

## 4. Exact results proven / computed by the pod

### 4.1 General obstructions (all exact)

1. **Fact A (w5/lead):** every `(M1)-(M3)` `H` gives `H(T) ≥ Theta(C7) >
   3.2588407547` on every sound C7-fitting `T`; hence every integer-valued
   monotone multiplicative invariant is `≥4`.
2. **Fact B (w5/lead/w1):** every nontrivial cut flattening rank of every sound
   C7-fitting tensor is `≥ minrank_F(C7)=4` (in fact `≥ H_f^F(C7)=7/2` via the
   diagonal-slice Haemers matrix; Stage-34 `Thm 34-T2.2/2.3`). Hence all cut-rank
   / Gaussian-cut-integral / cut-diversity functionals are `≥4 > theta` for every
   sound `T`, order, placement, field. (The Gaussian cut integral
   `I(T;x)=(√(2π)/2)E_g∫ log_2 r_T(S_t)dt` is a weighted geometric mean with
   positive weights; normalisation `I(D_I(q))=Δ(I)log q` verified; it is monotone
   and multiplicative, fails additivity on sums — explicit counterexample
   `I(X+Y)=4` vs `I(X)+I(Y)=3.17` — yet (M1)–(M3) hold, so the `≥4` floor kills it
   as a capacity bound.)
3. **Stage-34 additive seals:** for every order `s≥2`, every graph-universal
   `⊠`-sound support family (connected or disconnected), every field and blowup:
   `H_f(G) ≤ sr/b ≤ sr~/b ≤ ρ^θ/b` and over `C` `H_f^C(G) ≤ F_θ(T)/b`.
   On `C7`, `H_f=7/2` in every field ⇒ `F_θ, ρ^θ, sr~ ≥ 3.5`; integer ranks `≥4`.
   (w5 audited the `Thm 34-T2.2` proof step by step, no gap; external Mergen
   preprint consistent/unnecessary.)
4. **Generic `P3` tensors sealed at `≥4` (new; w4 + lead + w5):** w4 enumerated
   all **8470** feasible monomial `⟨4⟩`-degeneration 4-matchings `D` for the `P3`
   support; simple certificate `α=(0,-2,-4,-6,2,10,10)`,
   `β=γ=(1,2,3,4,4,5,0)` (vertex indexing) has all 63 exponents `≥0` with zero set
   exactly `D*={(0,6,6),(1,0,0),(2,1,1),(3,2,2)}`. A support `O` (nonzero
   off-diagonal triples) admits a coordinate-weight certificate iff
   `E_D=D\diag ⊆ O` for some `D`. The minimum hitting set of the 7952 distinct
   hyperedges `E_D` over the 56 off-diagonal triples has size **36** (w4 HiGHS ILP;
   lead independent `scipy.optimize.milp` = 36; w5 independent MILP = 36). Hence
   **every `P3`-fitting `T` with `≥21` nonzero off-diagonal triples (`≤35` zero
   off-diagonals) satisfies `⟨4⟩≤_deg T`**, so every degeneration-monotone spectral
   point gives `H(T) ≥ 4 > theta`. In particular all-ones `P3` and every
   fully-supported/generic `P3` tensor are sealed.
   - No universal certificate exists using only the 7 true diagonal triples:
     exhaustive `7^4=2401` vertex systems all infeasible (lead); w5 analytic proof
     (repeats/edge constraints); w4's list: every `D` uses at most 3 true diagonal
     triples (histogram `{0:5278,1:2800,2:378,3:14}`).
   - The prior Stage-30 clique certificate fails for `P3` at exactly one selected
     triple `(i,j,l)=(3,3,2)` → `(4,5,3)`, exponent `-1` (P3-allowed non-clique).
5. **`P4` generic seal:** explicit integer weights in w4's final message/cert
   with unique minimisers `D={(6,5,5,6),(0,6,0,0),(5,4,3,4),(2,1,2,1)}` among the
   189 `P4` support tuples; generic `P4`-fitting tensors are also sealed at `≥4`.
6. **Escape locus (for `P3`):** supports containing no `E_D`, necessarily `≥36`
   zero off-diagonal triples (`≤20` nonzero off-diagonal, support size `≤27`).
   - w5: exactly **9 of 256** D7-circulant `P3` supports are coordinate-weight
     escape supports: `O=∅`; four size-7 single-orbit supports
     `{(1,0)},{(0,1)},{(0,-1)},{(-1,0)}`; four size-14 two-orbit supports
     `{(0,1),(1,0)}`, `{(0,-1),(0,1)}`, `{(-1,0),(1,0)}`, `{(-1,0),(0,-1)}`.
     All ranks `(7,7,7)`; size-7 ones satisfy `⟨7⟩≤T` exactly over char≠2 (`Q=7`);
     size-14 subrank not yet computed.
   - w2: 391 random maximal escape specimens all size 20; 240 random coefficient
     samples all ranks `(7,7,7)`.
   - lead: an explicit minimal escape support (7 diagonal + 20 off-diagonal) from
     the ILP; all-ones tensor ranks `(7,7,7)`.
   - **w4 exact sparse `P3` tensor with `Q=Q~=4` exactly** (`tensor_p3_rank4_Q4.json`):
     `T=Σ_a e_a(x)e_a(x)f_a` with rank-4 rational cyclic-tridiagonal `F`; flattening
     ranks `(7,7,4)`, tensor rank 7, explicit restriction maps give `⟨4⟩≤T`, cut rank
     4 gives `Q~≤4`, so `Q(T)=Q~(T)=4` exactly. Its support avoids all 8470 monomial
     matchings. **Escaping the monomial-degeneration seal does not imply `Q~<4`** —
     an important negative check on the escape locus.
   - w2: plain `Q(T)` least-squares `<4>`-restriction residuals `~1e-12` for named
     P3 tensors and `3.55e-15` for the max escape all-ones tensor (lead) strongly
     indicate plain `Q(T)≥4`; no exact `Q=3` witness found.

### 4.2 Arithmetic tensor geometry (w1, lead)

We developed the paper's definitions rather than dismissing them:
- Formalised restriction semiring, ordinary spectral points `φ`, logarithmic
  `H=a log φ`, shared labels `D_I(q)`, placement spectral spaces, `H(D_I(q))=Δ(I)log q`,
  the movement bound (3.1), copying bounds, Gaussian cut formula (Thm A.1),
  scored exterior powers (Thm B.1).
- The paper's ordinary spectral points are genuine `(M1)-(M3)` spectral points,
  and every ordinary spectral point is degeneration-monotone (w1 proof).
- The computable geometric object, the Gaussian cut integral `I(T;x)`, is
  monotone and multiplicative (normalisation verified) but **`≥4` on every sound
  C7-fitting tensor** — so the paper's cut-integral/geometric-cut route is floored
  above theta. Its failure of additivity is explicitly exhibited; for capacity
  bounds additivity is not needed, so the floor is a real obstruction.
- `sup` over compatible systems `P` is a valid monotone submultiplicative bound but
  is the largest over systems; capacity needs the infimum = `Q~`. No evaluation
  theorem for `P` on `P3` pattern tensors. Movement/convexity envelope `U` is
  supermultiplicative (not a capacity bound) and `≥2Δ⇒≥4`. Degenerate two-point
  rank collapse gives only `r_S≥4`. Scored exterior powers: exact rank formula
  verified for 6 rank-1 partition sectors, but no order-3 exterior sector has all
  leg dims 7 (`C(7,k)∈{1,7,21,35}`; sum of three `{1,6}` values never divisible
  by 7); Monte-Carlo dual bounds 12.24–64.85, far above 4; exact domination open
  and no small dominating exterior tensor found. Valuation/p-adic: only
  field-extension invariance; not a semiring homomorphism.
- Tested and refuted candidate functionals: identity-filter entropy (fails
  restriction monotonicity, explicit rational counterexample); analytic rank /
  Renyi quantum functionals (fail multiplicativity / prior counterexample);
  fixed-basis support entropy `ρ^θ(supp)` (not restriction-monotone: gives
  6.60636... or 7 on `T_cover` where every spectral point is 4); any monotone
  function of the moment polytope is a sup of CVZ `F_θ` hence `≥3.5` (w3).

### 4.3 Exact calibration (see `CALIBRATION.md`)

`alpha(C7)=3`; independent sets 7/14/7; clique support 49; P3 63; P4 189; P5 567.
Exact flattening ranks over 10 primes/Q: `T_diag (7,7,7)`; `T_clique (7,7,7)`;
`T_cover (4,4,4)` and GL-equiv `⟨4⟩` (all spectral points =4, pinning prior w06
`[3.396,4]` to 4); `T_P3_ones (7,7,7)` over Q, `(7,6,6)` over `F_3`; generic
random fitting tensors full rank; `T_clique` tensor rank `[11,14]`, `T_cover`
rank=slices=partition rank 4 exact; `P4` all-ones ranks and 2|2 cuts (7,21,21);
symmetric clique `d=3` over `F_2` rank histogram `{4:7,5:126,6:1547,7:14704}` (the
7 rank-4 are the 7 clique covers); all 256 Boolean circulant P3 tensors rank
(7,7,7). `F_uniform(T_clique) ∈ [6.9999924779,7]` (w3); `F_θ(T_cover)=4` exact. `α(C7^2)=10`
(HiGHS MILP + witness). Calibration quartet: C5 `sqrt(5)` respected (all floors
`≥2.5/3`), G27 `rank_Q(I-A)=7<9=theta` positive control respected, K2/edgeless
sane, C7 all values in `{4,7,≥3.5}` never `<theta`.

## 5. BLOCKER — single missing lemma

> **ML:** Either exhibit a sparse sound `P3`-star-fitting tensor `T` (support with
> `≥36` zero off-diagonal triples; no `E_D` matching contained; equivalently a
> sparse escape tensor for a higher connected pattern) together with a genuine
> restriction-monotone multiplicative normalised `H` with `H(T) < theta(C7)` —
> equivalently `Q~(T) < theta(C7)` — or prove `Q~(T) ≥ 7/2` (or `≥ theta`) for
> every sound C7-fitting tensor.

The gap is the **strictly sub-slice-rank / sub-partition-rank spectral point**
(`W1-TENSOR-03` / Stage-41 open frontier): on sparse escape tensors no upper
bound below `7/2` is known (all named additive upper bounds are `≥7/2`), and no
lower bound beyond `Q(T)≥Theta(C7)` is known; the one explicitly constructed
sparse `P3` tensor with `Q~` pinned (w4's) has `Q~=4`. Full details `BLOCKER.md`.

## 6. Per-worker results

- **`c7-t-w1` (arithmetic-tensor-geometry transfer).** Formalised the paper's
  definitions; proved capacity implication, cut-rank floor ≥4, cut-integral `I≥2Δ`
  (φ≥4), exact additivity-failure example, normalisation checks; T_cover GL-equiv
  `⟨4⟩`; evaluated `T_star_677` (6,7,7) cut value 6.6494, `T_path4_allones` cut
  value 8.7885, `F_{1/3}(T_clique)∈[6.999991,7]` (refined by w3 to `[6.9999924779,7]`), `F_θ(T_cover)=4`; refuted
  entropy identity-filter (explicit), movement envelope (supermultiplicative),
  scored exterior powers (no 7-dim 3-sector, dual bounds 12–65), p-adic route.
  Deliverables complete `agents/c7-t-w1/{README.md,submission.json,scripts,outputs}`.
- **`c7-t-w2` (classification + exact ranks).** Exact rank/entropy table over Q
  and `F_2..F_13`; tensor-rank bounds; d=4 cut table; symmetric clique F2 rank
  histogram; escape hypergraph check (7952 edges, forced zeros 14, Z=36, O=20);
  LS subrank diagnostics (~1e-12..3.5e-15 → plain `Q≥4` strongly indicated);
  391 maximal escape specimens size 20. Deliverables complete.
  Erratum note: its w4-weight check used the earlier relayed `beta` ordering
  (`(0,1,2,3,4,4,5)`); with the correct vertex-indexed `(1,2,3,4,5,0)` it matches
  w4/w5/lead (indexing artifact, not a mathematical disagreement).
- **`c7-t-w3` (real-valued spectral points).** Established the contract: cut ranks
  ≥4; CVZ `F_θ`, GL-invariant `ζ^θ=F_θ`, asymptotic slice rank ≥3.5 (Stage-34);
  fixed-basis `ρ^θ(supp)` not a spectral point (exact counterexample: `T_cover`
  gives 7 / certified ≥6.6063627535 while every spectral point gives 4); analytic
  rank fails (M3) (`bias_F2(<m>)=(3/4)^m` ⇒ `ar(<m>)=m log_2(4/3)≠m`; rescaled
  fails M2) and Renyi-α functionals fail multiplicativity; any monotone sublinear
  function of the moment polytope is a sup of `F_θ` hence ≥3.5; certified
  `F_uniform(T_clique)∈[6.9999924779,7]` (rational GL transform + exact purity/log
  bounds), `F_θ(T_cover)=4`; only `Q~`-type non-additive candidate remains;
  `H_env` candidates checked (inf=F_θ; sup supermultiplicative); exact ranks on
  T_clique/T_cover/P3_all_ones/w4 rank-4 tensor. Limitations: full sweep
  unfinished, C5 purity helper bug, G27 exact ranks not captured. Deliverables in
  `agents/c7-t-w3/{README.md,submission.json,scripts,outputs}`.
- **`c7-t-w4` (constructive non-product fitting families).** All 8470 `P3`
  monomial matchings; exact min hitting set 36; explicit simple weight
  certificate; generic `P3` and generic `P4` sealed ≥4; exact sparse `P3` tensor
  with `Q=Q~=4` (ranks (7,7,4)); family scans (1715 circulant + 7000 random all
  rank 7); clique-cover GL-equiv `⟨4⟩`; abelian-code no-go. Deliverables complete.
- **`c7-t-w5` (obstruction + audit).** Proved Fact A without additivity; Fact B via
  Haemers diagonal-slice; T_cover exact local map; audited Stage-34 proof; verified
  adapted certificates; analytic proof no universal true-diagonal monomial
  degeneration; symmetric escape classification (9 of 256); equivalence
  `∃H<θ ⇔ Q~<θ` (no connectedness needed); w4 audit (8470 matchings valid, 7952
  edges, min hitting 36; flagged stale `p3_hitting_set.json` Z=56 and an
  overclaiming docstring in `p3_universal_witness.json` — authoritative numbers
  are w4's relayed message + `p3_degeneration_matchings.json` + lead/w5
  recomputation); full calibration and claim ledger. Deliverables complete.

## 7. Errata / caveats recorded

1. **Scope (fixed):** initial COMMON_BRIEF restricted to clique-fitting; corrected
   by `ADDENDUM_T_FITTING.md` to sound pattern-fitting (`P3` 63 etc.). All workers
   re-steered.
2. **w4 stale files:** `agents/c7-t-w4/outputs/p3_hitting_set.json` has stale
   `Z` length 56 / `O=[]` (greedy bug, not the ILP optimum 36);
   `p3_universal_witness.json` + `p3_universal_witness.py` docstring overclaim
   ("D_e = {e}+3 diagonal triples") — actual 56 certs have 47/9 with 0/1 true
   diagonal triples. Authoritative: `p3_degeneration_matchings.json`, w4 final
   message, lead `minimal_hitting.json`, w5 `audit_w4_escapes.json`.
3. **w4 weight tuple indexing:** vertex-indexed `beta=gamma=(1,2,3,4,4,5,0)`;
   the order `(0,1,2,3,4,4,5)` refers to index order `(6,0,1,2,3,4,5)`. w2's
   `final_w2.json` min −2 check used the other ordering (artifact).
4. **w1/w5 note on individual compatible systems:** the `≥4` floor is proven for
   the cut-integral valuation and every monotone function of cut ranks; for an
   arbitrary compatible geometric system only `φ≥Q~≥Theta(C7)` is proved.
   However all ordinary spectral points are degeneration-monotone (w1), so the
   adapted `⟨4⟩≤_deg` seals apply to them on generic/clique tensors.
5. **Numerical LS residuals** are diagnostics only, never certificates.

## 8. Files

- `OBJECT.md` — exact tensors, exact H's, laws and axiom checks, catalogue.
- `CALIBRATION.md` — exact values on C5/G27/K2/C7, obstruction computations.
- `BLOCKER.md` — the single missing lemma/obstruction.
- `LEDGER.md` — all ideas tried and dead ends.
- `COMMON_BRIEF.md`, `ADDENDUM_T_FITTING.md`, `paper_text.txt` (extracted paper
  text for grep; not a deliverable claim).
- `ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`.
- `agents/c7-pod-t/` (lead: README, scripts, outputs), `agents/c7-t-w1/` …
  `agents/c7-t-w5/` each with README/submission/scripts/outputs.
