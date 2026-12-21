# w5_certification — Phase 1 exact/high-precision rho_2 certification summary

## Definition implemented independently

For a finite graph `G`, the level-2 Lasserre / degree-4 SOS bound `rho_2(G)` is:

- basis `B = { S ⊆ V(G) : S independent, |S| ≤ 2 }` (plus the empty set);
- variables `μ_U` for independent `U ⊆ V(G)`, `1 ≤ |U| ≤ 4`, with `μ_∅ = 1`;
- affine moment matrix `M(x) = A0 + Σ_U x_U A_U`, `M_{S,T} = μ_{S∪T}` (`0` when
  `S∪T` contains an edge); `A0[∅,∅]=1`;
- primal `max cᵀx` subject to `M(x) ⪰ 0`, `c_U = 1` iff `|U|=1`;
- dual `min Y_{∅,∅}` subject to `Y ⪰ 0`, `⟨Y, A_U⟩ = -c_U` for all nonempty `U`.

Our implementation (`scripts/rho2_eval.py`) is independent of the Phase-0 w2 code and the
Phase-1 lead/w1/w2/w3 libraries: it assembles the affine matrices with `scipy.sparse`
and passes them to cvxpy in vectorised (`reshape(..., order='F')`) form; primal and dual
are both solved explicitly and reported with residuals.  All exact certificates use only
`fractions.Fraction`, with a symmetric LDL^T PSD test.

## Exact rational certificates

### C5: `rho_2(C5) = 2` (certified)
- **Primal:** deterministic indicator moment matrix of the independent set `{0,2}`:
  `μ_U = 1` iff `U ⊆ {0,2}`; `M = v vᵀ`, `v_S = 1` iff `S ⊆ {0,2}`; objective `2`.
- **Dual:** exact rational PSD `Y` (11×11) from the dihedral `D5` symmetry ansatz:
  `Y_{00} = 2`, all 10 dual constraints `⟨Y,A_U⟩ = -c_U` verified in `Q`, exact LDL^T PSD.
  Free orbit values: `2, 3/2, 1`; 12 orbit variables, rank-9 affine constraints, 3 free.
  Exact verifier: `scripts/verify_exact_certificates.py` re-checks the saved matrix.

### C7: `rho_2(C7) = 3` (certified)
- **Primal:** independent-set indicator moment matrix for `I={0,2,4}` (basis size 22,
  variables 28; `μ_U=1` iff `U⊆I`, rank-one `M=vvᵀ`, objective 3).
- **Dual:** exact rational PSD `Y` (22×22) from the `D7` symmetry ansatz (`Y_{00}=3`,
  all dual constraints exact, exact LDL^T PSD). Free orbit values:
  `[3/5, -1/5, 1/5, 3/5, 1/4, -1/5, -1/5, 1, 0, 1/4, 1/4]`;
  28 orbit variables, rank-17 affine constraints, 11 free.
- Exact verifier re-checks the saved matrix: all constraints exact, PSD exact.

### C5²: `rho_2(C5²) = 5` (certified)
- **Lower bound (exact rational primal):** indicator moment matrix of the 5-code
  `I = {(t, 2t mod 5)}` = flat vertices `[0,7,14,16,23]`; basis 226, variables 1400;
  rank-one `M=vvᵀ`, objective 5, all 0/1 entries verified over `Q`.
- **Upper bound (exact theorem chain):**
  `5 = α(C5²) ≤ rho_2(C5²) ≤ rho_1(C5²) = θ(C5²) = θ(C5)² = (√5)² = 5`.
  - `α(C5²)=5`: 5-code plus `θ(C5)²=5` upper bound (Phase-0 exact certificate).
  - `rho_2(G) ≤ rho_1(G)`: the level-2 moment matrix restricted to rows `|S|≤1` is a PSD
    level-1 moment matrix with the same objective.
  - `rho_1(G) = θ(G)` (standard first Lasserre level for stable set = Lovász theta);
    numerically confirmed on C5, C7, C5², P3, C4 in `rho2_values.json` (our independent
    level-1 solve gives C5² = 5.00000005 with basis 26, 225 variables, both solvers).
  - `θ(C5²)=θ(C5)²=5` (strong-product multiplicativity of theta; Phase-0 exact
    certificate `θ(C5)=√5`).
- Numeric level-2 cross-check (SCS): `5.000000106` (min eig M `-1.50e-8`,
  equality residual `6.4e-11`); lead SCS `5.000000027`; w3 symmetry-reduced SCS
  `5.0000000000`. Exact value 5.

### Complete and edgeless graphs: `rho_2(K_n)=1`, `rho_2(K̄_n)=n` (proved for all n≥1)
- `K_n`: basis `{∅,{v}}`; `M=[[1,μᵀ],[μ,diag(μ)]]⪰0`; Schur complement
  `diag(μ)-μμᵀ⪰0`; test vector `1` gives `Σμ_v - (Σμ_v)² ≥ 0`, hence
  `Σμ_v∈[0,1]`; value 1 attained by the indicator of one vertex.
- `K̄_n`: 2×2 principal minor on `∅,{v}` gives `0≤μ_v≤1` (so `Σμ_v≤n`); the
  deterministic full-set moment matrix `μ_U=1` is all-ones PSD and attains `n`.

## Numerical validation (solver outputs; exact claims are separate)

Full table in `outputs/rho2_values.json`; both CLARABEL and SCS primal+dual were solved
for the small cases.  Representative values (mean of solver primals; per-solver residuals
are in the JSON):

| graph | basis | μ vars | value (CLARABEL / SCS) | exact / known |
| :--- | ---: | ---: | :--- | :--- |
| K1 | 2 | 1 | 1.0000000028 / 1.0000000001 | 1 |
| K5 | 6 | 5 | 1.0000000095 / 0.9999827514 | 1 (SCS error ~1.7e-5) |
| K̄5 | 16 | 30 | 5.0000000075 / 5.0000150557 | 5 (SCS error ~1.5e-5) |
| P3 | 5 | 4 | 2.0000000021 / 1.9999999993 | 2 |
| C4 | 7 | 6 | 2.0000000395 / 2.0000000361 | 2 |
| C5 | 11 | 10 | 2.0000000339 / 2.0000007877 | **2 exact certified** |
| C6 | 16 | 17 | 3.0000000003 / 2.9999999800 | 3 |
| C7 | 22 | 28 | 2.9999999960 / 2.9999919711 | **3 exact certified** |
| C7bar | 15 | 14 | 2.0000000104 / 2.0000048328 | numeric ≈2.00000; ∈[2,2.109916] |
| P6 | 17 | 20 | 2.9999999658 / 2.9999991501 | 3 |
| C5² level-2 | 226 | 1400 | SCS 5.0000001063 (optimal; eig −1.5e-8) | **5 exact (theorem chain)** |
| C5² level-1 | 26 | 225 | 5.0000001034 / 4.9999999894 | θ(C5²)=5 |
| G27 level-2 | 244 | 2043 | SCS 6.000000000003 (eig −3.9e-13) | numeric ≈6 (α=6, θ=9; gate ≤7 passes) |

Solver tolerance warning: on some graphs (K5, K̄5, C7bar, C7) SCS errors reach `1e-5`–`6e-5`;
therefore all rho_2 comparisons must use an explicit tolerance (we recommend `tol ≥ 1e-4`
for solver tables unless an exact certificate is available).

## Phase-0 anchors re-verified (`outputs/anchors_recheck.json`)

Independently re-derived (exact Fractions, 50+ digits):
- `θ(C5)=√5`; `θ(C7)=7cos(π/7)/(1+cos(π/7))` (root of `t³+7t²−49t+49=0` in (3,4)):
  `3.3176672073940954`; `θ(C7bar)=7/θ=2.109916264174742 < √5`.
- `α(C5)=2`, `α(C5²)=5`, `α(C5³)=10` (exact slice DP over 1411 independent sets of C5²,
  15171 compatible pairs, 59 translation-orbit representatives), `α(C5⁴)=25`.
- `α(C7)=3` (all 35 four-subsets checked, 0 independent); `α(C7²)=10` (exact B&B,
  3725 nodes); `α(C7³)=33` cited from prior pure-kernel Lean certificate (not recomputed).
- G27: SRG(27,10,1,5) exact, `α(G27)=6` (B&B), `rank_Q(I−A)=7`, `θ(G27)=9` exact rational
  primal/dual PSD.
- Comparison with Phase-0 w5 `exact_calibration.json`: **no discrepancies** (exact integers
  equal; theta decimals equal to <1e-15; brackets nested).

## Independent reproduction of w1/w2/w3/lead findings (`outputs/reproduce_findings.json`)

- **w1 01_verify_rho2:** all 18 calibration cases recomputed with our independent
  evaluator; max |CLARABEL diff| = **5.09e-8**; all known-value matches.
- **w1 H2 proof:** w1 reports a general pushforward proof `rho_2(G)≤rho_2(H)` for
  `G≤_c H` (fibers are cliques in G; `F_h=Σ_{fiber} x_g`, `ν(U)=μ(∏F_h)`, moment matrix
  `B M Bᵀ⪰0`, objective preserved).  We checked both reported pushforward maps
  (`C5→C7`, non-injective `C7bar→C5`): maps are valid cohomomorphisms, fibers are cliques;
  reported moments have objective equality and PSD tolerance ok.  No flaw found in the
  pushforward algebra (degree ≤4 is preserved because basis monomials have size ≤2).
- **w1 02_exhaustive_n6:** 208 unlabeled graphs n≤6, **28,594 ordered cohom pairs,
  0 violations** (CLARABEL tolerance 1e-4; min margin −1.61e-7, solver noise);
  `rho_2=α` on all 208 graphs to ≤1.33e-7.
- **Lead H2 n=6 flagged "violation" is a numerical artifact.**  The flagged pair is
  `G=K̄5` (graph 5:0) ≤ H = cone(K̄5) (graph 6:5), `α(G)=α(H)=5`, exact
  `rho_2(K̄5)=5`.  Lead's `rho_2(H)=4.999949014` is below the exact validity lower bound
  `α(H)=5`; our independent recomputation gives CLARABEL `4.999961565` (below 5) and SCS
  `5.000015056` (above 5) — solver noise straddling 5.  Since the true `rho_2(H)≥α(H)=5`
  and `rho_2(G)=5`, no genuine H2 violation is possible here.  Detailed recheck:
  `outputs/h2_violation_recheck.json`.
- **Lead pair count differs from w1:** lead `h2_n6` reports `13,556` cohom pairs vs w1
  `28,594`.  Code inspection: `lead/scripts/h2_small.py:86-118` uses a `used[]` array and
  therefore enumerates only **injective** homomorphisms `Gbar→Hbar`, whereas the
  cohomomorphism order allows non-injective homomorphisms (w1 `rho2lib.py:163-208`).
  Lead's H2 test therefore covers a strict subset of comparable pairs.
- **w2 01_verify_small:** reported checks all true; our independent values agree with their
  symmetry-reduced generic values within solver tolerance (max diff ~1e-7 or less for the
  compared cases).
- **w2 C5² target:** SCS `4.999999915909713`, which is **8.41e-8 below** the exact α=5;
  numerical underestimate, not a lower-bound witness.  Exact value 5 is certified above.
- **w2 C5×C7 target:** SCS `6.999997270709612`, **2.73e-6 below** exact α=7
  (we recomputed `α(C5×C7)=7` with exact B&B, 309 nodes); `θ(C5×C7)=√5·θ(C7)=
  7.418529402455…`.  Therefore the true `rho_2(C5×C7)` lies in `[7, 7.418529402455…]`;
  w2's numerical value is a solver underestimate and cannot certify the lower endpoint.
- **w3 / lead C5²:** w3 symmetry-reduced SCS `5.0000000000` (plain), lead SCS
  `5.0000000271`; consistent with 5 within solver tolerance.
- **w2 02b C7²:** not present when this check ran; no claim made.
