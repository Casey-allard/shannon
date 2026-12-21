# c7-l-w5 — Phase 1: theta-weighted block systems, recursive products, fractional weights, gauge/orbit screening

Worker `c7-l-w5` in Pod L, Phase 1. Read first: campaign
`PHASE0_SYNTHESIS.md`, phase-0 `OBJECT.md` §1–4 and §6.4, `BLOCKER.md` §5, and
this worker's phase-0 Delsarte/quotient/circular-rounding outputs. Wrote only
under this member directory, no git/installs/subagents, Python
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Status:** finite screening and exact structural computations only. No
finite-level value is promoted to a `Θ(C7)` claim; certified corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ=3.3176672073940954`.

## 0. Tools and calibrations

- Weighted Lovász theta (valid upper bound on weighted capacity
  `R(H,w)=sup_N α_w(H^⊠N)^{1/N}`):
  `θ_w(H) = max ⟨√w√w^T, X⟩` over `X⪰0`, `Tr X=1`, `X_ij=0` for each distinct edge
  `{i,j}` of `H` (`X` PSD). Implemented in `scripts/theta_common.py`
  (CLARABEL), calibrated: `θ(C7)=3.317667207394`, `θ(C5)=√5=2.2360679775`,
  `θ(K3)=1`, `θ(edgeless3)=3`.
- Exact weighted independence `α_w` via HiGHS MILP.
- For a block system `A=(A_a)` at width `m`: `H_A` edges `{a,b}` iff some
  `x∈A_a,y∈A_b` satisfy `x~y`; weights `w_a=|A_a|`. Screen:
  `R_m(A) ≤ θ_w(H_A)^{1/m}` (phase-0 OBJECT Def. 1.5/B7) and
  `R_m(A) ≤ θ` unconditionally.
- Abelian-Cayley Lovász theta via the exact LP
  `max Σ y(g)` s.t. `y(0)=1`, `y(s)=0` on `S`, `Σ y(g)χ(g)≥0` for all
  characters; calibrated `θ(C7)=3.317667207394`,
  `θ(C7²)=11.006915699018` (equals `θ²`).

## 1. Direction (1) — orthonormal representation / X* / dual kernel weights

Exact data reproduced (`scripts/theta_primal_blocks.py`,
`outputs/theta_primal_blocks.json`):

- `X*` circulant first row `f=(1/7,0,f2,f3,f3,f2,0)` with
  `f2=0.11456253368640548`, `f3=0.05098512398460136`; `Tr X*=1`,
  eigenvalues `{θ/7, 1/2−θ/14, 1/2−θ/14, 0,0,0,0}`, edge entries `0`,
  row sum `θ/7`, and `M*X*=0` for `M*=θI−J+yA`, `y=(7−θ)/2=1.8411663963`.
- `G=7X*` has eigenvalues `(θ, y, y, 0,0,0,0)`. Rows of a rank-3 factor `U`
  are unit umbrellas (`||u_i||=1`, `u_i·u_j=(7X*)_{ij}`:
  distance `0,±1,±2,±3` values `1, 0, 0.8019377358, 0.3568958679`).
  Mean handle `c` gives `c·u_i=0.688441... = √(θ/7)` for all `i`, and
  `1/(c·u_i)^2 = 7/θ = 2.1099162642` (this is `θ(complement C7)`).
- Weights derived from `X*`, the dual kernel `h` (inverse DFT of
  `w(a)=θ+(7−θ)cos(2πa/7)`, i.e. `h=(θ,y,0,0,0,0,y)`), the dual multipliers,
  and the Delsarte LP primal support. Single-copy `C7` results:

| weight `w` on `C7` | Σw | θ_w(H) | α_w(H) | θ_w/α_w |
|---|---:|---:|---:|---:|
| uniform `1` | 7 | 3.317667207 | 3 | 1.105889 |
| `X*` row `f` | 1 | 0.371982210 | 0.371982210 | 1 |
| `7f` (= first row `G`) | 7 | 2.603875472 | 2.603875472 | 1 |
| `49f` | 49 | 18.227128301 | 18.227128301 | 1 |
| dual multiplier `(7,α,β,0,0,β,α)` | 49 | 11.996542151 | 11.996542150 | 1 |
| dual kernel `h` | 7 | 3.682332793 | 3.682332793 | 1 |
| Delsarte primal type `a_{±2},a_{±3}` | 4.635334 | 3.207750943 | 3.207750943 | 1 |

Thus every deterministic nonuniform theta/dual-derived weight vector on `C7`
has `θ_w = α_w` (weighted-theta gap collapses); the only fractional gap seen
is uniform weights (ratio `θ/3`).

Tensor-product weights on `C7^m` (`w(x)=∏ w(x_i)`): weighted theta is
multiplicative under the strong product for product weights, checked at `m=2`
to `<1e-12`:
`Xstar_row_scaled_7`: `6.780167472 = 2.603875472²` (root 2.603875);
dual kernel: `13.559574796 = 3.682332793²` (root 3.682333);
Delsarte primal: `10.289666114 = 3.207750943²` (root 3.207751);
uniform: `11.006915699 = θ²` (root θ). By multiplicativity the `m=3` roots are
the same bases.

Block alphabets from theta data: level sets of the `X*`-derived tensor weight
on `C7^m` give `3` independent level sets at `m=2` and `4` at `m=3`; the
resulting weighted screen roots are `3.000000` at both `m=2,3` (not
theta-tight). No orthonormal/theta-derived candidate reaches θ.

## 2. Direction (2) — recursive products and fixed-point rates

`scripts/recursive_products.py`, `outputs/recursive_products.json`:

- Coordinate composition `A×B` (words `(x,y)`, `x∈A_a`, `y∈B_b`, width `m+m'`)
  has `H_{A×B} = H_A ⊠ H_B` and product weights. Verified directly on
  `A1`(signed-perm orbit partition at m=2, weights `[4,8,1]`, edges
  `{0-1,0-2}`) × `A2`(coset line m=2, 7 versions weight 7): 21 product
  versions, directly computed edges equal the strong-product edge list.
- Weighted theta is multiplicative: `θ_w(A1×A2)=63.000000001 = 9·7`; root at
  width 4 is `63^{1/4}=2.817313 = √(3·2.645751)`. `A2×A2` has `θ_w=49`,
  width-4 root `2.645751 =` base root.
- Rate inequality: `R_{m+m'}(A×B) ≥ R_m(A)R_{m'}(B)` (take products of row
  codes / weighted independent sets). For equal widths the induced recursion
  is `r_{new} = √(r_A r_B) ≤ max(r_A,r_B)`; its fixed points are the constant
  rates `r`, and iterating with any base `r_*` converges to `r_*`, never above
  the largest base root.
- **Re-encoding:** row-code substitution `A ↦ A^{[N]}` at width `mN` has the
  same rate functional `R_{mN}=R_m(A)` (phase-0 Lemma 2.1); selective
  subproducts have rate ≤ product rate by subgraph monotonicity.
- Tested base roots (all finite screen values): `2.645751` (coset m=2),
  `3.0` (orbit/shell systems m=2,3), `3.188734`, `3.309516`, `3.317667=θ`
  (coset lines m=3). **Conclusion:** no product/re-encoding recursion produces
  a rate above its largest primitive base rate (so none exceeds θ); the only
  screen-theta-tight primitive systems found are the 8 coset systems at m=3
  (below), which already sit at root θ.

## 3. Direction (3) — non-integer / fractional weights

`scripts/weighted_explore.py`, `outputs/weighted_explore.json`:

- Random Dirichlet weights on `C7` (40 trials, full support): 39/40 have
  `θ_w/α_w=1` within `1e-6` (max ratio `1.025193`, mean `1.00063`). With one
  random zero coordinate: 40/40 have `θ_w=α_w`. Weighted theta generically
  collapses to weighted independence on `C7`; a strict fractional gap occurs
  only for balanced full-support weights (uniform ratio `θ/3=1.105889`).
- Delsarte LP fractional weights at `m=2` (primal support types and orbit
  normalizations; `θ²=11.006916`):
  - per-vertex `a_type`: Σw=63.1483, `θ_w=24.512449`, root `4.951005`;
  - `a_type/|orbit|`: Σw=10.006916, `θ_w=3.458089`, root `1.859594`;
  - `a_type·|orbit|`: Σw=437.559, `θ_w=187.137412`, root `13.679818`.
  None is theta-tight; normalization matters and nonuniform weights are not
  constrained to lie below θ (a weighted graph can have `θ_w>θ`).
- Signed-permutation orbit graph at `m=2` (10 orbit vertices) with real
  weights: uniform orbit sizes `θ_w=α_w=16`; primal `a_t`: `4.635334` (equal
  α); `a_t·|orbit|`: `30.465349` (equal α); dual-multiplier products:
  `4632.279` (equal α). All collapse to weighted independence.
- Functional checks: `θ_{3.5w}=3.500000000·θ_w` (scale error `1.1e-10`);
  `θ_{w1+w2}=3.7 ≤ θ_{w1}+θ_{w2}=4.5`.
- **Conclusion:** fractional weights do not create a new θ-tight bound; on
  `C7` they generically collapse to `θ_w=α_w`, and nonuniform scaling can
  leave the unweighted θ normalization entirely.

## 4. Direction (4) — gauge/orbit block systems at m=2,3

`scripts/block_systems.py`, `outputs/block_systems.json`. All candidates are
explicit finite block systems (disjoint independent versions; validity
checked). `root := θ_w(H_A)^{1/m}`; `root<θ` strictly rules out θ-tightness by
the weighted-theta screen.

| family | m | count | root θ_w^{1/m} | verdict |
|---|---:|---:|---|---|
| signed-perm orbit partitions | 2 | 5 | all `3.000000` | ruled out |
| signed-perm orbit partitions | 3 | 15 | all `3.000000` | ruled out |
| sign-flip independent-orbit systems | 2 | 9 orbits, all 511 subsets | max `3.000000` | ruled out |
| sign-flip independent-orbit systems | 3 | 27 independent orbits | all-as-versions `3.000000` | ruled out |
| coordinate-permutation orbits | 2 | 21 independent orbits | all-as-versions `3.234606` | ruled out |
| coordinate-permutation orbits | 3 | 42 independent orbits | all-as-versions `3.168826` | ruled out |
| coset systems (independent lines) | 2 | 4 | all `2.645751` (quotient `K7`) | ruled out |
| coset systems (independent lines) | 3 | 44 | `12×2.853056`, `12×3.188734`, `12×3.309516`, **`8×θ=3.317667`** | 8 theta-screen-tight candidates |

The 8 tight coset systems are exactly the lines `H=⟨(1,b,c)⟩` with
`bc≡±1 mod 7`, `b,c∈{2,3,4,5}`:
`(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`
(8 lines; the generator can be normalized to pivot coordinate 1).

**Exact data for these 8 candidates** (`scripts/tight_candidates.py`,
`outputs/tight_candidates.json`): quotient `Q_H` on `Z7²` has `|S_H|=26`
(degree 26), computed `θ(Q_H)=θ³/7=5.216754752741` (matches the Cayley LP and
SDP), and `α(Q_H)=4` exact (HiGHS optimal for all 8). Spectrum of the Cayley
matrix (via 2-D FFT) ranges `[-6.4058132074, 26]`; Hoffman ratio bound
`9.686066` is far from tight. Coset weights are `|H|=7`, so
`θ_w(H_A)=7θ(Q_H)=θ³=36.51728298` and the weighted-theta root is exactly θ.
Consequence: for such an `H`,
`R_3(A)=(7·Θ(Q_H))^{1/3} ≤ θ` with equality iff
`Θ(Q_H)=θ(Q_H)=θ³/7`; if `Q_H` were theta-tight, then
`Θ(C7) ≥ R_3(A)=θ`, hence `Θ(C7)=θ`. This is a **finite 49-vertex sufficient
target**, not proved. A greedy independent set in `Q_H^⊠2` of size 16 for
`H=⟨(1,2,3)⟩` lifts to a verified 784-word code in `C7^6` (rate
`784^{1/6}=3.036589`); upper screen on `α(Q_H^⊠2)` is `θ(Q_H)^2=27.21453`.

## 5. Claim ledger (Phase 1)

| # | Claim | Status |
|---|---|---|
| 1 | weighted-theta SDP/calibrations; abelian Cayley LP | proved/computed exact |
| 2 | X*/dual/umbrella identities; deterministic theta weights collapse `θ_w=α_w` on C7 | computed, exact arithmetic checks |
| 3 | tensor product weights multiplicative (checked m=2) and roots = bases | computed exact |
| 4 | product composition gives `H_{A×B}=H_A⊠H_B`; `θ_w` multiplicative; rate recurrence/fixed points | computer-assisted exact; proved inequalities |
| 5 | noninteger weights generically collapse; Delsarte fractional weight roots; orbit weight collapse | computed |
| 6 | gauge/orbit screen table; 8 coset lines at m=3 are exactly θ-screen-tight | computer-assisted exact (SDP/LP/MILP) |
| 7 | 8 tight quotient graphs Q_H: |S|=26, θ(Q_H)=θ³/7, α=4; greedy lifted 784-word code in C7^6 | computer-assisted exact + finite witness |
| 8 | If any Q_H is theta-tight then Θ(C7)=θ | proved conditional (finite target) |

## 6. Files / reproduce

- `scripts/theta_common.py` — weighted theta SDP, weighted alpha, conflict helpers.
- `scripts/block_systems.py` → `outputs/block_systems.{json,log}`
- `scripts/tight_candidates.py` → `outputs/tight_candidates.{json,log}`
- `scripts/theta_primal_blocks.py` → `outputs/theta_primal_blocks.{json,log}`
- `scripts/recursive_products.py` → `outputs/recursive_products.{json,log}`
- `scripts/weighted_explore.py` → `outputs/weighted_explore.{json,log}`

Run each with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
