# OPERATION C₇ CRASH — Phase 0 · seat `number-theory-deep` (task-39)

**Seat:** number-theory-deep · 2026-12-16 · anchor origin/main `a6a46ea` · wick, CPU only, no commits · dir `research/07_mechanism_campaigns/operation_c7_crash/phase0/number-theory-deep/`
**Read:** CHARTER, SEED_BUBBLE, WORKING_STATE tail, STEP23_SYNTHESIS + BRIEF, Step-23 `number_theorist` README, HYP/KILL/ASSUMPTION ledgers, archive: `cycle26/algebra/cycle26_algebra.md` (Thm A26.2a–c), gen13 `Thm S42`, CA-1/CA-3, `c7_new_math/cycle1/sift`; phase-0: fresh-eyes-generalist README, proof-architect2 README, red-team `probe_idel_*`, topologist probes.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954. **Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. What the audit changes (read this first)

- **Already in the archive (I re-derived before finding it; cite the archive, not me):** the trace–collision identity `Tr(N̂(ξ))=(7N₀(ξ)−|I|²)/2` and norm congruence (Thm A26.2a); the all-d trace/norm `O(1/|I|)` barrier (A26.2b); the `F₇[F₇ⁿ]` Frobenius dichotomy (A26.2c); the unit-lattice arithmetic obstruction (S42b); the valuation/height spectral-point kills (H22-019, Step 23 §4); the 3-point Terwilliger LP and its θ-tightness.
- **Adopted correction (proof-architect2):** `ILas₂ ≤ D_int` used `Σ_d N(d)=M²`, which level-2 PSD does not give (only `≥`). Use the `≥`-relaxation `D_int^≥`; `D_int^≥(7,2)=10` too. `D_int` is supermultiplicative ⇒ `L_ID=lim D_int(7,n)^{1/n}` exists.
- **The live arithmetic tooth is still the integer autocorrelation (IDel)** — Step-23: `D_int(7,2)=10=α`, `D_int(7,3)∈{33,34}`; number_theorist/README §2. Every route through `|z|` alone is sealed; only *count integrality* is open.
- **The exact wall.** For a code with `7∤M`, A26.2a gives `N̂(ξ)=|z(ξ)|²>0 ∀ξ`; and for a type-symmetric optimal Delsarte dual `y` the gap is the strictly positive weighted sum `θⁿ−M=(1/M)Σ_μ y_μ N̂(μ)` (verified n=2, M=10: 1.0069157=Σ). Every arithmetic bound so far shrinks this only by `O(1/M)` (A26.2b). **A multiplicative arithmetic lower bound on this sum is the missing object.**
- **Two new object candidates (this memo).** (T1) `D_pc`: the **cyclotomic phase–count** relaxation — replace the Delsarte profile by the hyperplane *count vectors* `n(ξ)∈Z_{≥0}^7` (the phases `arg z(ξ)`), not just their trace. (T2) `IDel₃`: the **integer 3-point** (integer moment) hierarchy — an integer 3-point count completion, a non-convex arithmetic constraint the level-2 SDP sees only as reals.

## 1. Wild-idea cards (8 + 1 refuted)

**W1 [Idea] Cyclotomic phase–count Delsarte (`D_pc`).** Keep the count vector `n(ξ)` (≡ `z(ξ)` up to Galois) instead of only `N̂(ξ)`: "the phases are arithmetic". First test n=2: M=11? → **T1**.

**W2 [Idea] Integer moment hierarchy (`IDel₃`).** 3-point integer counts `N₃(d,e)=#{x: x,x+d,x+e∈C}`, marginals `Σ_e N₃(d,e)=M N(d)`, S₃ symmetry: integer constraints not implied by `N`. First test: C=34 at n=3 → **T2**.

**W3 [Idea] Cubic-characteristic arithmetic (e₁,e₂,e₃∈Z).** For each orbit `{ξ,2ξ,4ξ}` the triple `(N̂(ξ),N̂(2ξ),N̂(4ξ))` is the root triple of a monic cubic with `e₁=T∈Z`, `e₂∈Z`, `e₃=Norm_{Q(ζ)/Q}(z)∈Z_{≥0}` (verified n=2). Strictly stronger than A26.2a (which uses only `e₁`, `e₃`): my trace-integral MILP at n=2, M=11 is feasible but has `e₂=624.30`, `142.09` non-integral and zero conjugates. First test: enforce `e₂∈Z` + no-zero conjugates on the LP face at n=2, M=11.

**W4 [Idea] Geometry of numbers: the Delsarte pentagon's lattice hull.** At n=2 the LP optimum is NOT a vertex: the optimal face is **28-dimensional** (dual support 12 characters; 60 random optimal LP points span affine rank 28); its type-symmetrized point is the product `a*` with `a₂=x−1`, `a₃=2x−x²`, `a₂/a₃=u₁` (cyclotomic unit). So no LP-face rigidity exists; rational rounding gives only `‖a−a*‖≥c/M³` (Liouville) ⇒ additive gap ≳θ^{-3n}. The **integer hull** (lattice points, lattice width) of this 28-dim face is uncomputed.

**W5 [Idea] BRC-type obstruction for an LP-perfect weighted difference set.** LP-perfect needs `N(d)=M a*(d)` integer ∀d; `a₂/a₃=u₁∉Q` ⇒ no LP-perfect code for any n [Proved, 1 line]. A Hasse–Minkowski / norm-square-class obstruction for near-perfect `N` is untested.

**W6 [Idea, park] p-adic Newton polygon / π-adic moments.** Mostly sealed (A26.2c, S42); what is left: `z(ξ)≡M mod π`, `v_π(N̂)` even, higher π-coefficients = hyperplane moments `Σ aᵏ n_a`. First test: `v_π(N̂)` distribution on the n=2,3 optima. Expected no lever.

**W7 [Idea, no-go likely] Weil positivity / L-function of the character-sum field.** Try a Weil form or graph-Ihara zeta; at n=1 Weil/Bochner positivity is exactly the Delsarte LP (Fejér–Riesz); no higher positivity known. Record as no-go if the form collapses to known PSD.

**W8 [Idea] Character-defined / norm-form constructions ("inside-out": x↦x⁻¹; cubic characters).** F₇^× has order 6=3·2 (cubic residues {±1}); level sets `{x∈F₇ⁿ: Σχ(x_i)=0}` or `Σx_i^{-1}=0`; test rates at n=1,2. Long-shot Branch-A scout only.

**W9 [Refuted] Diophantine approximation of θ.** θ has degree 3 (conjugates 1.2741, −11.5918; not Pisot); Liouville on `|θⁿ−M|` gives a *constant* ⇒ additive-only gap; no multiplicative content.

**W10 [Idea, cheap] Moment integrality `μ_k=Σ_ξ N̂(ξ)^k∈Z`.** μ₂=7ⁿΣN(d)², μ₃=7ⁿΣN(d)N(e)N(e−d); add `μ₂∈Z` as a nonlinear cut. First test: is there LP-feasible a at n=2, obj 11 with `49Σa(d)²∈Z`? (likely yes ⇒ no cut.)

## 2. TOP 1 — T1: cyclotomic phase–count Delsarte (`D_pc`)  [Idea + Numerical]

**Object (exact definition).** For n≥1 let `V=Z₇ⁿ`, `D={−1,0,1}ⁿ\{0}`; let `[ξ]` run over the `(7ⁿ−1)/6` projective classes of nonzero characters. A **count profile** of size M assigns to each class a vector `n(ξ)=(n_a)_{a∈Z₇}∈Z_{≥0}^7`, `Σ_a n_a=M`; put `z(ξ)=Σ_a n_a ζ^a` and extend Galois-covariantly `z(kξ)=σ_k(z(ξ))`. Set `N̂(0)=M²`, `N̂(ξ)=|z(ξ)|²`, and `a(d)=(7ⁿM)^{−1}Σ_ξ N̂(ξ)ζ^{−ξ·d}`. Define `D_pc(7,n):=max M` over count profiles with `a(0)=1`, `a(d)=0` for `d∈D`, `a(d)≥0`, `a(d)≤1`.
`[Proved]` `α(C₇ⁿ) ≤ D_pc(7,n) ≤ θⁿ` (a code gives `n_a(ξ)=#{x∈C:ξ·x=a}`; then `a=N/M` is LP-feasible). `[Proved, exact enum]` `D_pc(7,1)=3=α`, `D_pc(5,1)=2=α(C₅)`, `D_pc(5,2)=5=θ(C₅)²`.

**Exact claim to test (Conjecture PC).** `D_pc(7,2)=10` and `D_pc(7,3)=33`; in particular **no count profile at n=2 has M=11** even though the plain Delsarte LP permits 11.0069 (and the trace-quantized LP of W3 also permits 11). More generally: is `limsup D_pc(7,n)^{1/n}<θ`?

**Hidden assumption broken.** "The Delsarte spectral data `\hat a(ξ)` are arbitrary nonnegative reals; the only arithmetic is the integer autocorrelation `N(d)` (IDel)." — The Fourier values are `N̂(ξ)=|z(ξ)|²` with `z(ξ)` a sum of M 7th roots of unity (counts). The **phases** `arg z(ξ)` are integral data; the LP and IDel both forget them. A26.2a/b use only the trace and norm of `N̂` (two symmetric functions of the three conjugates) and are proved insufficient; the full count vector is strictly finer.

**Nearest prior.** Step-23 `number_theorist` README §2 (IDel; integer autocorrelation only); Thm A26.2a (same trace identity via `N₀(ξ)`), A26.2b/c; combinatorics_architect CA-1 (`Q(ℓ)=Σ_c n_c²` is the trace mean `(M²+2T)/2`, Bragg condensation); Stage16/34 phase retrieval is algorithmic (Gerchberg–Saxton), not a relaxation; proof-architect2 W4 ("algebraic norm-square cuts for IDel") is the closest proposal — T1 keeps the count vector. archive_search: no hit for count-profile / phase-resolved Delsarte; web: no hit.

**Path to Θ.** `D_pc` is a finite lattice feasibility problem for each n: if `D_pc(7,n)≤(θ−ε)ⁿ` for all n then Θ<θ. Even if not, `D_pc` at n=2,3,4 tests whether phase–count integrality has an exponential gap. A second route: prove an all-d "phase-uncertainty" inequality bounding `a(d)` for count profiles.

**First tests (executed; scripts below).**
- n=1 exact: `D_pc(7,1)=3`, `D_pc(5,1)=2` — both equal α (G1-safe); q=5 n=2: `D_pc(5,2)=5=θ²`.
- n=2: the count profile of the 10-code reproduces `a=N/M` exactly (cost 0). At M=11, simulated annealing over the 8 class count vectors (6 seeds × 200k moves, transferring one unit between parts) never reaches zero: best violation `Σ_{d∈D}a(d)²=0.002024`. The LP and trace-quantized LP both allow M=11 ⇒ **the phase–count constraint is the binding new condition** (numerically).
- Trace-quantized LP at n=2, M=11: **feasible** (HiGHS; T=[34,6,6,6,41,69,41,6], Q=[27,19,19,19,29,37,29,19]) — trace integrality alone does NOT cut; the solution has zero conjugates and non-integer e₂.
- `min|z|²` over all 8008 count vectors of M=10 is 0.002393; over 12376 of M=11: 0.018786 ⇒ the strict-positivity bound `N̂≥min|z|²` is too weak (no multiplicative gap).

**Calibration.** C₅ above; n=1 α match; G1 safe because `D_pc≥α` always ([Proved]); G27 is not a Cayley Z₇ graph. `C₅²`: `D_pc(5,2)=5=θ²` (exact).

**Kill criterion.** (i) An explicit PC count profile at n=2, M=11 (SA never found it; a CP-SAT/branch search finding it kills the conjecture and shows the relaxation is weaker than IDel). (ii) `D_pc(7,n)=D_int(7,n)` for n=2,3 with the IDel sequence θ-tight ⇒ T1 adds nothing. (iii) Any argument that LP-near-optimal count profiles exist (phase–count gap `o(θⁿ)`) ⇒ no all-d lever. Honest status: [Numerical] only; SA is not a proof of M=11 infeasibility.

## 3. TOP 2 — T2: the integer moment hierarchy (`IDel₃`)  [Idea + Conjecture]

**Objects.** For `C⊆Z₇ⁿ`, `|C|=M`, `k≥2`: `N_k(d₁,…,d_{k−1})=#{x: x,x+d₁,…,x+d_{k−1}∈C}∈Z_{≥0}`.
`[Proved]` `N_2=N`; `Σ_{d_k}N_{k+1}(d₁..d_k)=M N_k(d₁..d_{k−1})`; `N_k` invariant under affine relabelings of the k points; `N_k=0` if any `d_i` or `d_i−d_j∈D`; `N_k(0,..,0)=M`; and the Fourier bispectrum factorises (`\hat N₃(ξ,η)=z(ξ)\overline{z(η−ξ)}z(η)` up to convention), so `|\hat N₃|=√(N̂(ξ)N̂(η−ξ)N̂(η))`. `[Proved]` convolution powers: `r_r(t)=#{(x₁..x_r)∈C^r:Σx_i=t}∈Z_{≥0}` and `\hat r_r=z(ξ)^r`.
**`IDel₃(7,n):=max M`** over integer `N,N₃` with (a) `N` IDel-feasible, (b) `N₃` integer, S₃-symmetric, supported off boxes, `N₃(d,0)=N(d)`, and `Σ_e N₃(d,e)=M N(d)`. `[Proved]` `α(C₇ⁿ) ≤ IDel₃ ≤ IDel₂ = D_int ≤ θⁿ`.

**Exact claim to test (Conjecture MO).** `IDel₃(7,3)=33`: no `IDel₂`-feasible `(N,M=34)` admits an integer `N₃` with these marginals — so the integer 3-point hierarchy decides the live `D_int(7,3)∈{33,34}` question. (At n=2, `IDel₃(7,2)=10=α` trivially, because α=10=IDel₂.)

**Hidden assumption broken.** "The integrality gap is a 2-point phenomenon: once the integer autocorrelation `N` is fixed, no further arithmetic obstruction exists (and `ILas₂≤D_int` is the last arithmetic word)." The 3-point count is not determined by `N`; its *integer* existence is a non-convex arithmetic constraint, whereas the level-2 SDP sees the same `N₃` only as real moments (and its LP shadow is the sealed 3-point Terwilliger LP).

**Nearest prior.** real 3-point Terwilliger/Lasserre level-2 (sealed; `Thm 34-T1.3`); Stage-32 triple correlation `t(x,y)=|C∩(C+x)∩(C+y)|/|C|` (real moment); CA-3 4-point additive energy; `ILas₂` (integral Lasserre, orbit moments, not integer 3-point counts); Tseng–Yu exact-size 3-point type-LP (real). No archive hit for an *integer* 3-point Delsarte / integer moment hierarchy; web negative.

**Path to Θ.** `α_n≤…≤IDel₃≤IDel₂≤θⁿ` is a nonincreasing sequence of integer upper bounds; if `limsup IDel_k^{1/n}<θ` for some finite k (or all k), then Θ<θ. Conversely a proof that all finite levels are θ-tight says integrality is not the wall.

**First test.** n=3, M=34: does any IDel₂ candidate `N` admit an integer `N₃`? `N₃(d,e)` has 343² entries before S₃ and D₇≀S₃ orbit reduction; formulate the MILP over N (158 translation classes) plus N₃ orbit classes with the marginal identities. Cheaper pre-test: relax `N₃≥0` to real — does the 3-point LP already forbid every 34-`N`? If not, integrality is the only new bit.

**Calibration.** `IDel₃(7,2)=10=α`; n=1: `IDel₃=3=α`; C₅ analogue. **Kill criterion.** If `IDel₃(7,n)=IDel₂(7,n)` for n=2,3,4 (no extra cut), 3-point integer consistency is vacuous and the hierarchy is dead; if the whole hierarchy is θ-tight, the arithmetic door is closed, not opened.

## 4. One thing I would do with 100 hours and no fear

Build the **arithmetic moment tower** and decide whether it has an exponential gap: (a) exact `D_pc` and `IDel₃` at n=2,3 (CP-SAT/branch-and-bound on the count vectors), then n=4; (b) classify the integer-hull boundary of the n=2 optimal face (all IDel-optimal lattice points; which are code-realizable?), plus its lattice width (W4); (c) test the cubic-characteristic (e₂,e₃) refinement on the n=2 LP face; (d) if any sequence shows `(θ−ε)ⁿ`, look for a tensor-stable arithmetic certificate (Delsarte-dual analogue) to make it all-n; if all are θ-tight, prove integrality is not the obstruction and carry that no-go to the R-column. In parallel: census of the 980 n=2 optima's count vectors `n(ξ)` — does the phase field satisfy an identity the LP-optimal face cannot?

## 5. Cross-pollination (read: fresh-eyes-generalist + proof-architect2 README, red-team probes, topologist probes)

- **fresh-eyes-generalist**: their theta-face identity `θⁿ−M=θⁿ(1/(7ⁿM))Σ_{k∉Z_n}L(k)|Ŝ(k)|²` is the explicit C₇ form of the general Delsarte gap `θⁿ−M=(1/M)Σ y_μN̂(μ)` (§0). Their "magnetic moment" `M(C)=max_ℓ|p̂_C(ℓ)|` is the modulus of `z(ℓ)/M`; the *phase* of the same field is exactly my count vector (T1). Their FE-1 equality-rigidity meets my computation: the n=2 LP optimal face is **28-dimensional** (dual support 12 chars), so no LP-face rigidity exists — rigidity must be arithmetic/probabilistic.
- **proof-architect2**: their W4 (algebraic norm-square cuts for IDel) is T1/W3's starting point; I add the tests — trace-only cut feasible at n=2, M=11; `e₂`-integrality is the next level. I adopt their `Σ_dN(d)=M²` (`≥`) correction (`D_int^≥`). Their ranking puts IDel as "most likely to create new mathematics"; T1/T2 are two concrete arithmetic strengthenings. Their W/S/D taxonomy: `D_pc` and `IDel_k` are new S-schemes; a finite value alone is F (diagnostic).
- **red-team** `probe_idel_iv/relax/n3_ge`: their `≥`-relaxation n=2 still gives 10; my trace-integral MILP at M=11 is a different (weaker) arithmetic relaxation that stays feasible ⇒ the first cut is **integer** N at n=2, not trace integrality.
- **topologist** probes: no direct intersection; their configuration counts could supply the `n_a(ξ)` distributions T1 needs.
- **fusion ask:** intersect fresh-eyes' `eps` data with the T1 count profile — is `eps` a function of the count vector? Does the Bragg peak `|z(ℓ)|/M` determine the trace via `7Q=M²+2T`? A joint `(Q(ℓ),|z(ℓ)|)` census of the 980 optima is cheap and would show whether the phase–count structure sees the Bragg signal.

## 6. Files (this seat dir; CPU only; no commits)

- `nt_core.py` — LP product/face data, trace–collision on n=1,2 codes, e₂,e₃, min|z|².
- `nt_trace_integral_milp.py` — trace-quantized LP at n=2, M=11: feasible.
- `nt_pc_delsarte.py` — n=1 exact calibration; n=2 PC simulated annealing.
- `nt_results.txt` — stdout of the three scripts (the n=2 10-code is re-found by HiGHS inside `nt_core.py`).

**Bottom line.** No corridor move. After the audit the number-theory frontier is exactly the integer autocorrelation door; I add two new arithmetic relaxations with first tests (phase–count `D_pc`; integer 3-point `IDel₃`), one [Numerical] hint that phase–count is binding at n=2 (M=11 not reached), several [Proved] small facts (cubic characteristic e₁,e₂,e₃; 28-dim optimal face; a₂/a₃=u₁), and a clean list of what stays sealed.