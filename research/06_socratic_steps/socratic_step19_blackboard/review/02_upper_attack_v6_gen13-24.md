# Review digest 02 — `research/01_spectral_and_upper_atlas/upper_attack_v6/` generations 13–24

Reader partition: `research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/` … `gen24/` (every subdirectory). Written incrementally;
per-generation blocks come first (Section 2, which also carries the raw results / mechanisms / open items for
that generation, tagged **[R]** result, **[M]** mechanism + how it ended, **[O]** open/unfinished), then the
consolidated Sections 1 and 3–8 at the end of the file.

Conventions of the source (needed to read anything below):
- Each generation has three "theorist" tracks (`fourier/`, `spectrum/`, `wild/`; from gen21 also `wild2/`),
  an `oracle/` directory (numerical probes + JSON results), and a `redteam/` directory (audit scripts,
  per-track `diagnosis_*.md`, and a `genN_final_verdict.md`). Phase A = proposal, B = oracle probe,
  C = red-team diagnosis, D = repair ("phase_d"). Theorem labels: `G..` = fourier, `S..` = spectrum, `W..` = wild.
- **Verification tier used by the source:** every "theorem" here is *proved on paper by an LLM theorist agent,
  with a numerical verify script, then re-checked by a separate LLM "red-team" script*. Nothing in gen13–24 is
  Lean-certified. I report "paper proof + numerical verify + red-team script PASS" as the tier unless stated.
  The prose is heavily inflated ("LANDMARK", "PERMANENT", "HISTORIC"); I strip the adjectives and keep the statement.
- Notation: ϑ = ϑ(C₇) = 3.3176672; H_f(C₇) = 3.5 (fractional Haemers / fractional chromatic of complement style
  bound 7/2); 𝒜_n = {0,±1,±2}ⁿ "active" frequencies (where the Lovász dual Q̂ > 0), 𝒵_n = frequencies with at
  least one coordinate ±3 ("kernel"/"Bragg" zone, Q̂ = 0); ρ_n = |S|/ϑⁿ; S_k = the repo's record independent sets
  in C₇^k (|S_1..S_5| = 3,10,33,108,367; S_10 = 134,753); V_5 = a linear (5,3)-type code over F₇; W_r = dual code;
  Θ_lin = capacity restricted to F₇-linear codes; Las_2 = Lasserre level 2.

---

## 2. Chronological account (with per-generation results, mechanisms, open items)

### Gen 13 (`gen13/`, 28 files: 10 md, 15 py, 3 json)

**Questions.** (fourier) Can non-convolutional bivariate multiplicity-CLP polynomial certificates beat 3.5? Where
is the Galois signature separating edge-free linear codes from random ones? (spectrum) Does a product-type
4-point Las_2 primal exist on C₇ⁿ; can arithmetic of ℤ[ζ₇] (integrality, norms, congruences) bound the Fourier
spectrum of a code? (wild) Can any bound that sees only the pair-correlation / power spectrum on (ℝ/3.5ℤ)ⁿ beat ϑ?

**What came out.**
- **[R] Thm G37(a)–(b)** (`gen13/fourier/gen13_proposal.md`, `gen13_phase_d.md`; red-team "airtight"): for any field,
  any multiplicity schedule s(n), any bivariate polynomial P(x,y) whose Hasse-derivative matrix M vanishes on
  non-edges of C_pⁿ with average diagonal block rank R̄₀: rank(M)/R̄₀ ≥ (p/2)ⁿ. Proof: shift-average to make
  diagonal ranks uniform, extract invertible diagonal sub-blocks, the result fits the blow-up graph
  C_pⁿ[K̄_b], and minrk of that is ≥ (p/2)ⁿ·b (fractional Haemers bound, gen1 spectrum Thm 1). So every
  *non-adaptive* multiplicity-CLP certificate is ≥ 3.5ⁿ. Degree corollary D ≥ (p−o(1))s. Sharp example:
  `C5_s2_D6_F5` has rank/R̄₀ = 5/2 exactly. **Scope caveat kept by red-team: adaptive (I-dependent) polynomials are
  outside the hypothesis.**
- **[R] Thm G38(a)′** σ₂ phase transition: with α_j the Galois conjugates of the Lovász edge weight,
  (1+2α₂)/(1+2α₁) = −1 on C₅ but = 2.603875 on C₇; a random linear code at Lovász rate has
  E[S₂] = 1 + 2.603875ⁿ whereas every edge-free linear code has S₂ = 1; σ₃ gives ratio (−0.286208)ⁿ → no
  separation. Variance over random subspaces = (2+o(1))·0.775769ⁿ (collinearity factor 2 added in repair).
  This is an **early appearance of the "second Galois conjugate" asymmetry between C₅ and C₇** (see §7).
- **[R] Thm G38(b)** off-Lovász "odd-n₁ wedge": the σ₂ mass of a near-Lovász linear code's dual must sit on
  dual vectors with type fractions p₂ ≥ 0.555955·p₁ (the typical Lovász shell has p₂/p₁ = 0.445042); σ₃ active
  weight floor wt ≥ 0.5900. Measured 96–100% of σ₂ mass in the wedge on 6 codes (D₄, V₅, V₅², V₅³, SA_10_6, SA_13_8).
- **[R] Thm G38(c)′,(d)** exact hyperplane-partition conservation law and hyperplane-spectrum Parseval identity
  for Φ₂(H) = Σ_{w∈W_r∖H}(−ψ̂₂(w)) over all (7^r−1)/6 hyperplanes H of the dual code; consequence (Cauchy–Schwarz):
  every near-Lovász linear code either has a non-flat hyperplane spectrum or has ≥ 7^{εn} odd-n₁ active dual
  vectors in the wedge. Also 18 "cross-Galois bilinear identities" (Poisson summation), verified < 1e-8 on V₅.
- **[M] Thm G38(e)** coupled primal–dual type-mass LP for Θ_lin (σ₁,σ₂,σ₃, bilinear identities, R_PSD,
  {0,±a}ⁿ-freeness): **stays feasible up to R = R* − o(1)** via explicit 2-atom dual ghosts
  ((0.75,0.05,0.20),(0.70,0.05,0.25) at n=25). Reason given: type-mass LPs do not see additive closure of the
  dual subspace. Ended: proved insufficient (ghost).
- **[R] Thm S41(a)′** Hölder (L⁴–L^{4/3}) lower bound: for every k and every feasible 2-point primal x^(k) on
  C_p^k of value τ^k, the "3-point Schur base" Λ^tot(x^(k)) ≥ (pτ³/(ϑ⁴C_{4/3}))^k(1−τ^{−k})⁴, C_{4/3}(C₇)=1.55444276;
  blows up for τ > τ₀(C₇) = 2.996420 (τ₀(C₅) = 2.052882). Scope (red-team): this shows blow-up of the Schur base
  only; turning it into "product-lifted 4-point moment matrices are not PSD" needs three further conditions,
  checked numerically only on C₇² SLSQP minimizers. Tier: paper proof for the inequality; numerical for the lift.
- **[R] Thm S41(b)′**: no nonzero edge-vanishing 3-point moment y₃ has B₁₂(ξ) ∈ span(v_ξ) (forces y₃ ≡ 0;
  SVD null_dim = 0 on C₇¹, C₇²). Las_2 with non-negative edge multipliers collapses to plain Las_2
  (C₅ = 2.0, C₇ = 3.0, C̄₇ = 2.0 by SCS).
- **[R, numerical] G13-S1a/b**: Las_2 on C₇⁴ restricted to sparse shift bases "0,0,0,2;1,1,1,2" (m_orb=37,
  4,786 vars) and "0,0,0,2;1,1,1,3" (4,721 vars), ADMM, low accuracy (residuals ~3e-4): primal/dual
  121.1673/121.1566 and 121.0239/121.1265 vs ϑ⁴ = 121.152193. Read by the source as "pinned at ϑ⁴"; all 7
  sparse bases tried so far stall there. **This is a restricted-basis relaxation at ADMM accuracy, not the value of
  Las_2(C₇⁴).**
- **[R] Thm S42(a)**: log-unit lattice of ℤ[ζ₇]⁺ is an exact A₂ hexagonal lattice, side L₇ = 1.02513870,
  regulator R₇ = 0.52545468, L∞ Voronoi radius 0.46614984; the 1-D optimum {0,2,4} realises the unit
  u₁ = 1+2cos(2π/7) as its Fourier coefficients (2.2470, 0.5550, 0.8019; norm −1).
- **[M] Thm S42(b)′ (arithmetic obstruction).** Claim: no argument using only (i) z_ω ∈ ℤ[ζ₇] incl. Galois-norm
  inequalities |z_ω z_{2ω} z_{3ω}| ≥ 1, (ii) the congruence z_ω ≡ |S| mod (1−ζ₇), (iii) Lovász active
  conservation, (iv) Parseval, can prove Θ < ϑ — because one can choose units η₁^a u₁^b whose large conjugate
  (~ϑ^d) sits on the kernel frequency and whose two small conjugates sit on the active ones, padding Parseval
  with rational integers on frequencies containing all three classes {1,2,3}. Active LHS → O(0.057779^d).
  Phase A version violated Parseval (red-team caught, repaired). **The witnesses are spectra of numbers, not of
  sets**; the escape named by the source is the Boolean convolution 7^d z_{2ω} = z_ω² + Σ_{η≠ω} z_η z_{2ω−η}.
  Oracle `G13-S2`: on real codes the fraction of Fourier coefficients that are exact units goes
  100% → 37.5% → 7.02% → 4.75% → 0.29% (S₁..S₅) and 0 of 393,660 on S₁₀. **Directly relevant to the Step-19
  "arithmetic at the prime above 7 closed" item — this is an earlier closure of the same family.**
- **[R] Thm W21.1′**: (1) cubic identity Σ_{u<0}|u|(|u|+1)² = Σ_{u>0}u(u−1)² whenever Σu=Σu²=Σu³;
  (2) half-cell shifted box function g_sym: F_n(S) = Σg_sym³/(2ⁿ|S|) lies in [1.073351ⁿ, 1.156426ⁿ]
  (exhaustive over all 242,972 independent sets of C₇² containing 0; SA on C₇³; S₁₀ gives 1.09044447¹⁰);
  (3) for every independent S and every subset J of coordinates, E_{q_cont}[Π_{j∈J} φ_{|ω_j|}] = 1 with
  φ = (1.054958, 1.042213, 0.968541, 0); hence E_cont[n₃/n] ≤ 1 − ϑ/3.5 = 0.052095.
- **[M] Thm W21.2′**: fixed-k tube-fibre / marginal / entropy / KL functionals cannot separate — explicit
  PSD spectral measure (product of a k-dim code's spectrum restricted to 𝒵_n, plus a Bragg atom) matches all
  fixed-k marginals with ρ_n = 1. Red-team: the ghost fails at extensive order j = γn (blow-up 1.003809ⁿ) and
  violates spatial edge-vanishing — so scoped to fixed k.
- **[M] Thm W21.3 (the 2-point closure).** Identity: with M₁(z) = (1+z)I + (½ + z·c_edge)A_{C₇}, for *any* u with
  u(0)=1 and u=0 on edges, Σ_ω Π_i(1+zφ_{|ω_i|}) q_cont(ω) = (M₁(z)^{⊗n}u)(0) = (1+z)ⁿ for all z. So all the W21.1(3)
  conservation laws are consequences of edge-vanishing alone. Witnesses u_*^{(4..7)} (from gen12 Thm W20.4:
  B_n-invariant, PSD, u ≥ 0, edge-vanishing, û supported on {0}∪𝒵_n, û(0) = ϑⁿ, box g ≤ 1) tensor to every n ≥ 4.
  Conclusion of source: **no inequality in the pair-correlation/power spectrum alone (PSD, positivity,
  edge-vanishing, box packing, all-order conservation, fixed-k fibre caps) beats ϑⁿ for n ≥ 4.** Tier: paper proof
  + numerical witnesses (interior slack s₄..s₇ = 0.0267, 0.0180, 0.0085, 0.0041 — shrinking; n ≥ 8 by tensoring).
- **[O] named for gen14:** multi-vector additive closure of the dual code in the wedge; genuine 3-point /
  bispectrum constraints on the torus; non-product connected 4-point Las_2 primal; adaptive polynomial method
  (explicitly "the exact surviving loophole outside Thm G37(a)").

Files of note: `gen13/oracle/probe_spectrum_g13.py` (drives the read-only Sprint-5 `build_c7_4_scs` builder +
"Equilibrated Chunked-Cholesky ADMM"; exact integer norms N(z_ω) and (1−ζ₇)-adic valuations on S₁..S₅, S₁₀),
`probe_fourier_g13.py` (exact hyperplane spectra of 6 linear codes incl. 19,608 hyperplanes of V₅³),
`probe_wild_g13.py` (exact 7¹⁰-vertex evaluation for S₁₀).

