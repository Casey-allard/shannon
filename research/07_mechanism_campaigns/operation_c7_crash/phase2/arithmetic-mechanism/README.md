# OPERATION C₇ CRASH — Phase 2 · seat `arithmetic-mechanism` (task-49)

**Date** 2026-12-16 · **Anchor** origin/main `01cd173` · host wick (CPU only, no commits) · dir `research/07_mechanism_campaigns/operation_c7_crash/phase2/arithmetic-mechanism/`
**Read** PHASE0/1 syntheses; phase0 number-theory-deep, proof-architect2, red-team; phase1 idel-higher, rigidity-bound; Step23 algebraic_geometer (AG-1 θ-rank); archive_search (`D_pc`, `count vector`, `theta-rank`, `cyclotomic`).
**Tags** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Corridor unchanged: 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. One screen

1. **[Proved] D_pc is supermultiplicative and NOT submultiplicative.** Tensor product of count profiles = convolution of count vectors ⇒ D_pc(n+m) ≥ D_pc(n)D_pc(m) ⇒ `L_pc := lim_n D_pc(7,n)^{1/n} = sup_n D_pc(7,n)^{1/n} ∈ [Θ, θ]` exists (Fekete). D_pc(1)²=9 < 10=D_pc(2) ⇒ no submultiplicativity (submultiplicativity would also give limsup≤√10=3.1623<Θ_lo, impossible). So the all-n object is **L_pc**; L_pc<θ ⇒ Θ<θ (only this direction is valid: L_pc≥Θ is a relaxation, so Θ<θ does not force L_pc<θ). No multiplicative invariant is known: D_pc is only supermultiplicative, not a spectral point.
2. **[Numerical] The n=2 phase-count tooth does not persist at n=3 in any relaxation I could build.** Triple enumeration: |T₃₄|=240,668, |T₃₅|=244,941, |T₃₆|=325,440, |T₃₇|=378,531, |T₁₁|=854 (checks phase 1). The ordered triple (2N̂(ξ),2N̂(2ξ),2N̂(4ξ)) is determined by block1∈R³; ConvHull(V₃₆) has 456 facets. The conv(T) LP is feasible at 34,35,36 and infeasible at 37 ⇒ value 36=⌊θ³⌋. Adding the remaining D_pc inequalities a(d)≥0, a(d)≤1 leaves 34,35,36 feasible (a(d) formula validated to 1e−16 on the 33-code). The trace-quantised LP + positivity is also feasible at 36. Hence **D_pc(7,3)∈{33,34,35,36} remains open**; only the full integer count profile at 57 orbits can cut.
3. **[Proved] Arithmetic identities.** For a count vector n(ξ): T(ξ):=Tr(2N̂)=7Q−M² with Q=Σn_a²∈Z, hence **T≡−M² (mod 7)**. Σ_orbits T=7ⁿM−M² ⇒ Σ_orbits Q=[7ⁿM+(N_orb−1)M²]/7. N̂(ξ)≥μ(M):=min positive |z|²: μ(36)=2.8910e−5, μ(35)=2.6875e−4.
4. **Task answers.** all-n formulation → L_pc (MC-1); submultiplicative → NO [Proved]; norm/height/trace inequality → only T-residue and positivity; both θ-tight at n=3 [Numerical]; θ-rank × arithmetic → MC-3 (τ_arith proposal); full count-vector hierarchy → §2, D_pc^{(k)}.
5. **[Correction — own error]** an intermediate run claimed “n=3 trace LP infeasible at 36”. It was a bug (RHS put in a sum-rule row; e-basis coordinates wrongly clamped ≥0). After fixing and validating the linear system **exactly** on the 33-code (`witness_k3_33.json`: zero-eq residual 0, ΣX=10230, T≡3≡−33² mod7) and the 10-code, every n=3 relaxation is feasible at 36. Do not cite “D_pc(7,3)≤35”.

## 1. Exact definitions and tensor algebra [Proved]

- Count profile of size M at n: for each Galois orbit [ξ] of nonzero characters (classes mod ±, acting by ξ→2ξ; N_orb=(7ⁿ−1)/6), n(ξ)=(n_a)_{a∈Z₇}∈Z≥0⁷, Σn_a=M; z(ξ)=Σn_aζ^a, z(kξ)=σ_k z(ξ); N̂(0)=M², N̂(ξ)=|z(ξ)|²; a(d)=(7ⁿM)^{−1}Σ_ξ N̂(ξ)ζ^{−ξ·d}.
- D_pc(7,n) = max M over profiles with a(0)=1, a(d)=0 (d∈D={−1,0,1}ⁿ\{0}), 0≤a≤1; α≤D_pc≤θⁿ.
- **Product.** Given profiles at n (size M) and m (size N), at n+m set n_{(ξ,η)}:=n_ξ*n_η (additive convolution on Z₇; z_{(ξ,η)}=z_ξ z_η), n_{(ξ,0)}:=M·n_ξ, n_{(0,η)}:=N·n_η, n_{0}=MN. Then N̂=N̂_n·N̂_m, a_{n+m}(d,e)=a_n(d)a_m(e)∈[0,1], and a_{n+m}=0 on D_{n+m}: for (d,e)∈D_{n+m} either d∈D_n or (d=0 and e∈D_m). a(0)=1 and Galois covariance are preserved.
- **Consequence.** F_n·F_m⊆F_{n+m} for F_t={feasible sizes}; D_pc(n+m)≥D_pc(n)D_pc(m); Fekete gives L_pc:=lim D_pc(7,n)^{1/n}=sup_n D_pc(7,n)^{1/n}∈[Θ,θ]. D_pc(1)=3 (re-enumerated exactly), D_pc(2)=10 ⇒ √10≤L_pc; α(C₇⁵)=367 ⇒ L_pc≥367^{1/5}=3.2600.
- **Not submultiplicative.** D_pc(2)=10>9=D_pc(1)². D_pc therefore has the *wrong* monotonicity for an upper-bound amplifier: L_pc is an arithmetic “capacity” ≥Θ, not a Delsarte-type upper bound.
- **Trace.** Tr(2|z|²)=7Q−M², Q=Σn_a²: Tr(|z|²)=Σ_{r∈{1,2,4}}|σ_rz|² and Σ_{a≠b}n_an_b η_{a−b}=−(M²−Q)/2 (η_k=ζ^k+ζ^{2k}+ζ^{4k}, η_k+η_{−k}=−1). Verified on all 57 orbits of the 33-code (T≡3 mod 7; Q integer).
- **Sum rule.** Σ_orbits T=7ⁿM−M² (d=0 Fourier) ⇒ Σ_orbits Q=[7ⁿM+(N_orb−1)M²]/7 (n=2,M=10: ΣQ=170; n=3,M=36: ΣQ=12132).
- **Positivity.** 7∤M ⇒ z(ξ)≠0; μ(M)=min positive |z|² over count vectors; μ(36)=2.8910e−5, μ(35)=2.6875e−4. Algebraic norm gives only α₁≥1/M⁴ (and α₁≥4/T²); enumeration is much stronger.

## 2. The arithmetic relaxation ladder at n=3 (n=2 calibration)

All rows are necessary conditions for a count profile. LP0 = {zero equations a(d)=0 on D} + {sum rule ΣN̂=7ⁿM−M²} (validated exactly on the 33/10-codes).

| relaxation (extra over LP0 except first row) | n=2, M=11 | n=3, M=36 |
|---|---|---|
| Delsarte LP value θⁿ | feasible (11.0069) | feasible (36.52) |
| LP0 alone | feasible | feasible |
| + trace quantisation T∈7Z−M² | feasible | feasible |
| + N̂≥μ(M) (positivity) | **infeasible** (reproduces phase 1) | feasible |
| + triple∈conv(T_M) (3-D hull: 124/456 facets) | **infeasible** (phase 1) | feasible (36), infeasible (37) |
| + triple∈conv(T_M) + a(d)≥0, a(d)≤1 | (not rerun) | feasible at 34,35,36 |
| full count profile (triple∈T_M, 57 orbit vars) | **infeasible** ⇒ D_pc(7,2)=10 | **OPEN**, 33≤D_pc(7,3)≤36 |

Reading: at n=2 the *joint convex-hull* condition (conv(T₁₁), 124 facets) is the first thing that cuts; the scalar trace/norm/positivity inequalities are already enough with Q-integrality (phase 1), but at n=3 **every scalar inequality and the 456-facet convex hull leave 36 feasible**. The n=2 tooth is a joint-convex count-vector phenomenon and it vanishes from all convex relaxations at n=3. (`a(d)≥0,≤1` were also added to the conv(T) row: still feasible at 34,35,36; the LP0/trace rows omit them and remain valid upper-bound relaxations.)

## 3. Mechanism cards

### MC-1 — The phase-count capacity L_pc: a supermultiplicative arithmetic spectral-like point  [Proved + Conjecture]
**Claim.** L_pc:=lim_n D_pc(7,n)^{1/n}=sup_n D_pc(7,n)^{1/n} exists and Θ≤L_pc≤θ [Proved]. Mechanism target: **L_pc<θ** (sufficient: L_pc<θ ⇒ Θ<θ; converse FALSE), i.e. ∃ε>0 ∀n: no count profile has size >(θ−ε)ⁿ. Conjecture: L_pc=θ (the phase-count relaxation is asymptotically θ-tight).
**Old no-go broken.** “Integrality gives only finite-n data (F), never an S-amplifier” (proof-architect2 OQR ledger). The convolution product makes D_pc *supermultiplicative*, so finite-n values automatically amplify: L_pc is the amplifier. D_pc is a new non-multiplicative, supermultiplicative point in the asymptotic-spectrum family (distinct from D_int: same n=2 value 10, different feasible set: phases vs autocorrelation).
**Why a mechanism (not an invariant).** One all-n arithmetic inequality D_pc(n)≤(θ−ε)ⁿ closes Θ<θ via Θ≤L_pc; conversely L_pc=θ is the precise theorem “phase-count arithmetic is asymptotically blind”. Either outcome is decisive; the object carries its own amplification (Fekete).
**Nearest prior.** D_int supermultiplicative (Phase1); Delsarte LP multiplicativity; Vrana–Zuiddam asymptotic spectrum; D_pc (Phase 0).
**Path to Θ.** Any n-uniform upper bound on D_pc(n) (better: on L_pc) below θ.
**First decisive test.** (a) exact integer feasibility D_pc(7,3) via CP-SAT (57 orbit variables over T₃₆, 325,440 values; conv hull is already θ-tight); (b) compute the n=4 conv(T) hull/LP: is it ≤108 or θ-tight? (c) beat 367^{1/5} with a non-code count profile (new lower bound for L_pc).
**Kill criterion.** D_pc(n)=⌊θⁿ⌋ (or =α_n) at all computable n with no uniform inequality ⇒ L_pc=θ likely; a count profile achieving θ-rate kills the card.

### MC-2 — Trace–positivity arithmetic is θ-tight at n=3 [Numerical negative + Conjecture]
**Claim.** Every count profile obeys T_i=7Q_i−M² (Q_i∈Z ⇒ T_i≡−M² mod 7), N̂_i≥μ(M), and block1∈conv(T_M) (block1 determines the triple by X₂=σ₂X₁, X₄=σ₄X₁). The resulting arithmetic LP is infeasible at (n=2,M=11) but feasible at (n=3,M=36); the conv(T) LP has value 36=⌊θ³⌋. Hence the n=2 phase-count gap is a finite-size *lattice/hull* effect, not a trace/norm/positivity inequality, and no arithmetic inequality found here gives a sub-θ bound.
**Old no-go broken.** None (honest negative): it removes the hope that the phase-0/1 “arithmetic tooth” repeats automatically; the n=3 LP floor survives every relaxation except full count realisability.
**Mechanism reading.** The missing all-n object is a family of inequalities valid on the *asymptotic count-vector hull* conv(T_M). Its 3-D section has only 456 facets at M=36 but no simple uniform (M-dependent) description was found; a height/norm/trace inequality with uniform expression is still absent.
**Nearest prior.** Phase 1 e₁,e₂,e₃ integrality; phase 0 positivity quantisation; A26.2b; Delsarte floor.
**First test.** exact CP-SAT n=3 M=36; if feasible then D_pc(7,3)=36 (no n=3 tooth). If infeasible at 36 but feasible at 35: D_pc(7,3)=35. Also compute e₂,e₃-integrality cuts on the 36-face.
**Kill criterion.** Feasibility at 36 kills the “n=3 tooth”; infeasibility gives a new [Proved] D_pc(7,3)≤35 with a 57-variable CP-SAT certificate (first non-LP integer gap at n=3).

### MC-3 — Arithmetic θ-rank: a second Fekete dichotomy from the k-point count-vector hierarchy [Idea/Conjecture]
**Claim.** Define the k-point count-vector hierarchy D_pc^{(k)}(7,n): joint histograms n(ξ₁,…,ξ_k)∈Z^{7^k} (consistent marginals; k=1 is D_pc); α≤D_pc^{(k)}≤D_pc^{(k−1)}. Joint profiles multiply ⇒ D_pc^{(k)} is supermultiplicative ⇒ L_pc^{(k)}:=lim_n D_pc^{(k)}(7,n)^{1/n} exists. Define τ_arith(n):=min{k: D_pc^{(k)}(7,n)=α_n}. Then: if τ_arith(n)≤K on an infinite subsequence, Θ=L_pc^{(K)} (Fekete both sides) — an arithmetic analogue of AG-1. First data: τ_arith(2)=1 (D_pc(7,2)=10=α₂) while θ-rank τ(2)=3 and Las₂(C₇²)=10.0127>10: **one count-vector level does at n=2 what two Lasserre levels cannot**. Conjecture: D_pc^{(2)}(7,3)<D_pc(7,3) (a true 2-point cut); if the hierarchy stabilises at finite k, it gives a finite all-n limit problem.
**Old no-go broken.** “θ-rank (AG-1) is the only D-schema and is an SOS-degree object.” Count-vector arithmetic supplies a second D-schema whose level is a *number of character marginals*, not a polynomial degree; at n=2 it beats the SOS degree by two levels.
**Why a mechanism.** Any fixed k with D_pc^{(k)} θ-tight gives a finite limiting problem; any k with L_pc^{(k)}<θ gives Θ<θ. It also converts finite-n count-vector failures into θ-rank lower bounds.
**Nearest prior.** θ-rank/AG-1 (Step 23); ILas₂; D_int; k-point Terwilliger LP (blind at 3-point, real); phase 0 IDel₃ (integer 3-point *autocorrelation* counts, not k-character histograms).
**First test.** Build D_pc^{(2)} at n=2 (sanity: must equal 10) and n=3 (does it cut 36 to ≤35?); check whether the 2-point constraints are implied by the 1-point Delsarte data (if yes, hierarchy collapses and the card dies).
**Kill criterion.** D_pc^{(2)}(3)=D_pc(3) and no new cut at n=4 ⇒ the hierarchy is a reparametrisation of α; abandon.
**Adversarial note.** τ_arith(2)=1 is a single-n coincidence (α₂=10 is attained by one code); no evidence τ_arith grows slower than τ for large n; “beats Lasserre by 2 levels” is a tautology at one n.

### MC-4 (short) — R0 × positivity: a fusion that does not fire [Numerical negative]
**Claim.** R0 gives δ:=1−M/θⁿ=Q:=Σ_{k∉Z_n}L(k)p(k), p(k)=N̂(k)/(7ⁿM). Pointwise positivity |Ŝ(k)|²≥μ(M) (all k≠0) would give Q≥μ(M)(7ⁿ−(7/θ)ⁿ)/(7ⁿM)=μ(M)(1−θ^{−n})/M. At n=2,M=10 this is 2.2e−4 vs true δ=.0915; at n=3,M=36, 7.7e−7 vs δ=.0142. It is strictly weaker than the Liouville lower bound on |θⁿ−M| (~0.020^n in δ-units). **No contradiction; R0+positivity does not resurrect the ε-column.**
**Nearest prior.** Phase 1 rigidity-bound R0 retirement; A26.2b. **Kill criterion met**: bound far below truth at n=2,3.

## 4. Synthesis matrix (method × closure type × arithmetic composition)

| method family | closure it can give | arithmetic composition from this seat | status |
|---|---|---|---|
| bias / Bragg | R (rigidity) | bias-conditioned D_pc: |z(ℓ)|²≥δ²M² is a count-vector constraint; off-face bias .7115 vs θ-face max .5005 | untried at n=3 |
| θ-SDP / SOS | D via AG-1 | MC-3: arithmetic θ-rank τ_arith; count-vector cuts as non-SOS inequalities | [Idea] |
| DNN / copositive | D | conv(T_M) hulls are small 3-D polytopes (456 facets at M=36); dual = copositive-type certificates on count-vector cones | [Numerical] |
| entropy-gap / IT-GAP | S / R | pathwise entropy of n(ξ)/M; no inequality identified; only H(p_ξ)≤logM tautology | no overlap found |
| coupling constant | S | not linked (p*(s) is real, no count-vector analogue) | — |
| IDel / count-vector | S | MC-1: L_pc; D_pc hierarchy; D_int (same n=2 value, different set) | live (this memo) |
| θ-rank | D | MC-3 | [Idea] |
| homology / Hodge | no bound | none | dead |
| representation theory | test reduction | D₇≀S₃ orbits on 57 Galois orbits: 7 classes (sizes 3,6,12,4,12,12,8); equal-conjugate triples exist (36 at M=36) so a W-invariant ansatz is not empty a priori | used for reduction only |
| number theory | S | MC-2: trace residue, positivity μ(M), e₂,e₃, height; θ-tight at n=3 | negative at n=3 |
| physics analogs | — | none | — |

**Untried compositions (ranked).** (1) bias × count-vector: add |z(ℓ)|/M≥δ to D_pc at n=3 (the bias seat's n=3 33-code search suggests bias data exists); (2) θ-rank × arithmetic (MC-3); (3) arithmetic × rigidity: R0-weighted N̂ with trace-residue constraints; (4) arithmetic × entropy: lower bound |z| via entropy of n(ξ)/M (unspecified).

## 5. If I could make one bet…

I bet **L_pc=θ** (p≈.75): the n=2 phase-count tooth is a finite-size lattice effect — every scalar arithmetic inequality and the full 456-facet conv hull are θ-tight at n=3, and nothing in the trace/norm/positivity arithmetic suggests exponential power. If arithmetic ever closes Θ, it will not be via a scalar inequality: it will be a *uniform* inequality family on the asymptotic count-vector hull, or the arithmetic θ-rank dichotomy of MC-3. The most informative next computation is exact D_pc(7,3): if it is 36, the arithmetic column loses its only proved gap beyond Delsarte; if it is ≤35, the 57-variable CP-SAT certificate is the first non-LP integer gap at n=3 and deserves a lift.

## 6. Honest dead ends / corrections

- **Own bugs (fixed).** (i) RHS mis-index (`beq[len(Ds)*3+0]`) + clamping e-basis coordinates to ≥0 produced a false “n=3 trace LP infeasible at 36”. (ii) a second scratch script wrote a(d)≥0 with the wrong sign (a≤0) and reported a false “conv(T)+a infeasible at 34–36”. After fixing: linear system validated exactly on 33-code and 10-code; a(d) formula validated to 1e−16; the correct a-constrained conv(T) LP is feasible at 34,35,36. No “D_pc(7,3)≤35” claim survives.
- **D_pc not submultiplicative** ⇒ no Delsarte-type amplification; only supermultiplicative L_pc.
- **Trace-residue/positivity/conv(T) all θ-tight at n=3** ⇒ no sub-θ bound from these.
- **R0 × positivity** gives bounds 2–3 orders below truth ⇒ no ε-column resurrection.
- **Height/norm product** (∏N̂=totally positive integer; α₁α₂α₃≥1; α₁≥4/T²) too weak; no uniform height inequality found.
- **Symmetry**: D₇≀S₃-symmetric profiles are a restricted ansatz (W-invariant); cannot be imposed WLOG because count-profile feasibility is non-convex.

## 7. Fusion / adversarial-attack note (peer memos read: bias-mechanism, rigidity-mechanism, proof-architect3, red-team3)

**Agreements / gaps filled.**
- proof-architect3 A4 flags “D_pc supermultiplicativity needs the all-n D_pc definition (not written): [Idea]”. §1 supplies it: the convolution tensor product of count profiles is the all-n object, and D_pc supermultiplicativity is now proved. This also adds a second arithmetic S-schema (D_int, D_pc) and a second Fekete limit (L_pc) to their closure ledger.
- red-team3 E5: the phase-1 conv(T) Farkas dual has residual .0142 ⇒ the n=2 value is “CP-SAT-exact + numerical LP dual”, not a rational certificate. Adopted: quote it as [computer-assisted]; our n=3 system is validated exactly on the 33-code; the conv(T)+a LP is a relaxation only, not a certificate.
- bias-mechanism B4 negative (integer level-count [15,8,1,0,0,1,8] at the blind orbit (2,2,3) gives .74336≈face .74351) tests only the top-character marginal. The full Galois triple ∈ T_M is the sharper count-vector object; the θ-face point there has fractional level marginal (14.72,8.48,…), i.e. it is not count-vector realisable at all. A bias-conditioned D_pc at n=3 is the untried test (D_pc(7,3) is unknown, so open).
- rigidity-mechanism R-3 (Galois-conjugate bias floor) is the Galois-norm special case of count-vector arithmetic (∏_conj |Ŝ|²=|Norm|²∈Z≥1). Our pointwise positivity is stronger (M=36: μ(36)=2.89e−5 vs norm floor 1/M⁴≈6e−7); replace R-3's ≥1 by the exact floor μ(M) or the exact triple set T_M. Still exponentially weak.
- proof-architect3 “bias × arithmetic*” (untried): add |z(ℓ)|²≥δ²M² to the n=3 conv(T)+a LP. Caution: a valid 33-code has bias .7077 and is feasible, so such a cut can only move D_pc(7,3) from 36 down, never below 33. If bias-conditioned conv(T) is infeasible at 36 for δ=.7077 it would prove D_pc(7,3)≤35 — cheap untried test.
- proof-architect3's two-obligation lemma with σ = count-vector statistics: no BU/BD pair exists; D_pc supplies only the base S-object. red-team3 U3 (no mechanism produces τ data) — MC-3 proposes τ_arith, it is not a result.

**Hostile audit of this memo (red-team3 + self).**
- Adopted red-team3's correction: only L_pc<θ ⇒ Θ<θ; remove “⇔” (done). “L_pc=θ likely” is a heuristic.
- Supermultiplicativity gives the amplifier but no upper bound: L_pc is a sup of the same nth roots; an all-n inequality is still required. Plainly restated in MC-1.
- MC-1's “spectral-like point”: it is NOT a spectral point (not multiplicative); only a supermultiplicative Fekete limit. Vrana–Zuiddam does not apply.
- “n=3 all relaxations θ-tight” covers only the relaxations tested (LP0, trace-quant, positivity, conv(T), conv(T)+a). The integer 57-orbit problem is open; D_pc(7,3) still ∈{33,34,35,36}.
- τ_arith(2)=1 is one finite-n coincidence (α₂=10 is one code); no evidence τ_arith<τ at large n.
- The supermultiplicativity proof is analytic (symmetry-checked on the 33/10-codes, not machine-checked); a symbolic check of the product a(d)=a_n(d)a_m(e) on 10×10 would close it.

**Untried fusions ranked.** (1) bias-conditioned D_pc at n=3 (cheap); (2) θ-rank × arithmetic τ_arith (MC-3); (3) count-vector × entropy: use the exact distribution of |z(ξ)|²/max — no inequality yet; (4) replace R-3's norm floor with exact T_M (weak).

## 8. Files (all in this seat dir; CPU only; no commits)

- `arith_common.py` — e-basis multiplication, 57 Galois orbits, D reps, linear system; `validate_33.py`, `validate_10.py` — exact validation on the 33/10-codes.
- `enum_triples.cpp` — C++ triple enumeration (|T_M|); `q_lp_general.py` — trace-quantised LP (n=1,2,3); `n3_posit_test.py`, `n3_ablation.py` — positivity/ablation; `n3_convT_lp.py`, `n3_convT_solution_check.py`, `hull_facets_inspect.py`, `equal_triple_check.py` — 3-D hull LP and facets (456 at M=36; feasible 36, infeasible 37).
- `n3_trace_milp.py`, `n3_trace_milp_q.py` — superseded buggy versions (kept for audit trail; do not cite their infeasible outputs).
- `inspect_worbits.py` — 7 W-orbits on 57 Galois orbits (sizes 3,6,12,4,12,12,8); `n1_exact.py` — D_pc(7,1)=3 re-enumeration.

*No commits; wrote only under `research/07_mechanism_campaigns/operation_c7_crash/phase2/arithmetic-mechanism/`. CPU only.*