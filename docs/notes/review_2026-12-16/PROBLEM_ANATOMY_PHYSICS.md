# Step 22 — Problem anatomy: physics and the sciences of Θ(C₇)

**Seat** `physics-anatomy` · 2026-12-16 · anchor `3276242` (wick) · deliverable for the Step 22 grand blackboard.
**Scope:** read-only first-principles anatomy; no repo source touched, no commits. Tags: **[Proved]** = on record or immediate; **[Numerical]** = re-derived or recorded number; **[Idea]** = untested hypothesis. All “prior” references are to the wick record (archive_search).

## 0. One-screen answer

- **What the number is.** Θ(C₇) is simultaneously the zero-error capacity of the 7-symbol channel whose confusability graph is C₇, the **ground-state entropy density** of a hard-core lattice gas on the strong powers C₇^{⊠n}, and the **asymptotic density of a unit-cube L∞ packing on the flat torus (ℝ/3.5ℤ)^n**.
- **The corridor.** `3.258840066218353 [Lean] ≤ 3.2588407547461085 [audited d=700 C23] ≤ Θ(C₇) ≤ ϑ(C₇)=3.3176672073940954`. The gap is an **entropy density**: δ = ln(ϑ/Θ) ∈ [0, 0.01789035] nats/coord; density per site 0.4655487 vs 0.4739525 (0.8% relative). It is not a constant-factor loss.
- **Physics has been tried, and the tried physics is closed.** Bethe/cavity (→(7/3)ⁿ), TRW/DJPR (→3.5), 1-body Guerra (sign obstruction), cluster expansions (Lee–Yang zeros at e^{−O(n)}), log-Gaussian fields (≤2.83), contour/nucleation, OGP (2-OGP is *absent*: ground states are liquid), and all constant-degree SDP/quantum-sound relaxations (→≥ϑ) are sealed above the corridor (§3).
- **Three root failures, in physics words: locality, linearity, analyticity/periodicity.** (i) One observer cannot see the odd cycle: its radius-2 local graph embeds in bipartite C₆ (Barrier B11). (ii) Every conic/LP relaxation is blind: random-set ghost G0 and the strength-blind Q-Ψ Delsarte LP prove that flat, two-point/linear data cannot see exact zero conflict or marginal realizability. (iii) The dilute gas is separated by a first-order freezing transition (s_c≈0.59–0.61) and no finite unit cell can hit ϑ (NonPerron). What must break: **integrality, globality, nonlinearity, aperiodicity**.
- **Seven fresh hypotheses are ranked in §4** (all [Idea]): H1 two-replica 1RSB with a *type-overlap* kernel + annealed–quenched bridge; H2 twisted/‘orbifold’ thermodynamics of the C₁₄→C₇ double cover; H3 real-space RG / block decimation; H4 nonlinear entropy-power inequality at s₀∈(u₁,0.60); H5 6-body (level-3) pseudo-calibration; H6 growing-degree adaptive Positivstellensatz / Alon–Tarsi; H7 unsynchronized all-axis 7-loop holonomy. H1–H3 are physics-native and new to the record; H4–H7 restate the record’s own six unsealed doors.

## 1. Exact object, five equivalent formulations, precise dictionary

### 1.1 Definition

C₇ is the cycle on ℤ₇: x~y ⟺ x−y∈{±1}; d_{C₇}(a,b)=min(|a−b|, 7−|a−b|) is the 1-D cyclic (Lee) distance. The **strong product** C₇^{⊠n} has vertex set ℤ₇ⁿ and x~y ⟺ max_i d_{C₇}(x_i,y_i) ≤ 1 (x≠y). Set

$$\alpha_n:=\alpha(C_7^{\boxtimes n}),\qquad \Theta(C_7):=\lim_{n\to\infty}\alpha_n^{1/n}\ \ (\text{Fekete}),\qquad \vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}=3.3176672073940954 .$$

Then α_n ≤ ϑⁿ (Lovász 1979), Θ ≤ ϑ. Exact small values: α₁=3, α₂=10, α₃=33. Lower records: α₄≥108, α₅≥367, α₆≥1109, α₇≥3686, α₈≥12143, α₁₀≥134753, α₂₀≥18,184,849,857 (Lean sandwiches for n=4,5: ≤114, ≤399).

### 1.2 The same object in eight languages (precise dictionary)

| language | the object | the quantity | dictionary constants |
|---|---|---|---|
| graph | C₇^{⊠n}: x~y iff max_i d_{C₇}(x_i,y_i)≤1 | α_n; Θ=lim α_n^{1/n} | α₁..₅=3,10,33,108,367; ϑ=3.3176672 |
| discrete packing | box B={0,±1}ⁿ, |B|=3ⁿ; S⊂ℤ₇ⁿ with (S−S)∩B={0} (B-free) | max |S|=α_n | |V|=7ⁿ, degree 3ⁿ−1 |
| continuous torus | points in (ℝ/3.5ℤ)ⁿ at torus-L∞ distance ≥1 ⇔ disjoint open unit cubes, x↦x/2 | packing number = α_n (Lean-certified) | volume ceiling 3.5ⁿ |
| coding | 7-ary **Chebyshev** code, min distance 2, forbidden-difference box B | A(n,2,7)=α_n | LP/Delsarte ceiling ϑⁿ; volume 3.5ⁿ |
| zero-error IT | channel on ℤ₇: symbol i confusable with i±1; block code = independent set | Θ; capacity log₂Θ=1.730169 bit/use | Shannon 1956, Lovász 1979; Θ(C₅)=√5 |
| spectrum / SDP | ϑ(C₇)=7cos(π/7)/(1+cos(π/7)), multiplicative in ⊠ | SDP/orthonormal-rep bound; dual PSD matrix | spec A(C₇)={2cos(2πk/7)}; spec A(C₇^{⊠n})={∏_i(1+2cos(2πk_i/7))−1} |
| stat. mechanics | hard-core gas on C₇^{⊠n}, H=Σ_edges n_u n_v, activity λ=e^β | I_n(λ)=Σ_k i_{n,k}λ^k, p(λ)=lim (1/n)ln I_n; Θ=lim_{λ→∞}e^{p(λ)}/λ | I₁=29, I₂=1,796,859, I₃=2.544…×10²¹; i_{n,α}=7,980,16,672,544 |
| combinatorics | B-sum-free set in ℤ₇ⁿ; independent set of Cay(G,B∖{0}) | α_n | fractional chromatic 7/3, fractional clique cover 3.5 |

**Dictionary warnings (each is a known trap).**

- **Chebyshev, not Lee.** The metric is the *product* of 1-D cycle metrics: d∞(x,y)=max_i d_{C₇}(x_i,y_i). It is not the additive Lee (ℓ₁) metric: the Lee ball is 1+2n and its packing number is a different (Cartesian-power) graph. “Lee” enters only through the 1-D cycle.
- **The forbidden set is the box B, not a Lee sphere.** Independence ⟺ (S−S)∩B={0}. The matching geometric object is a packing of *half-open* unit cubes on the side-3.5 torus; a closed-ball volume argument gives only the Haemers/fractional-clique-cover ceiling 3.5ⁿ, not ϑⁿ. Continuous torus: α_n equals the max number of points in (ℝ/3.5ℤ)ⁿ with pairwise torus-L∞ distance ≥1; the x↦x/2 scaling turns ℤ₇ⁿ into the half-integer grid and the condition into “≥1”. Arbitrary measurable packings round w.l.o.g. to grid points (Lean, ContinuousTorusAndCatalytic).
- **Zero-error channel.** Confusability graph C₇, i.e. one-shot confusable pairs are exactly the edges. An n-letter zero-error code is an independent set of C₇^{⊠n}; Θ is Shannon’s capacity (Euler number), log₂Θ the capacity in bits/use. Feedback does not help (Shannon).
- **Lovász relaxation is the ±3 Fourier face.** u₁=(2cos(π/7))⁻¹=0.55495813; the theta minimiser set is M_n={p∈Δ(ℤ₇ⁿ): p̂(ξ)=0 for all ξ in the active band {0,±1,±2}ⁿ∖0}, i.e. Fourier support inside the ±3 shell. In this language the SDP optimum is a coherent “spin-density wave” at momentum 3; real codes have only exponentially small weight there (§2.2).
- **Spectrum alone is not enough.** For n=1 the Hoffman bound equals ϑ; for n=2 it is 49·3.4058/(8+3.4058)=14.63 > ϑ²=11.007 (λ_min=−3.4058). The strong-product spectrum is explicit, but only ϑ's multiplicativity turns it into the sharp bound.
- **The LP/SDP ladder:** χ_f(C₇)=7/3 < Θ ≤ ϑ=3.3176672 < χ̄_f(C₇)=H_f(C₇)=3.5; also ϑ(C₇)ϑ(C₇̄)=7 and Θ(C₇)Θ(C₇̄)≤7. Every known spectral point f∈Δ(𝒢) has f(C₇)≥ϑ (Step 20/21).

### 1.3 Hard-core thermodynamics dictionary

I_n(λ)=Σ_k i_{n,k}λ^k = independence polynomial; α_n=deg I_n. Pressure p(λ)=lim_n (1/n) ln I_n(λ); microcanonical entropy s(ρ)=lim (1/n) ln #{independent S: |S|≈e^{ρn}}, Legendre transform p(β)=sup_ρ[s(ρ)+βρ]. Then **ln Θ = max_ρ s(ρ)** (ground-state entropy density) and Θ ≤ e^{p(λ)}/λ for every λ (annealed/first-moment bound). Order parameters: density ρ=|S|/7ⁿ (corridor [0.4655487,0.4739525]), overlap q=|S∩S′|/|S|, chirality c=|S∩(−S)|/|S|, Fourier amplitude on the ±3 shell, and the coupling-constant susceptibility Λ_n(s) (§2.1). Exact polynomials: I₁=1+7λ+14λ²+7λ³; I₂=[1,49,980,10388,63553,229908,486668,576856,346381,81095,980] (recomputed here by a 29-state row transfer, sum 1,796,859; matches record); I₃ has 33 coefficients, 16,672,544 maximum sets and 33 real negative Lee–Yang roots spanning [−4632.7,−0.02121].

## 2. Physics reading: phase transition, order parameters, symmetry, duality

### 2.1 Phase diagram: a zero-temperature freezing transition, not a fixed-λ one

Take the coupling-constant family W_s=I+sA(C₇), m_n(s)=min_{p∈Δ}pᵀW_s^{⊗n}p, so 1/m_n(1)=α_n, 1/m_n(u₁)=ϑⁿ with u₁=0.55495813. **[Proved, Stage 30 Thm R30-1]** (1/n)ln α_n = ln ϑ − ∫_{u₁}^{1} Λ_n(s) ds/s, where Λ_n(s)=E[d_H(X,Y)/n] is the mean normalized Hamming conflict of the Gibbs pair at coupling s. Λ_n is the order parameter. Fact: a sharp **first-order freezing transition at s_c(d)≈0.59–0.61 for all d≥5** (Λ plunges, latent heat released; for d=8: Λ: 0.1644→0.0676 between s=.595 and .620), and the Clausius–Clapeyron ceiling says 100% of the asymptotic gap lives in [u₁,0.61]: any independent set of rate ≥3.2588407 caps ∫Λ ds/s ≤ 0.01789008. So “where the gap lives” is known; what is missing is a uniform lower bound on Λ or nondegenerate susceptibility χ_n.

Fugacity picture. At fixed λ=O(1) the gas is a **dilute paramagnet**: E|S|/7ⁿ = 0.276, 0.135, 0.062 at λ=1 for n=1,2,3, tending to 0 (the graph has degree 3ⁿ−1). The interesting limit is the exponential-activity path λ=e^{βn}: at β→0 dilute; for μ=β>0 the Gibbs measure crosses the Lee–Yang zeros and freezes. The transition is first order in the activity and becomes a zero-temperature transition in the coupling s. This is why expansion around λ=0 (Mayer/cluster) cannot reach the answer (§3).

Heat capacity / susceptibility: χ₁=0.059906, χ₂=1.862564; Λ_n(u₁⁺) is positive for d=2 (certified 0.1391≤Λ₂≤0.1940) and d=1 jumps at s₁*=0.6180 (golden ratio). The three-term defect decomposition (D_incoh,D_subext,D_phase), the off-diagonal edge fraction, the Gibbs entropy gap Δ_H = (1/n)(H(p)−ln(1/m)) and the exact identity H(Y|X)=n(Δ_H−Λ_n ln s) are the other thermodynamic diagnostics (Stage 30).

### 2.2 Order parameters — what the exact data actually say

- **Density ρ** ∈ [0.4655487, 0.4739525] (corridor/7); the trivial 1-D gap is 0.10065 at n=1, 0.047969 at n=2, 0.033759 at n=3; there is no clean 1/n law in the lower-bound sequence (n·δ_n = 0.101, 0.096, 0.101, 0.115, 0.091 for n=1..5) because finite best-known codes are not optimal.
- **Overlap q.** We enumerated all 980 exact optimal 10-codes of C₇² **[Numerical]**: all have 49-element translation orbits (20 orbits); for distinct pairs the intersection |S∩S′| is 0..9 with histogram `0:85946, 1:115052, 2:132006, 3:76440, 4:31262, 5:14896, 6:10388, 7:7056, 8:4508, 9:2156` (mean overlap ratio 0.203). It fills its whole range: no overlap gap, no two-cluster phase. Consistently, exact CP-SAT gives V_FP(k)=α for all k (C₇² all k; C₇³ all k≥14), i.e. optima are 1-vertex-deformable “liquid”. **The ground state is a liquid, not a glass.**
- **Chirality c=|S∩(−S)|/|S|** (charge conjugation / reflection ±). For n=2 optima: 384/980 have c=0, 4 are negation-invariant; at d=7 “spontaneous Z₂ breaking” is visible (3,426 strictly chiral codes on C₇⁷/ℤ₇, 492 orbits, vs 2,999 under D₇×ℤ₂). The phase diagram therefore has a chiral glass/liquid phase: a discrete symmetry breaking, not a spin-glass order.
- **Fourier/Bragg order.** The theta-minimising laws have Fourier support inside {0,±3}ⁿ (all nonzero modes in the ±3 shell); exact optima do not: low-weight Fourier mass collapses with d (wt1: 4.90e−2→1.37e−4; wt2: 0.747→2.24e−3 for d=2..5; Step 21 P3). Optima look like growing-strength orthogonal arrays; the “Lovász liquid” is the unphysical endpoint of this flow.
- **Ground-state degeneracy.** i_α = 7, 980, 16,672,544 for n=1,2,3 (=1, 20, 48,608 translation orbits) — an extensive residual entropy; the optimum is not a unique crystal. `α_n/ϑⁿ = 0.904, 0.909, 0.904, 0.891, 0.913` for n=1..5 — a few-percent ratio, i.e. the corridor is a *subexponential* question: it asks whether this ratio decays exponentially or not.

### 2.3 Symmetry

Aut(C₇^{⊠n}) ⊇ D₇≀S_n (coordinate permutations + independent dihedral actions on sites), acting transitively on ℤ₇ⁿ; translations ℤ₇ⁿ and the negation x↦−x (“charge conjugation”) are the two used order parameters. The symmetric phase is the Lovász liquid (uniform/shell-supported pseudo-distribution). The symmetry-breaking pattern: translation is broken by every code; at d=7 the Z₂ is spontaneously broken (chiral codes with c=0); the ground-state manifold is connected (liquid). This is the symmetry content of the 0.8% gap.

### 2.4 Duality

**Primal–dual.** Primal: packing S ⊂ ℤ₇ⁿ / unit-cube packing / independent set. Dual: the theta SDP (a PSD matrix certificate; also an orthonormal representation = a projective/“quantum” packing), with the LP dual = fractional clique cover 3.5. The hierarchy α ≤ Θ ≤ ϑ ≤ 3.5 measures the dual gap; the θ dual is the exact complement-tight value (ϑ(C₇)ϑ(C₇̄)=7).

**Complement (W32.3).** Θ(C₇)Θ(C₇̄)≤7; equality only at Θ=ϑ. For any multiplicative Φ∈Δ(𝒢), Φ(C₇)<ϑ forces a *strict complement surplus*: Φ(C₇̄)∈(7/ϑ, min(Φ(C₅),7/3)] ⊂ (2.1099163, 2.2360680], Φ(C₇)Φ(C₇̄)>7; if Φ(C₅)=√5 (G1-tight) also the triple crossing Φ(K̄_{7/3})>θ(C₇̄), Φ(K̄_{5/2})=√5, Φ(K̄_3)=3, Φ(K̄_{7/2})<ϑ. Physical reading: no complement-symmetric (self-dual) free energy can improve; a stricter bound must be a **frustrated, charge-asymmetric** thermodynamic potential. (This is the only exact duality on the record; no Kramers–Wannier partner is known — cf. H2.)

**Annealed–quenched.** Stage 28 Thm 3A.1(b) gives an exact *annealed Gaussian spin-glass* representation: with K_± built from the ±3 Fourier sign of L_α^{⊗n}, Θ is the β→∞ annealed free energy E_g[exp Ψ_β(g)] of a convex box optimisation; the quenched order parameter is the overlap of two replicas. The replica-sign obstruction (m∈(0,1) vs m=1) is precisely the annealed-vs-quenched gap. This is the most literal “spin-glass” duality of the problem (H1).

## 3. Why the standard approaches stall — re-expressed physically

| approach (record name) | what it assumes physically | why it collapses: the assumption that breaks |
|---|---|---|
| θ, Lasserre 1–2, NPA, Schrijver, 𝒦₁/𝒦₂, all fixed-degree SDP/SOS | finite-order moment closure: a 2-point (Gaussian) / few-body effective Hamiltonian determines the free energy; a single qutrit achieves ϑ | The relaxation is *quantum-sound* (vector-valued packings) and stays ≥ϑ for every n; G27 level-2 is Haemers-blind (Las₂(G₂₇)≥7.089>7). Needs n-global, non-convex correlations: **linearity** fails. |
| rank, submodular valuations, slice/partition rank, tensor cuts, projective rank | an area-law / cut entropy: submodularity (“no long-range entanglement”) | every such functional is ≥H_f=3.5 (Haemers/fractional clique cover), above ϑ; slice rank, all-s partition rank, tracial vN, ℓ_p, oblique idempotents sealed. **Submodularity** fails. |
| fixed-k marginals, observer/Fourier, entropic, single-marginal, local lifts | the local weak limit: a random vertex’s radius-2 ball P₅ⁿ is isomorphic to a ball of bipartite C₆^{⊠n}, whose capacity is 3 — local physics literally **cannot distinguish C₇ from C₆** (Barrier B11) | every one-observer statistic is C₆-realizable. Also p_F=(2ϑ/7)ⁿ=0.9479ⁿ→0 (“dilution”). A mechanism must engage the **2-step ±3 wrap-around globally**; otherwise it is **local-blind**. |
| Fourier magnitude, phase retrieval, inverse theorems, Galois/2-adic | phase-blind spectral data; |·̂| only | killed by keyed-flat C₅⁴ examples (Lemma A36-1); phases/±3 coherence are exactly what is lost. |
| Bethe / cavity / Kikuchi / TRW / DJPR / 1-body Guerra | local tree: neighborhood is 3ⁿ-regular; overlooks the 2ⁿ-clique tiling of the 3ⁿ box | Bethe underestimates exponentially by (q/3Θ)ⁿ ((7/3)ⁿ=2.333ⁿ); TRW→q/2=3.5; DJPR→(2q/3)ⁿ; 1-body Guerra needs K₋≼K̃ (trivial). Stage 38 D7-1/2 sealed. **Tree-locality** fails. |
| Mayer / cluster expansion, low-fugacity, Pirogov–Sinai contours | analytic continuation from the dilute phase λ=0 to λ→∞ | Lee–Yang zeros pinch the real axis at |λ|~e^{−O(n)} (n=3: 33 real negative roots in [−4632.7,−0.0212]); the transition is first order. **Analyticity** fails, and no periodic ground state is exact (NonPerron). |
| Guerra–Toninelli, Franz–Leone, BGT, Madiman–Tetali interpolation | a smooth t∈[0,1] path with a definite derivative sign | Guerra: m∈(0,1) bounds only the quenched value, m≥1 needs K₋≼K̃; Franz–Leone: log(1−xy) has *positive* curvature (Δ_FL=Σ(μᵤᵏ−μᵥᵏ)²/2k≥0) → gives lower bounds; cavity failure on odd cycles. **Definite sign** fails. |
| OGP / algorithmic glassiness, jamming, local search | the obstruction is a free-energy barrier or a frozen cluster | 2-OGP is **absent** (exact optima are liquid: V_FP(k)=α all k, overlaps fill 0..9); the barrier story is dead. The obstruction is entropy, not dynamics. |
| Gaussian / log-Gaussian fields, correlated random packings | smooth random field statistics | Borell caps all correlated Gaussian/Log-Gaussian fields at 2.434/2.832 (Stage 18). |
| all soft / flat / conflict-tolerant functionals | a positive-conflict small-δ stability statement | **Ghost G0**: a random set of density η(ϑ/7)ⁿ is perfectly flat with weighted conflict degree ≈η; φ(δ)=0 for every δ>0, φ(0)=ln(Θ/ϑ). Everything but *exact* zero conflict is blind: **integrality** fails. |
| Q-Ψ Delsarte type-LP (symmetrised, OA strength ≤τd) | linear two-point necessary conditions; growing OA strength can pay for marginal realizability | strength-blind for d≤12: all feasible cells = ϑᵈ to 3e−13; T_max(d)=0,1,1,2,3,3,4,4,5,6,6,7; the literal primal-OA LP is refuted and the correct projection has the same row space. **Linear marginal realizability** fails. |
| finite-state / periodic / monoid / bounded-state transfer | a finite unit cell (crystal) attains the optimum | ϑ is not a Perron number (third root −11.59), so no finite nonnegative transfer matrix attains ϑ; all finite monoids cap ≤3.2593 (baseR5/H₆), fixed-window Meyer sets <ϑ. **Periodicity** fails: an aperiodic/growing-state object is required. |

**The common assumption.** Every sealed mechanism is (i) a functional of finitely many local marginals, (ii) in a linear/conic cone, (iii) a tree or periodic ansatz. A winning mechanism must break all four words: **integrality** (fail on G0), **globality** (see ±3 wrap), **nonlinearity** (outside conic/SOS), **aperiodicity** (growing state). W32.3 adds: it must be complement-asymmetric or fail to be multiplicative.

## 4. Ranked fresh mechanism hypotheses (all [Idea]; nearest prior + first concrete test)

Ranking = upside × gate-compatibility × cheapness of the first test. H1–H3 are physics-native and new to the record; H4–H7 are the record’s own unsealed doors, restated physically. (Step 21’s Face-I candidates S1 weighted pentagon, S2 tracial n=4, S3 mixed Lovász–Motzkin, and Q-Ψ follow-ups B1–B3 are already queued and not repeated.)

### H1 — Two-replica 1RSB with a *type-overlap* kernel + annealed–quenched bridge  [Idea]

**Claim.** The exact annealed Gaussian spin-glass representation (Stage 28 Thm 3A.1b) plus a genuine **two-replica** overlap field indexed by the cyclic-distance type q=(q₀,q₁,q₂,q₃) (not scalar Hamming overlap) breaks the one-body Guerra sign obstruction; if the annealed–quenched gap is o(n) (the open half of 3A-GT(i)), the m∈(0,1) 1RSB bound becomes a valid upper bound on Θ.

**Nearest prior.** Stage 28 Thm 3A.1 (replica-sign obstruction: m∈(0,1) bounds only quenched), 3A.2 (Franz–Leone sign), 3A.3 (noise path); Stage 38 D7-1/2 (Bethe/TRW/DJPR/1-body Guerra sealed); Stage 33-B Franz–Parisi potential; Stage 41 §3.2 #6 explicitly leaves genuine 2-body 1RSB unsealed. The one-body proof differentiates a field linear in a single replica; a two-replica kernel is not of that form.

**First test (n=2, cheap).** (i) The 980 optimal C₇² 10-codes are *liquid*: pair intersections fill 0..9 (histogram above), mean q=0.203, 20 translation orbits — a naive two-cluster 1RSB ansatz is already dead, so only a full-RSB/liquid interpolation survives. (ii) Build the type-overlap kernel K(q,q′) from these pairs (q = cyclic-distance histogram), test PSD (the Guerra sign). (iii) Estimate the annealed–quenched gap at n=2: sample the 49-dim Gaussian with covariance K₋(α) (from the ±3 sign split), β≫1, and compare (1/n)log[(2/β)log E_g e^{Ψ_β}] with (2/βn)E_g[Ψ_β]. If the gap is Θ(n), kill; if o(n), the 1RSB bound is live. C5 gate: the same code must return exactly √5.

### H2 — Twisted (orbifold) thermodynamics on the C₁₄ → C₇ double cover  [Idea]

**Claim.** The odd cycle is a Z₂ topological twist: C₇=C₁₄/⟨τ⟩, τ(x)=x+7; π:C₁₄^{⊠n}→C₇^{⊠n} is a 2-fold graph cover and α_n(C₇)=max{|S|: S independent in C₁₄^{⊠n}, τS=S}. The bipartite cover has Θ(C₁₄)=7 exactly. A *twist free energy* (defect-sector thermodynamics) or a Kramers–Wannier-type relation could bound the invariant sector and hence Θ(C₇).

**Nearest prior.** Barrier B11 (one-observer ball is C₆-like; local data cannot see the odd cycle); bipartite C₆/C₁₄ controls; Θ(C₇⊠C₇̄)=7. Archive search for “C₁₄ double cover”, “orbifold”, “Kramers–Wannier” gives no Θ-attempt (the orbifold hits are unrelated d=6 quotients).

**First test (partly done).** n=1: I(C₇,1)=29, I(C₁₄,1)=843 ⇒ R₁=29²/843=0.9976. **[Numerical, computed here]** I(C₁₄^{⊠2},1)=1.2038380931×10²⁵ (843-state eigentrace; method validated on the q=7 control: 1,796,859) ⇒ R₂=I₂(C₇)²/I(C₁₄^{⊠2})=2.68×10⁻¹³, i.e. (1/n)ln R_n=−14.47 at n=2, whereas its limit is 2lnΘ−ln7=+0.4176. So the naive “twist ratio” is not a smooth exponential (the cover’s entropy is enormous); a twist-gap inequality of the form I(C₇)²≤CⁿI(C₁₄) would force Θ≤√7 and must fail. What survives is structural: a twisted/anti-invariant SDP (spectral, not counting) on the cover — still untested.

### H3 — Real-space RG / block decimation on the 7-state boundary  [Idea]

**Claim.** Treat n as time: the strong power is a transfer operator on boundary states. Group k coordinates (k=2: 49 states), decimate one coordinate to get an effective 7×7 boundary kernel; iterating gives an RG map on the 3-parameter family of symmetric one-body kernels (weights on 0,±1,±2,±3). A nontrivial fixed point / its eigenvalue would be the critical theory and the capacity. RG is the systematic way to generate the higher-body interactions that the pure mean-field W_s family misses.

**Nearest prior.** Stage 30 coupling-constant family W_s and its no-GL₃-matrix obstruction; no actual RG calculation was found in the archive (hits are aspirational only). **Assumption broken:** a single one-body kernel is a sufficient variational family.

**First test.** Write the k=2 block kernel W^{⊗2} (49×49) for a four-parameter symmetric one-body W; define the exact conditional-mean decimation map (sum over one coordinate against the one-body marginal, or Fourier shell); iterate from W_s (s=1 hard core, s=u₁ theta); check whether the map generates nonzero ±2/±3 couplings and whether the RG eigenvalue predicts the observed 0.01789 gap; C5 vs C7 must differ. Kill if the map is trivial (stays in the original family).

### H4 — Nonlinear entropy-power (SDPI) inequality on the full-support W_{s₀} kernel  [Idea; record door]

**Claim.** By Thm R30-1, Θ<ϑ ⟺ ∃s₀∈(u₁,0.60): Θ_COP(s₀)<ϑ. A genuinely **nonlinear, non-conic, tensorizing** functional inequality (entropy-power / Reverse Brascamp–Lieb, 2026 EPnI import) on p∈Δ(ℤ₇ⁿ) for the full-support kernel W_{s₀} can beat the conic walls that snap back to ϑ (𝒦₁, 𝒦₂, perfect-support, MDS time-sharing).

**Nearest prior.** Stage 30 Thm R30-1 + three-term defect decomposition 2u₁−Q_j=D_incoh+D_subext+D_phase; Stage 32–33 conic seals; Stage 38 Door 5 (100% unexecuted). **First test:** evaluate a candidate entropy-power inequality on the exact d=2 optimiser (the `9K₁+K₄` crystal for s∈[.70,.95], 505/49 at s=.75, and the certified p₂* bump) and demand exact equality on the C5 control (I₅^m has zero defect).

### H5 — 6-body (level-3) pseudo-calibration: three-body effective interactions  [Idea; record door]

**Claim.** Level-2 moment closure is sealed, so the first unsealed level is 3 (6-body whole-cube functionals; an n-uniform D₇≀S₃ level-3 SDP). Existing data: Las₃⁺(C₇²)=10=α; sparse Las₃⁺(C₇³)=34.194→34.110 (level-2 ≈34.0); C5² gate passes; the G27 control is blocked (G27² level-3 has 37,772,649 states). **First test:** build a D₇≀S₃-symmetric level-3 SDP at n=3 and a symmetry-reduced G27 control; check whether level-3 at n=3 is strictly below the level-2 rate; kill if not. Nearest: Stage 35 T1.1 (all-n 3-pt seal); Stage 41 A41-4; Step 21 face2_level3.

### H6 — Growing-degree (deg=c n) adaptive Positivstellensatz / Alon–Tarsi  [Idea; record door]

**Claim.** Use the exact Boolean hard-core ideal (x_i²=x_i, x_ix_j=0) or cube-smoothed indicator at proportional degree c n: adaptive degree-cn SOS simultaneously escapes non-adaptive CLP (G37), F₇-CLP (S43), o(n)-rounding (S48′) and G0. Zero Alon–Tarsi executions in 40 stages. **First test:** solve the symmetric degree-4/6 Positivstellensatz on C₇² and C₇³ with the Boolean ideal (size 49/343 but symmetry-reduced); look for a value <ϑⁿ at degree ~cn; must kill C5 and pass G27. Nearest: Stage 41 §3.2 #1.

### H7 — Unsynchronized all-axis 7-loop holonomy (discrete gauge flux)  [Idea; record door]

**Claim.** On unthinned exact maximizers, Stage 27 P2.1–P2.3 prove Θ=ϑ forces the amortized all-axis “7-loop defect” Γ_N to obey limsup(Γ_N + (2ϑ/98)Var_N(d)) ≤ 7−2ϑ=0.3646656 (automatic Gate G1: C5 sits at 0.5279>1/2). The non-synchronized, unthinned version was never executed (Stage 36 Thm T3-1 sealed only synchronized product 7-bag atlases ≤3.0; Stage 41 §3.2 #4). **First test:** compute the loop-holonomy profile on the exact d=2,3 optima and the d=4,5 champions; a violation of 0.3647 would *disprove* Θ=ϑ; no violation would quantitatively constrain the flux gap. Nearest: Stage 27 flagships; Stage 36 T3-1.

**Not repeated here (already queued):** S1 weighted-pentagon type-LP; S2 tracial n=4; S3 mixed Lovász–Motzkin; B1 idempotence Cauchy–Schwarz; B2 exact-size integrality cuts; B3 nonlinear/OA construction; k=4 non-flattening Krein (Stage 41 #2); even-6-body indefinite whole-cube; and the four α(U_lowe) / char-7 / face-II closures of Step 21.

## 5. Calibration compass — gates every new hypothesis must pass

| gate | exact statement | required number / consequence |
|---|---|---|
| **corridor** | Lean 3.258840066218353 ≤ audited 3.2588407547461085 ≤ Θ ≤ ϑ=3.3176672073940954 | δ=ln(ϑ/Θ)∈[0,0.01789035]; density ∈[0.46554868,0.47395246] |
| **C5 (G1)** | Θ(C₅)=√5=2.2360679775=ϑ(C₅); α(C₅²)=5, α(C₅⁴)=25 | any G1-tight Φ must give Φ(C₅)=√5 exactly; over-killing C5 = false alarm |
| **G27 (G2)** | G₂₇ = complement of the Schläfli graph: α=6, ϑ=9, Θ≤7 (Haemers) | a new functional should separate G₂₇ below 9; ≤7 matches the best known (Haemers) |
| **W32.3** | if Φ multiplicative, Φ(C₅)=√5, Φ(C₇)<ϑ ⇒ Φ(C₇̄)∈(7/ϑ,√5]=(2.109916264,2.236067978], Φ(C₇)Φ(C₇̄)>7; G1-tight also Φ(K̄_{7/3})>θ(C₇̄), Φ(K̄_{5/2})=√5, Φ(K̄_3)=3, Φ(K̄_{7/2})<ϑ | any candidate must fit a point in the window; no mixture/interpolation of known points enters (geometric-mean collapse) |
| **G0** | random S of density η(ϑ/7)ⁿ is flat and has weighted conflict degree ≈η; then φ(δ)=0 for all δ>0, φ(0)=ln(Θ/ϑ) | any inequality that does not **fail on G0** (η→0) cannot beat ϑ; it must use exact zero conflict (integrality) |
| **A38-3 / R15** | empirical code patterns must beat size-matched random-MIS nulls; argument must fail at R=3.2588 | avoids tautological/generic-rate claims and “achievable-rate” overclaims |
| **other exact controls** | C6: Θ=3; C₁₄: Θ=7; Θ(C₇⊠C₇̄)=7; C₅^4 keyed-flat: Θ=√5 | a valid functional/algorithm must not over-kill these |

## 6. Verdict, gaps, and what Step 22 should actually run

**No new theorem here**; the corridor is unchanged. My net assessment: the physics import is mostly a *negative* import — the record already contains the right thermodynamic diagnostics (coupling-constant integral, latent heat, susceptibility, Lee–Yang zeros, overlap/FP potential, chirality) and they all localise the unknown to one number: **whether Λ_n(u₁⁺) stays bounded away from 0 (and χ_n does not degenerate) — equivalently whether the ±3 liquid keeps a finite stiffness**. Any Step 22 seat should be chosen against that gate.

**Cheap, concrete probes I would run first (in order).**
1. **H1 gap probe:** annealed–quenched gap at n=2 (49-dim Gaussian); plus the type-overlap PSD test from the 980 optima. Kills/lives 1RSB in one sitting; no large compute.
2. **H2 twist ratio — DONE, negative:** R₁=0.9976, R₂=2.68×10⁻¹³ (I(C₁₄^{⊠2},1)=1.2038×10²⁵); the naive counting ratio is not a smooth exponential (its limit is 2lnΘ−ln7=+0.4176), so only a structural twisted-SDP version remains.
3. **H3 RG map:** implement one decimation step and check whether off-family couplings are generated; tiny SDP/LP.
4. If a seat has budget: H7 holonomy profile on the d=4,5 champions; H4 one entropy-power evaluation on the certified d=2 optimiser; H6 degree-4/6 symmetric Positivstellensatz at n=2.

**Reproducibility.** All [Numerical] statements in §2.2 were recomputed in-session on wick CPU (`CUDA_VISIBLE_DEVICES=""`, `python -B`): the C₇² polynomial via a 29-state row transfer (sum 1,796,859; matches Stage 38), the 980 optima by DP over the same transfer (count 980; intersection/chirality/orbit histograms), I(C₁₄^{⊠2},1)=1.2038380931×10²⁵ by an 843-state eigentrace (validated on the q=7 control), and thermodynamic sweeps from the exact I₁,I₂,I₃ (I₃ coefficients from `research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt`). No files other than this deliverable were written; no commits.

*Prepared by `physics-anatomy` for the Step 22 grand blackboard. Companion record: `STEP21_SYNTHESIS.md`; anchor `3276242`.*