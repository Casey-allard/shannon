# OPERATION C₇ CRASH — Phase 0 · seat `science-patterns` (task-38)

**2026-12-16 · anchor `a6a46ea` · wick, CPU only, no commits.** Read: CHARTER, SEED_BUBBLE, WORKING_STATE tail,
STEP23_SYNTHESIS, HYPOTHESIS/KILL/ASSUMPTION ledgers, PROBLEM_ANATOMY_PHYSICS, Stage-37 bubble dossiers
(STAGE37_REPORT §3–4, 01_FIRST_PRINCIPLES §4, 03_KLARTAG…, BUBBLE_GEOMETRY), Stage-41 WP2.5 / Strike 3.3,
fresh-eyes-generalist PHASE_A (msg), proof-architect2 README. Archive searches: bubble, magnetic moment,
susceptibility, kissing ring, Fano, octonion, Klein quartic, E7, spin frustration, hard-core, Lee metric,
quasicrystal, domain wall, topological defect, signal noise, complement/C7bar, twisted C14, Bragg, two-graph.
All new computations: `scratch/` in this directory (reproducible; Python + HiGHS). Tags: [Proved]/[Numerical]/
[Idea]/[Conjecture]/[Refuted].

## 0. One-screen answer

1. **The seed is not a hidden theorem, and none of its candidate “magnetic moments” is Θ(C₇).** Three exact
   6+1 objects exist: (i) the octahedral cross-polytope clique {0,±e₁,±e₂,±e₃}⊂C₇^⊠3 (contact graph
   K₇−3K₂); (ii) Z₇* = QR{1,2,4} ⊔ NQR{3,5,6} with Gauss sum i√7; (iii) the 7 cyclic triangles of the
   *complement* C₇̄. Only (i) is a confusability object; (ii) is arithmetic; (iii) is the only place a
   **square (4-cycle)** exists on the 7-vertex graph (C₇ has girth 7; C₇̄ has 14 four-cycles, and its n=2
   optimum is literally the 2×2 block square {(0,0),(0,1),(1,0),(1,1)}).
2. The most literal surviving reading of “7 became signal” is a **7-fold Bragg (diffraction) order parameter**
   M(S)=max_{ξ≠0}|Ŝ(ξ)|/|S|, Ŝ(ξ)=Σ_{x∈S}ζ^{ξ·x}. All 980 n=2 optima have M∈{0.7115, 0.7406, 0.7741}
   (392/392/196); exactly two conjugate ξ tie; the top ξ is (up to scale) the normal of a maximising affine
   line in **all 980** codes; the three M-classes refine the 588/392 sumset split. Random 10-subsets:
   mean M=.547, P(M≥.7115)=2%.
3. **New quantitative gap (this seat).** The θ-tight Delsarte LP at n=2 has its own Fourier peak on the same
   special orbit but only at ratio **0.308** (â(3,6)=3.39 of θ²=11.00692), vs 0.711–0.774 for real optima.
   Adding the empirical Bragg bound |Ŝ(ξ)|≥δ|S| to that LP **does not cut θ²** at δ=.7115: the special
   orbit (1,3) still attains θ² (until δ>.7406, then 10.414 > α₂=10). Level-1 Delsarte is blind exactly
   where the Bragg order lives. The θ-face Fourier *leak* (fresh-eyes) is 0.067–0.090 (d=2) → .020 (d=7).
4. Other new numbers: α(C₇̄)=2, α(C₇̄²)=4, α(C₇̄³)=8 (exact, HiGHS); C₇̄ has 7 cyclic triangles
   {i,i+2,i+4}, 14 undirected 4-cycles (21 induced K₂,₂), C₇ none. (Record Θ(C₇̄)≥2.036699 at d=140;
   θ(C₇̄)=2.109916; √5 from the C₅ subgraph.)
5. Top two developed cards: **A = Bragg–dipole order parameter + character-conditional relaxation**;
   **B = “charge of the inside-out”**: every new spectral point f must be complement-asymmetric
   (f(C₇)f(C₇̄)>7), and the square lives only on the C₇̄ side — a charged-spectral-point design problem.

## 1. The bubble equivalency in six mathematical registers

### R1 — Metric / packing: bubble = closed unit L∞-cube on T₃.₅ⁿ  [Proved + prior]
- “Bubble” = closed unit cube (L∞ ball) on T₃.₅ⁿ=(ℝ/3.5ℤ)ⁿ; α_n = max number of open unit cubes in a packing
  = α(C₇^⊠n) (Lean-certified torus equivalence). “Six around a square”: six copies of the cube around the
  origin leave the cubic Voronoi cavity V₀=[−1,1]³; the six *square* faces of V₀ are the six interfaces
  (M2-5.1). Contact graph of the 7 words {0,±eᵢ}: K₇−3K₂; this *is* the confusability graph of those words.
- “Inside-out” = complement / weak tiling: on T₃.₅ᵈ discrete atoms cannot weakly tile (ν(0)≤2^{−d}, WT-1).
  Bochner interpolation τ∈[2^{−d},1] (one big bubble, mass 3.5ᵈ ↔ discrete bubbles, mass θᵈ) has exact
  susceptibility χ₁(C_p)=p tan²(π/2p): **0 on C₆, 0.364666 on C₇**; coalescence radius r*=θ(C₇̄)/2=1.054958,
  where θᵈ(2r*)ᵈ=7ᵈ exactly. [Proved/Numerical, Stage 37]
- The only genuine squares: 49 block cliques {x,x+1}×{y,y+1} of C₇^⊠2; 14 four-cycles of C₇̄; 2×2 subgrids
  of optima (e.g. {(0,0),(0,2),(2,0),(2,2)}); 6 cube faces. None canonical; C₇ itself has no 4-cycle.
- NEW: after the inside-out shift the n=2 optimum is literally a square: α(C₇̄²)=4 is attained by the block
  {(0,0),(0,1),(1,0),(1,1)} (a C₇²-clique; brute-force verified, `sp_verify_bar.py`).
- Verdict: no quantity here is a bound; the “moment” χ₁ is not Θ.

### R2 — Thermodynamic: hard-core gas / freezing  [Proved + prior]
- Z_n(λ)=Σ_{I indep} λ^{|I|}; Θ=lim_{λ→∞}e^{p(λ)}/λ. Exact I₁=1+7λ+14λ²+7λ³, I₂ deg 10, I₃ deg 33 with
  33 real negative Lee–Yang roots; 27+3+3 bubble-splitting hierarchy; chiral-flux zero shattering.
- “Phase”: first-order freezing in W_s=I+sA. Exact identity (1/n)ln α_n = ln θ − ∫_{u₁}^{1} Λ_n(s) ds/s
  with u₁=(2cos(π/7))⁻¹=.554958, order parameter Λ_n(s)=E[d_H(X,Y)/n] (mean Hamming conflict), freezing
  s_c≈0.59–0.61 for d≥5, Λ₁ jumps at golden s₁*=φ⁻¹=.6180. Susceptibility χ₁=.059906, χ₂=1.862564.
- “Magnetic moment” = Λ_n(s) or χ_n(s); “signal phase” = s_c. Gap: no all-n lower bound on Λ; transition
  is first order; the gap is a subexponential question (α_n/θⁿ=.904,.909,.904,.891,.913 for n=1..5).

### R3 — Arithmetic: Fano · quadratic residues · Gauss sum  [Proved + Numerical]
- “Six around a square”: Z₇*=6 splits into squares QR={1,2,4} and non-squares NQR={3,5,6}; 7≡3 mod 4 so
  −1 is a non-square (no √−1: the “square in the middle” is missing).
- Legendre χ is a DFT eigenvector: Σ_x χ(x)ζ^{kx}=χ(k)·i√7. “Inside-out” (=multiply by χ, flip QR/NQR)
  is diagonal in Fourier with eigenvalue i√7, |i√7|²=7 — the only exact 7=signal identity found. The
  Gauss period η=ζ+ζ²+ζ⁴=(−1+i√7)/2: the “moment of transformation” is literally Im η=√7/2.
- Fano: QR={1,2,4} is a (7,3,1) difference set; its 7 translates {i,i+1,i+3} are the Fano lines. They
  contain C₇-edges (e.g. {0,1,3} has 0~1) → **no Fano line is C₇-independent**; the design is misaligned
  with the confusability graph, not a construction. C₇̄'s triangles are the 7 cyclic triples {i,i+2,i+4}
  (not an STS: ±2-pairs counted twice, ±1-pairs absent).
- **No exact E7 / octonion / Klein-quartic match found.** 168=|PSL(2,7)|, 24 heptagons, 126 roots, 28
  bitangents vs 28 oriented 4-cycles are numerology only; no homomorphism/spectral point links them to
  C₇^⊠n in this search. [Refuted as an “exact structural match”: none]

### R4 — Wave / diffraction: the 7-fold Bragg moment  [Numerical]
- Ŝ(ξ)=Σ_{x∈S}ζ^{ξ·x}; M(S)=max_{ξ≠0}|Ŝ(ξ)|/|S|.  For the 980 exact n=2 optima: M∈{.7115,.7406,.7741}
  with counts 392/392/196 = exactly the sumset classes (M=.7115 ↔ |S+S|=31, 2 maximising lines;
  .7406/.7741 ↔ |S+S|=29, 1 line). Top character is (up to scalar) a maximising-line normal in all 980;
  always a conjugate pair ties. Additive: |S+S|=29–31 vs random 37; E(S)=454–494.
- d=3..7 witnesses: M=.685,.674,.679,.692 (one 1109-witness .527) [fresh-eyes, agrees with mine]. Out-of-
  θ-face Fourier mass: .067–.090 (d=2), .066 (d=4), .059 (d=5), .038–.044 (d=6), .020 (d=7) [fresh-eyes].
- The ordered (Bragg) phase is real but **not a threshold**: see §3-A for the LP test.

### R5 — Spin / frustration: the frustrated bond is the “magnetic moment”  [Proved + prior]
- Antiferromagnetic Ising on C₇: ground states max the cut (=6); there are 7 of them (one frustrated bond
  at t=0..6), magnetization ±1 (4+ vs 3−); the defect is a ℤ₂ domain wall and x↦−x flips it. This is the
  sharpest exact spin reading of “7 became signal”: the 7 degenerate defect positions.
- Chiral order parameter c=|S∩(−S)|/|S|: at n=2, 384/980 have c=0, 4 are negation-invariant; d=7 has
  3426 strictly chiral codes [prior]. Lovász umbrella dipole μ_z=(q−θ)/2 sin(2π/q)=**1.43948185** (C₇)
  vs 1.31432778 (C₅); Berry phase .90066669 rad; |m|=√(2/3) [prior, Stage 41].
- Nothing here is Θ; the “moment” values and Θ are unrelated numbers.

### R6 — Signal / noise: complement surplus is the only exact charge  [Proved + prior]
- signal=code, noise=confusability box; density α_n/7ⁿ∈[.46555,.47395]; r_n=α_n/θⁿ is non-monotone.
- “7 is the signal”: θ(C₇)θ(C₇̄)=7 exactly, and α(C₇⊠C₇̄)≥7 via the diagonal {(t,t)}. Every spectral
  point f∈Δ(𝒢) has f(C₇)f(C₇̄)≥7; hence f(C₇)<θ ⇒ f(C₇̄)>θ(C₇̄)=7/θ=2.109916 and f(C₇̄)≤√5 (C₅⊂C₇̄).
  The **complement surplus** log[f(C₇)f(C₇̄)/7]>0 is the only exact charge/asymmetry constraint known
  (W32.3). “Noise” = local bounds χ_f=7/3 and H_f=3.5.
- Signal-to-noise: M(S)/.547 (random noise floor); no critical value found.

### What the image fails to match (honest)
- No canonical square in C₇ (girth 7); squares exist only inside-out (C₇̄) or as 2×2 block cliques.
- No unique phase: at least four distinct “thresholds” (s_c, Lee–Yang edge, θ, Z₂ breaking at d=7).
- None of the moments (χ₁=.3647, μ_z=1.4395, M=.711–.774) equals or bounds Θ; no equation links them.
- Fano plane: structurally misaligned (lines contain edges). E7/octonion/Klein/quasicrystal: no exact match.
- Kramers–Wannier: C₇ is a self-dual planar graph, but the Ising cycle has no finite-T transition; the only
  exact duality on record is complement/θ (θ(C₇)θ(C₇̄)=7), i.e. the seed's “inside-out”. No partner found.

## 2. Wild-idea cards (8)

**W1 — Bragg–dipole charge.** [Idea] M(S)=max|Ŝ(ξ)|/|S| is a non-type-averaged order parameter; d=2 = 3
values refining the sumset split. *Why:* breaks coordinate/type symmetry, not an LP marginal. *First test
(done):* LP+Bragg at n=2 → no cut; next character-conditional type-LP at d=4,5 (see §3-A).

**W2 — Complement-charged spectral point.** [Idea] Any f∈Δ(𝒢) deciding Θ<θ must have f(C₇̄)>θ(C₇̄),
f(C₇)f(C₇̄)>7. “Charge” q(f)=log(f(C₇̄)/θ(C₇̄)). *First test:* evaluate a 4-cycle-seeded (C₇̄-side) functional
on C₅,C₅̄,C₇,C₇̄,G₂₇ (must: √5,√5,<θ,2.11–2.24,≤7).

**W3 — Square-first C₇̄ codes.** [Idea] α(C₇̄)=2,4,8 (n≤3), the n=2 optimum is the 2×2 square block; seed
codes in C₇̄ⁿ from a 4-cycle amalgam and push the record 2.036699 toward θ(C₇̄)=2.109916. *First test:*
local search at n=4 (`sp_c7bar4_search.py`, 300 s) found only 16=2.0 — below 17^{1/4}=2.0305, 35^{1/5}=2.0362.

**W4 — Fano–Gauss χ-twisted phase.** [Idea] χ is a DFT eigenvector with eigenvalue i√7; define χ-weighted
correlation sums (a signed “magnetic” spectral point) and test whether any multiplicative such functional
falls below θ on C₇ while giving √5 on C₅. *First test:* χ-correlations of the 980 optima; calibration C₅.

**W5 — 4-point additive (square) defect.** [Idea] additive energy E(S)=454–494 (sumset 29–31 vs null 37)
is a 4-point Face-II invariant; combine with the d=2 class split. *Overlaps CA-3 → cross-pollinate, not
duplicate.*

**W6 — Twist/orbifold field on C₁₄→C₇.** [Idea] “inside-out phase shift” = ℤ₂ twist; the twist ratio
Z⁺/Z⁻ as order parameter; “7 signals” = twisted-sector degeneracy. *First test:* exact Z_n^± at n=1,2;
does a twist ratio pin θ? (naive twisted-C14 SDP was closed.)

**W7 — Void-foam Euler characteristic.** [Idea] percolation (H₀) fails Gate G1; χ and Betti numbers of the
Čech/void complex may still separate C₅ from C₇. *First test:* Betti numbers of C₅²/C₇² optimal-code voids.

**W8 — RG / decimation fixed point.** [Idea] decimate a 7-cell bubble block (6 around 1) to an effective
model; look for a fixed point whose eigenvalue is θ. *First test:* exact decimation of I₁,I₂ with a 7-block.

## 3. Top 2 developed cards

### A. Bragg–dipole order parameter + character-conditional relaxation  [Idea + Numerical]

**Exact claim.** Let S⊂Z₇ⁿ be independent and â(ξ)=Σ_d a(d)ζ^{ξ·d}, a(d)=#pairs(x−y=d)/|S|; |Ŝ(ξ)|²=|S|·â(ξ).
- *(A1, Bragg rigidity)* [Conjecture] ∃δ>0, n₀ s.t. every independent S with |S|≥θⁿ/poly(n) satisfies
  max_{ξ≠0}|Ŝ(ξ)| ≥ δ|S|. (Empirical d=2: δ≈.71; d=4–7: .674–.692; one 1109-witness .527.)
- *(A2, computable)* For fixed ξ add the linear constraint â(ξ)≥δ²|S| to the Delsarte LP; let
  B_n(δ)=max_ξ LP_n(δ,ξ). Then α_n≤B_n(δ) whenever (A1) holds at δ.
**First test, executed (n=2, `sp_bragg_lp4.py`).** LP₂=θ²=11.00692. The θ-tight LP's own spectrum has a
single nonzero peak at the special orbit: â(3,6)=3.39 → ratio .308. With the constraint: orbit (0,1) →
5.566; (1,1) → 6.453; (1,2) → 8.534; **orbit (1,3) stays θ² for δ≤.7406**, then δ=.7741 → 10.414 (>α₂=10).
So B₂(.7115)=θ²: the level-1 Delsarte LP cannot see the Bragg order. The gap to close is .308 → .711.
**Hidden assumption broken.** The θ-tight type LPs average over the full D₇≀S_n orbit (and the SDP over
conjugations), so a fixed-character spike is invisible; conditioning on one character is a genuine
non-type (Face-II / symmetry-broken) relaxation. **Nearest prior.** CA-1 (affine marginal realism);
fresh-eyes FE-2 & Phase-B message; proof-architect2 W7 (character-conditional) and R0 (out-of-face mass);
S23 Bragg data. New here: LP+Bragg computation, the .308 gap, exact 3-valued M ↔ sumset class refinement.
**Path to Θ.** Prove A1 with δ above the LP cut at some n, or prove the conditional LP <θⁿ for n=3–5.
**Calibration.** C₅ optima are lines → M=1 (perfect Bragg crystal) and B(δ) must not over-kill C₅;
C₅⁴ keyed-flat; G₂₇ (α=6, θ=9). **Kill.** A near-optimal family with M→0 (below noise .55), or the
conditional LP ≥θⁿ for all n, or the special-orbit LP stays θⁿ above any provable δ.

### B. “Charge of the inside-out”: complement asymmetry and the square of C₇̄  [Idea + Numerical]

**Exact claim.** [Proved on record] ∀f∈Δ(𝒢): f(C₇)f(C₇̄)≥7 (diagonal 7-clique); hence f(C₇)<θ ⇒
f(C₇̄)∈(2.109916, 2.236068] and f(C₇)f(C₇̄)>7. [Numerical, new] α(C₇̄)=2, α(C₇̄²)=4, α(C₇̄³)=8; C₇̄ has
7 cyclic triangles {i,i+2,i+4}, 14 undirected 4-cycles (21 induced K₂,₂), C₇ none. [Conjecture B1] a
charged spectral point f built from C₇̄-side 4-cycle (square) data can have f(C₇)<θ.
**Hidden assumption broken.** “New spectral points must be read off the C₇ side / be complement-symmetric
or θ-derived.” W32.3 (the record's only exact duality) says a beating point must be complement-asymmetric;
the only exact squares are on the C₇̄ side — the square is a charge carrier, not a centre.
**Nearest prior.** W32.3; fresh-eyes FE-4; proof-architect2 W9; Bohman–Holzman 17^{1/4}=2.0305 and the
record's port-gadget 2.036699 (d=140); θ(C₇̄)=2.109916. **Path.** Construct a multiplicative f from the
C₇̄ side (minrank / fractional Haemers on a 4-cycle blow-up; or a direct charged inequality); note pure
lower bounds on Θ(C₇̄) can never exceed θ(C₇̄), so the charge must be carried by a multiplicative f.
**First test (executed).** exact α(C₇̄ⁿ) n≤3 = 2,4,8 (`sp_alpha_bar3.py`, 12.9 s, HiGHS); four-cycle
census (`sp_struct_bar.py`); n=4 local search (`sp_c7bar4_search.py`): best 16=2.0 in 300 s (below
17^{1/4}=2.0305, 35^{1/5}=2.0362). **Calibration.** C₅ self-complementary:
f(C₅)=f(C₅̄)=√5 (charge 0); G₂₇ ≤7. **Kill.** Prove every C₇̄-side 4-cycle invariant has f(C₇)≥θ, or that
charged invariants collapse to θ (cf. all known spectral points).

## 4. One thing I would do with 100 hours and no fear

Classify all optimal 33-codes of C₇³ up to D₇≀S₃ (and the 980 d=2 optima as tiles), then look for a
**substitution**: the d=2 pattern “4 affine-line points + 6 satellites” as a tile; compute the growth of the
substitution tiling; if >3.25884 it is a new lower bound, if it hits θ then Θ=θ. In parallel run the
character-conditional Delsarte LP at d=4,5 (fix a character ξ, use the measured peak density), because that
is the first relaxation that can see the Bragg order at all.

## 5. Cross-pollination

- **fresh-eyes-generalist** (PHASE_A + message): our Phase-B M-values agree exactly (0.7115/0.7406/0.7741;
  392/392/196; d=4–7 .685/.674/.679/.692; random mean .547; out-of-θ-face mass .067→.020). With the
  correct line-normal criterion all 980 top characters are hyperplane normals (their 784/980 was a
  stricter “same line” check); the M-classes refine sumset 588/392 → 392/392/196. They asked for a
  seed-derived threshold: my LP test answers “not at level 1 / n=2” — any cut needs δ>.7406 > observed
  min .7115. Their out-of-face mass is the complementary (leak) stability metric to my (peak) order.
- **fresh-eyes reply (post-write)**: the level-1 LP negative does **not** exclude a *symmetry-broken
  bias-conditioned theta SDP* (their n=2 theta SDP has a rank-9 optimum; orbit-averaging is what killed the
  peak). The LP-vs-SDP distinction is the open continuation of §3-A's first test.
- **proof-architect2**: their W7 = character-conditional relaxation (my §3-A is its n=2 baseline); their
  R0 out-of-face mass is the quantitative stability twin of the Bragg peak; their W9 = inside-out window.
- **fresh-eyes FE-2/FE-4** and **proof-architect2 W7/W9** are the closest prior cards; everything else in
  §2 is new to this seat's reading.

## 6. Reproduce

`scratch/explore1.py` (Fourier, squares, additive), `sp_bragg.py` (M ↔ line normals), `sp_bragg_null.py`
(random null), `sp_bragg_lp4.py` (Delsarte+Bragg LP), `sp_bragg_cross.py` (M ↔ sumset crosstab),
`sp_alpha_bar2.py`, `sp_alpha_bar3.py` (α(C₇̄ⁿ)=2,4,8), `sp_struct_bar.py` (triangles/4-cycles/spectra),
`sp_codegeom.py`, `sp_squares.py` (parallelogram counts 37/40/42), `sp_c7bar4_search.py` (n=4 local search),
`sp_verify_bar.py` (brute α(C₇̄²)=4 + n=3 8-witness).
