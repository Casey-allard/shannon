# OPERATION C₇ CRASH — PHASE 0 SYNTHESIS + ERRATA

**Date:** 2026-12-16 ~21:35 ET · **Anchor:** origin/main a6a46ea · **Seats:** fresh-eyes-generalist, topologist, math-historian, science-patterns, number-theory-deep, information-theory, proof-architect2, red-team.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.
All seat reports are in phase0/<seat>/README.md.

## 0. Errata to Step 23 (adversarial audit — adopt)

1. **IDel → ILas₂ proof gap.** The Step-23 reduction used Σ_d N(d)=M², which level-2 Lasserre PSD does not imply (only Σ_d N(d)=E[(Σx)²] ≥ M²; a mixture of ∅ and a max independent set violates equality). Correct statement: **ILas₂(C7ⁿ) ≤ D_int^≥(7,n)** (the ≥-relaxation). D_int^≥(7,2)=10 still holds (HiGHS), so n=2 survives; the n=3 C=34 MILP (both = and ≥ forms) is undecided. “D_int(7,3)=33 ⇒ ILas₂(C7³)=33” is unproved.
2. **τ(2)=3 is unsupported.** Las₃⁺(C7²) is only bracketed [10, 10.0051] (record 10.005138 / fresh 10.010273). θ-rank data: **τ=(2, ≥3, ≥3, ≥3)**. The L₂≥3.2721 claim is conditional on an uncomputed Stage-41 residual bound.
3. **O(C₇)≤4 is not a new best, and there is no conflict.** Stage-37 Fork F-O already reports numeric O_p(C7)=3.50000 (r≤4,d≤21,p∈[.1,15], ne≤1e−11). 3.5<4; both upper bounds. The Li lead is numerically near-dead (≈H_f^ℂ=3.5>θ). The new d_orth(C7)=4 proof stands (exact algebra still to be written).
4. **(L_int) arithmetic:** Ψ74, Ψ75 are lower bounds (raising them only lowers the Ψ76 requirement); (L_int)+(E′) gives affineness only — the missing all-d (UB) has no candidate.
5. **Coupling-constant P1:** Q₂ is only bracketed [.700521,.816417] ⇒ Λ₂∈[.139106,.194034], not settled at n=2; initial slope ≠ bound; P2 flatness is untested and false at n=2; block saturation only n≤4.
6. **Step-23 θ-ceiling d=4, CT-A, IDel n=2, tracial and other results are unaffected.**

## 1. New mathematics / first data from Phase 0

### A. The R-column: equality-case rigidity of θ (3-seat convergence, new)
- **R0 identity [Proved]:** for any independent C in C7ⁿ (M=|C|),
  θⁿ − M = θⁿ · Q(C),  Q(C) = (1/(7ⁿ M)) Σ_{k∉Z_n} L(k) |Ŝ(k)|²,
  L=λ^{⊗n}, λ_k = 1+2c cos(2πk/7), Z_n = {0} ∪ {k : some k_i ∈ {±3}}.
  Hence a θ-tight sequence must have vanishing out-of-Z_n Fourier mass. Verified to 1e−9.
- **Out-of-Z_n mass ε (d=2→7):** .06746→.06617→.05862→.03832→.02037 (min .06746, avg .07229, max .08954 at d2; d6 seed .03832 / wa6 .04394). Decaying — any n-uniform lower bound must be delicate.
- **Bias dichotomy [Conjecture]:** near-extremal C has M(C):=max_{ℓ≠0}|Ŝ(ℓ)|/|C| ≥ δ. All 980 d=2 optima: .7115 (392), .7406 (392), .7741 (196); d4 .685, d5 .674, d6 .679, d7 .692; random 10-set null .547; C5² θ-code M=1. Exactly one ± character pair attains the max; top ℓ is a maximising affine-line normal in all 980; refines the 588/392 sumset split (M .7115 ↔ sumset-31, splits 588 into 196/392).
- **Delsarte LP is blind at n=2:** the θ-tight LP's own Fourier peak is .308 vs .711–.774; adding |Ŝ(ξ)|≥δ|S| to the orbit-symmetrised LP keeps θ² until δ>.7406 then 10.414 (>α₂=10). Next: symmetry-broken bias-conditioned θ SDP (rank-9 n=2 optimum).
- **Proof architecture:** OQR-DAG + closure principles W (witness), S (all-n sequence), D (θ-rank dichotomy); an identity (I) or finite datum (F) never closes Θ alone. The record had no R-node before.

### B. Number theory — new arithmetic relaxations T1/T2
- **D_pc (cyclotomic phase–count Delsarte) [Idea+Num]:** replaces the Delsarte profile by hyperplane count vectors n(ξ)∈Z≥0⁷ (Σ n_a=M, z(ξ)=Σn_a ζ^a, N̂=|z|², a=invDFT). α≤D_pc≤θⁿ; n=1 exact 3; n=2 M=10 count profile reproduces a=N/M exactly; M=11 SAnn (6×200k) best violation .002024 (never zero). The trace-quantised LP at n=2 M=11 IS feasible (T=[34,6,6,6,41,69,41,6]) ⇒ trace integrality alone insufficient; full count vector is binding. Next: e1,e2,e3∈Z (trace-MILP solution has e2=624.30/142.09 non-integer ⇒ strictly stronger).
- **IDel₃ (integer 3-point hierarchy) [Conjecture]:** integer 3-point counts N₃(d,e), marginals M·N(d), S₃ symmetry; α≤IDel₃≤IDel₂≤θⁿ. Conjecture IDel₃(7,3)=33.
- **T1/T2 corrections** derived from the red-team audit; D_int^≥ is supermultiplicative ⇒ L_ID exists.
- **[Proved]** LP-optimal type point: a2=x−1, a3=2x−x², a2/a3=u1=1+2cos(2π/7) ⇒ no LP-perfect integer code for any n. n=2 LP optimal face 28-dimensional (dual support 12 chars). min|z|² over compositions .002393 (M=10)/.018786 (M=11) — positivity bound too weak.

### C. Information theory / coupling constant
- **IT-GAP [Conjecture]:** Δ_n(s) := (1/n)[H(p*_n(s))+log m_n(s)] ≥ c>0 for some s₀∈(u1,.60) ⇒ Θ<θ via Thm R30-1. Measured exact n=1,2 optima and n=3 p3_best: Δ(u1)=.3284,.2240,.2588; Δ(.60)=.3472,.2398,.2756 — no decay. Entropy–energy inequality H(p)≥−log⟨p,W_s^{⊗n}p⟩ [Proved n=1; numerical n=2]. H_χ(C7,U)=1.0790 ≫ log R=.7466.
- Coupling-constant initial-slope formula re-derived exactly: Λ_n(u1⁺)=(ϑ/7)(2u1−Q_n), 2u1=1.109916; Q₂=.70052055, Λ₂=.19403411; n3 Q≤.672333; n4 no ascent; P1 block-product saturation conjecture; P2 s_c≥.60856. (Brackets from red-team.)

### D. Topology, history, science, fresh eyes
- **Topology [new exact]:** Lefschetz numbers L_n(g)=χ(Ind(C7ⁿ)^g): n=2 −266 trivial, 7 on 24 good directions, 0 on 24; n=3 chi=−291535351287026, good directions 44/57. H₃(Ind C7²;Q)=3·1+5 good+6 bad (dim 267); C5² profile 5·1+5+6 (dim 141). Ind(C7²) homology is NOT in degree 3 — F2 boundary ranks give β0=1; β1=β2=β3=0; 267 sits in odd degree ≥5 (r5 was running at handoff, PID 2043980). Neighborhood complex β̃=(2,100,1) (C5² (2,52,1)) ⇒ Lovász χ≥3 only. η(Ind C7ⁿ)≥(7/3)ⁿ−1 proved. New invariant: translation-equivariant homology / quotient tower Q_g.
- **History [new no-go]:** Shannon 1956 Thm 1's full channel minimisation for C7 equals 7/2 (not just fractional clique cover); no hidden extra. n=1 Delsarte LP optimum recomputed (a0=1,a1=0,a2=.8019377,a3=.3568959). Gauss-period composition refinement of IDel proposed (composition vectors x_j(ξ)). Lovász Thm 9 generalised Hoffman; Thm 12 complement pair.
- **Science patterns:** bubble seed formalised in 6 registers; no exact match (no canonical square in C7; squares live in C7̄; Fano lines contain C7 edges; no E7/octonion/quasicrystal match). New: α(C7̄)=2, α(C7̄²)=4, α(C7̄³)=8; C7̄ n=2 optimum is the literal 2×2 block square; C7̄ has 14 4-cycles/21 K2,2/7 cyclic triangles. Bragg numbers above. "Charge of inside-out": any new spectral point must be complement-asymmetric (f(C7)f(C7̄)≥7).
- **Fresh-eyes Phase A:** 7 of 10 first instincts already old; new = θ-equality/rigidity (FE-1), compression/shifting (FE-6), global-character bias (FE-2).

## 2. Where the programme now stands / Phase 1 candidates

**Top candidate A — R-column/equality rigidity.** Three-seat convergence (fresh-eyes FE-1/FE-2, proof-architect2 §2B, math-historian), new identity, new data. Next decisive tests:
  (i) symmetry-broken bias-conditioned θ SDP at d=2 (rank-9 optimum) — does the Bragg peak cut θ²?
  (ii) is there an n-uniform lower bound on out-of-Z_n mass? empirical decay warns;
  (iii) flat-extension defect rank (rank M₂−rank M₁) and 3-point statistics; does any separate exact optima from θ-face?
  (iv) prove/refute Bias-Dichotomy: near-extremal ⇒ M≥δ (then biased-code bound).

**Top candidate B — arithmetic/integrality.** Fix IDel chain; D_pc phase-count Delsarte; e2 integrality; IDel₃; decide D_int^≥(7,3)/D_pc(7,3). This is the line where integer structure has already beaten LP once.

**Top candidate C — IT-GAP/coupling constant.** If Δ_n(s₀)≥c>0 uniformly then Θ<θ (exact route). Need proof of entropy-gap; formal link to Λ and the two-coordinate molecule P1.

**Other:** θ-rank (AG-1) corrected; topology invariant (no bound yet); mixed-LM (L_int) d7 cliff; char-7 M2; weighted pentagon; α(U_lowe_K6) 367..370.

**No corridor move yet. But Operation C₇ Crash Phase 0 produced: new R-column identity, new bias/rigidity data, two new integer relaxations, a new entropy-gap route, new topological invariants, and six corrections to the record.**
