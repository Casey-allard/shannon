# Θ(C₇) — PROJECT REASSESSMENT (2026-12-17)

**Scope.** A step-back review after Stages 1–41, Socratic Steps 1–23, and Operation C₇ Crash Phases 0–5. It records what is actually established, what has been ruled out, what remains, and what the project's strategy should be.
**Corridor:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. **Unchanged. No proof of either branch.**

## 0. Bottom line

- **The problem is open and the corridor has not moved.** Θ(C₇) < ϑ and Θ(C₇) = ϑ both remain consistent with every proven fact.
- The project has produced a **large, dependable negative map**: almost every standard family of upper-bound certificates is ϑ-tight on C₇ (or above); the known spectral points all have f(C₇) ≥ ϑ; the finite-level Lasserre hierarchy approaches ϑ. Much is now known about *why*.
- **After Phase 5, no live lead has a credible short path to a proof.** The best all-n inequality candidate (IT-GAP/LC) is empirically intact but lost its finite reduction when **P1 block saturation was refuted**; the θ-rank route is blocked by a 15,444² SDP block; no new spectral point exists.
- Honest assessment: **this is not a "one more computation" problem**. The project is in a "new mathematical idea/object required" state. The most valuable asset we have is the precise map of what fails and why.

## 1. What is actually certified (the part we would defend)

- **Corridor:** lower 3.258840066218353 from Lean 4; independently audited d=700 C23 code 3.2588407547461085; upper ϑ(C₇)=7cos(π/7)/(1+cos(π/7))=3.3176672073940954. Width 0.058827 (1.77%).
- **Known small values:** α(C₇)=3, α(C₇²)=10, α(C₇³)=33 exact. α(C₇⁴) is only bracketed [108,112]; α(C₇⁵) [367,392]. Θ is not known to be attained.
- **θ is cubic:** θ³+7θ²−49θ+49=0 ⇒ α_n<θⁿ for every finite n; Θ=θ can never be attained at finite n (contrast C₅: α(C₅²)=5=θ²).
- **No finite-state/periodic construction reaches θ** (NonPerron barrier); linear codes cap at 7^{3/5}; ρ_d=e^{−o(d)} is required.
- **Two-face reduction (Zuiddam):** Θ<θ iff there is a new point f in the asymptotic spectrum with f(C₇)<θ (Face I), or an n-uniform level-≥2 certificate/analysis beating the LP rate (Face II). Equivalently, "every known spectral point is ≥θ". All older D1–D6 doors collapse into these two shapes.
- **All known spectral points** (ϑ, ϑ′, fractional Haemers in all characteristics, projective rank, fractional clique cover, Vrana-type, Rényi θ_α, Li's O, O_p) have value ≥θ on C₇. Li's O(C₇) has upper bounds ≤4 and ≈3.5 (Stage-37 F-O), still >θ.
- **θ-ceiling (numerical):** scalar-profile/moving-subspace families are θ-tight at d=2,3,4; the DNN cone is θ-tight for the whole mixed-LM family; LP-sharpened families stop at θ.
- **θ-rank (AG-1, proved):** τ(G)=min exact Lasserre level. If τ(C₇ⁿ)≤T on an infinite subsequence then Θ=L_T≤θ. Data: τ=(2,3,≥3,≥3); L₂≥3.27208497 unconditional (A41-1 closed 2026-12-17), so τ(n)=2 infinitely often ⇒ Θ=L₂≥3.272085.
- **No numeric evidence** that L₂<θ: L₂(2)=3.1636, L₂(3)=3.239–3.241, L₂(4)=3.2721–3.2845, n²·gap ~.65→θ.

## 2. The no-go map (what has been closed and why)

### Upper-bound/spectral families (all θ-tight or worse)
- Lovász/Schrijver θ; fractional Haemers/projective rank in all characteristics; θ_α (all ≥θ); Vrana/fractional clique cover; inertial/linear-algebraic ranks; operator-norm and tracial bounds (tracial sequence climbs to θ: a₄≥3.317644).
- **Delsarte LP and all Q-Ψ type LP**: strength-blind to d≤12; OA strength does not move the floor; BCK pass-band is a Delsarte-LP consequence (withdrawn).
- **Scalar-profile/moving-subspace θ-ceiling** certified d=2,3,4; E=std frame profiles; honeycomb; all stop at θ. The DNN cone is θ-tight for mixed-LM kernels (CT-A).
- **Fixed-level SDP/Lasserre**: Las₂, θ-ceiling, level-3 C7² (τ(2)=3 numerically: Las₃∈[10,10.000025]); no fixed-level bound beats the LP rate.
- **Graph spectral/nonconvex/quantum**: 1RSB (annealed–quenched gap exponential), real-space RG (trivial), SDPI, entropy-power, Gaussian/Lee–Yang, etc.
- **Number theory/arithmetic**: valuation-weighted Smith–Haemers, heights, adelic, 7-adic Newton polygon, char-7 Frobenius, Galois obstructions — no multiplicative sub-θ point; Gauss-period refinement starts, then stops. Integrality is the only tooth found (D_int(7,2)=10<11 LP; D_int(7,3)∈{35,36} ⇒ tooth ≤1, possibly 0); D_pc(7,2)=10 proved; D_pc supermultiplicative, and D_pc(7,3)∈{33..36} open but all scalar relaxations θ-tight at n=3.
- **Combinatorics/additive/topology**: sum-product/sumset, slice rank/polynomial method, flag algebras, compression/shifting, containers, hypercontractivity, equivariant homology/Lefschetz (new invariants, no bound), etc.
- **Bias/Fourier**: R0 identity (θⁿ−M=θⁿQ), out-of-Z_n mass; bias separator at d=2 only (smooth price curve), d=3 kills uniform bias dichotomy (33-code biases .546–.766 span the θ-face value .7435); bias-conditioned θ SDP cuts d=2 θ² to 10.535, still >α₂=10; support-conditional θ 10.441; support condensation refuted; no engine.
- **Tracial §**: Tracial_NC n=2 10.30137, n=3 35.24366, n=4 feasible ≥121.148858 (99.997% of θ⁴); θ⁴ "ceiling" is not a theorem; sequence essentially at θ; no all-n upper bound.
- **Mixed-LM**: finite-d values beat θ^d but its DNN relaxation is θ-tight; (E′) is a theorem, (L_int) only; (L_int) d=7 cliff (Ψ76≥4026.3 vs 3786.6); affineness is an identity, not a bound; no all-d UB.
- **Branch A constructions**: no known engine. NonPerron barrier, linear-code cap 7^{3/5}, Markov/coupling limits not achieved; marginal realizability has no realization. No explicit sequence with rate θ.
- **The "bubble equivalency" seed**: formalised in six registers; no exact Fano/E7/octonion/quasicrystal match; prior Stage-37 interpretation is the only record; no new theorem.

## 3. What actually remains alive after Operation C₇ Crash (Phase 5)

1. **IT-GAP / log-concavity (LC) — leading bet, weakened but unrefuted.**
   - For m_n(s)=min_{p∈Δ}pᵀW_s^{⊗n}p, the envelope–response identity gives (log m_n)″=−Φ_n/s²; the all-n LC inequality is Φ_n=2⟨u,(K|_T)^{−1}u⟩_p−(Var_q(a)−E_q(a))≥0; sufficient: C₁=Θ_n+Dirichlet(h)≥0, equivalently δ≤2Var_p(h); CS form 2Var_p(h)²≥(Var−E)⟨u,Ku⟩.
   - Proved: n=1 LC all graphs; exact n=2 on the rational two-phase branch; exact spectral hierarchy; no counterexample n≤7.
   - **P1 block saturation is FALSE** on (.595688,1] — n=3 33-code branch .02860464 < m₁m₂ .02862346 at .60 (conditional on m₂*≥.09319576; K2 lower .09312228). The finite P1⇒LC reduction is lost; Δ₃(.60)=.132092 (old floor .1815 void); conditional P3 Θ≤3.31075.
   - Open: G2 (n=2 global optimality; K2 dual .09312228 vs candidate .09325707, gap 1.35e−4; K2 fails, stop ladder), LC for all n, SP all-n.
2. **θ-rank:** A41-1 closed (L₂≥3.272085 unconditional); τ(3) blocked by a 15,444² complex block (65 isotypic blocks; Σd=308,880; Σd³=1.757e13); no L₂<θ evidence.
3. **MH-1 exchangeable local-limit consistency** (mechanism-hunter): a consistent family q_k of θ-optimal k-block laws; a finite-k infeasibility would kill Θ=θ. Needs the exact E5 Λ definition; untested; the only genuinely new finite test proposed.
4. **Dormant but not dead:** mixed-LM (L_int) d=7; char-7 M2; α(U_lowe_K6) 367..370; weighted pentagon; topology invariants; Branch A.

## 4. Reassessment

**What the whole record says.** The θ wall is not an accident of one method: abelian, conic, DNN, linear, spectral, entropy, arithmetic, quantum and topological relaxations all converge to θ or above. The only things that go strictly below θ are exact finite combinatorial codes and the nonconvex mixed-LM QP — neither is an all-n certificate. This is a strong structural signal: any successful proof will have to be a genuinely new object (a new spectral point / an n-uniform nonlinear inequality), not a refinement of known hierarchies.

**What changed in Operation C₇ Crash.** We created new objects (R0 identity, bias, D_pc/IDel, θ-rank, IT-GAP/LC, homology, support-conditional), and we also killed most of them. The record has been corrected many times (φ⁴ ceiling, bias multiplicativity, P1, ANOVA, .62 false boundary, etc.). This is healthy, but it means the "ledger" must always be treated as provisional.

**Probability judgement (not a theorem).** Before the Crash, the leading bet (tracial n=4/mixed-LM) was weak; after it, IT-GAP/LC was the one candidate with an exact finite reduction — that reduction is now refuted. I would not assign a high probability to any *currently named* route. If forced: Θ=θ vs Θ<θ remains genuinely open; the evidence is compatible with both; nothing is close to a proof.

**What I would do next (strategic).**
1. **Do not start another broad relaxation sweep.** The marginal value is small; the map is already dense.
2. **Concentrate on the two face-defining questions:** (a) can LC (or a weaker sufficient inequality) be proved for all n without product structure — a genuine analytic inequality; (b) can a genuinely new spectral point be constructed from an unexploited invariant. If neither yields, the honest output is a completed obstruction map, not a theorem.
3. **Keep G2 and SP as diagnostics only**; finite gates without an all-n arrow do not decide Θ.
4. **Re-open the cheap untested finite test MH-1** (exchangeable local-limit consistency) after recovering the E5 Λ definition; it is the only proposal that could contradict Θ=θ at finite k.
5. **Preserve the negative record** as the project's main result so far; avoid further speculative claims without adversarial verification.
6. If the goal is a *breakthrough* rather than a map, the next input should be a new idea from outside this loop — a new mathematical object or an expert in an unexplored field — not more compute on the same objects.

**One-line verdict:** Θ(C₇) remains open; the corridor is unchanged; the project has an outstanding map of barriers and a set of sharply-posed missing lemmas, but no current proof and no secure route. A solution now needs a new idea.
