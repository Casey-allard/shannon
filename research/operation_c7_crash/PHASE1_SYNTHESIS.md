# OPERATION C₇ CRASH — PHASE 1 SYNTHESIS: decisive tests and corrections

**Date:** 2026-12-16 ~22:05 ET · **Anchor:** origin/main c247351 (Phase 0) · Seats: bias-sdp, idel-higher, rigidity-bound, itgap-proof.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. Headlines

1. **Bias is now the clean separator (R-column result).** Over the entire θ-optimal SDP face (level-1, 9 character types) the maximum diagonal Fourier bias is **0.50054**; all 980 exact d=2 optima have bias .7115–.7741 (d4–7 witnesses .674–.692, one wa6 .5274). This is independent of, and cleaner than, the out-of-Z_n mass. **Bias-conditioned θ SDP at d=2 is NOT vacuous:** BC_diag(ℓ=(1,3), δ=.7115)=10.53544 < θ²=11.00692; max over 48 ℓ/phases 10.68493 (orbit (3,3), c=π/7); δ-curve θ² for δ≤.20789 → 10.997(.3), 10.865(.5), 10.535(.7115), 10.392(.7741), 9.712(.85), 7(1). Strictly stronger than the orbit-averaged Delsarte LP (θ² up to .7406); still .535 above α₂=10.
   - No θ-optimal SDP solution attains the observed bias (face max .50054); Gram/|Σψℓ z|² constraint is blind; diag is binding.
   - d=3: bias-only does NOT cut over all 19 orbits (blind (2,2,3),(2,3,3)); conditionally BC_diag((1,1,3),.7077)=36.2405<θ³.
   - **Why bias cannot finish it:** bias is multiplicative M(C×D)=M(C)M(D), so powers of a biased code are unbiased at the same rate (367-code d=5: M .674→0) ⇒ a Bias-Dichotomy can hold only at rate→θ. 
2. **R0 identity cannot give an n-uniform ε lower bound.** The identity-only LP has exact optimum ε_min(n)=δ_n/(λ₀^{n−1}λ₁), δ_n=1−M/θⁿ (n=2 HiGHS: .0256245579 = formula), and ε_min=O((θ/7)ⁿ)→0; actual ε is 2.6–18.2× this floor (.06746 d2→.02037 d7); full Delsarte LP has ε=0. So no convex/linear argument forces ε>0. **Retire the ε-column.**
   - Flat-extension defect: level-2 Lasserre opt (signed, 10.0127610) has rank M₁=50, rank M₂≈798 (threshold-dependent) ⇒ defect ≈748; exact 10-code defect 0; no n-uniform form. Not a separator.
   - 3-point counts / difference support do not separate independently (level-2 SDP already encodes them, corr .99915). 980 d2 optima split into three (bias,ε,support) classes: (.7115,.06746,33):392 | (.7406,.06849,31):392 | (.7741,.08954,29):196.
3. **Arithmetic corrections (major).** D_pc(7,2)=10=α(C7²) **proved** (computer-assisted): CP-SAT over 854 exact Galois triples T₁₁ (12376 comps, 15 linear equations over Q(ζ₇)⁺) says M=11 infeasible in 354 s; independent conv(T₁₁)-LP infeasible margin t*=.3248 (Farkas dual kept); M=10 feasible. The a(0)=1 sum rule is essential.
   - **D_int(7,3)∈{33,34} is WRONG.** B₃-symmetric integer autocorrelations exist at C=34 and C=35 (verified on all 343 points, min N̂ .029212/.064129) ⇒ **35 ≤ D_int(7,3) ≤ 36 = ⌊θ³⌋** (same for D_int^≥). C=36 symmetric infeasible (eq and ge), lift MILP 600 s undecided. The live question is 35 vs 36, not 33 vs 34.
   - e1,e2,e3 integrality is NOT the binding condition: e1 on the 30 realisable trace values feasible at 11; e2/e3 not proved. What kills M=11: trace integrality + positivity bound N̂≥.018786 (min |z|² over 12376 comps) ⇒ infeasible (threshold: feasible ≤.005, infeasible ≥.01). Binding object = count-vector realisability (triple∈T₁₁).
   - IDel₃ pre-test: real 3-point LP value 36 (feasible 34–36, infeasible 37) ⇒ forbids no 34 N; for symmetric f₃₄/f₃₅ real N₃ completion exists; H-symmetric integer N₃ for f₃₅ infeasible in 0 s. Only integer N₃ completion remains; integrality tooth at n=3 is ≤1.
   - D_pc(7,3) not computed; no exponential gap; no all-n argument. Integrality route weaker than recorded.
4. **IT-GAP repaired; Phase-0 implication was invalid.** Λ_n ≥ Δ_n/ln(1/s) is FALSE (exact identity has a minus sign; at u1 Δ/ln(1/u1)=.5576/.3804/.4395 vs actual Λ=.2341/.1940/.2074). Correct: Δ_n≤F_s(Λ_n), F_s(x)=h₂(x)+x ln(2s). A single-point Δ_n(s₀)≥c does NOT imply CC-1; repairs: (P1) interval IT-GAP ⇒ Θ<θ; (P2) integrated ∫Δ ds/s≥c ⇒ Θ<θ; (P3) single point + log-concavity of m_n(s) ⇒ Θ<θ. Log-concavity holds numerically n=1..4 and all 63 labelled 4-vertex graphs; no proof. Conditional illustration: IT-GAP at .60 c=.1815 ⇒ Θ≤3.3073 (interval version 3.3067).
   - H(p)≥−log⟨p,W_s^{⊗n}p⟩ is a one-line tautology (diagonal 1, nonneg ⇒ ⟨p,Wp⟩≥Σp²≥e^{−H}); gives only Δ≥0; no SOS/counterexample.
   - n=4: p₄(s)=p₂⊗p₂ exactly (‖diff‖∞≤1.1e−12), n=3=p₁⊗p₂ (≤4.2e−13): Δ₄=Δ₂, Λ₄=Λ₂; P1 block saturation extends to liquid window. True-minimiser Δ: at u1 .328376/.224005/.258795/.224005 (n=1..4); at .60 .330531/.181535/.231200/.181535; min over n≤4 decreases .2240→.1815 at .60. Phase-0 .60 numbers were fixed-u1 optimisers (upper bounds). Best floor on (u1,.60): s₀=.56 c=.2157.
   - Under P1, IT-GAP reduces to finite n=2 (49 vars; Δ₂≥.18 on [u1,.60]) + n=1; missing amplifier is log-concavity (or interval hypothesis).

## 1. Where this leaves the attack

- **Retire:** the out-of-Z_n ε-column; X-column; the false IT-GAP implication; the {33,34} n=3 integrality question; the O(C7) lead (already near 3.5).
- **Live after Phase 1:**
  1. **Bias-conditioned θ stability.** Clean separator (θ-face max .500 vs optima .71–.77) and a non-vacuous d2 bound 10.535 (10.685 max). But bias is multiplicative ⇒ a Bias-Dichotomy can only be at rate→θ. Could a rate→θ stability argument combine with the bias-conditioned SDP? Not a proof yet; d3 bias-only fails.
  2. **Entropy-gap (IT-GAP) / log-concavity of m_n(s).** Repaired implication; missing: prove log-concavity or an interval/integrated Δ lower bound (n=2 finite as center under P1).
  3. **D_pc / count-vector arithmetic.** D_pc(7,2)=10 proved; n=3 D_int ∈{35,36} (tooth ≤1); D_pc(7,3) unknown; all-n integrality argument absent.
  4. θ-rank (AG-1); topology invariant; mixed-LM (L_int); char-7 M2; weighted pentagon; α(U_lowe_K6) 367..370.
- **No corridor move.** Phase 1 sharpened/retired leads and corrected the record. The two cleanest surviving structures are **bias** and **entropy-gap**, both conditional and neither close to a proof.
