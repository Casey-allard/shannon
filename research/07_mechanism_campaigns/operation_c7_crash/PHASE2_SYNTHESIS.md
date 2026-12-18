# OPERATION C₇ CRASH — PHASE 2 SYNTHESIS: THE MECHANISM HUNT

**Date:** 2026-12-16 ~22:28 ET · **Anchor:** origin/main 01cd173 · **Seats:** bias-mechanism, entropy-mechanism, arithmetic-mechanism, rigidity-mechanism, wild-mechanism, proof-architect3, red-team3, fresh-eyes2.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. Corrections adopted from Phase 2 (again audit matters)

1. **Bias multiplicativity [REFUTED].** For the census bias M_all(C)=max_{ℓ≠0}|p̂_C(ℓ)|, M_all(C×D)=max(M_all(C),M_all(D)) (not the product); only the primitive bias M_prim (all coords nonzero) multiplies. Verified M_all(C)=.71152116, M_all(C×C)=.71152116, M_prim(C×C)=.50626237. ⇒ {M_all≥δ} is product-closed; Θ_δ:=lim_n max{|C|^{1/n}:M_all≥δ} exists (Fekete) and Θ=sup_δ Θ_δ. The Phase-1 “powers become unbiased” argument is void.
2. **The θ-face bias “separator” is a smooth price curve, not a cliff, and is n=2-only.** Max bias over ⟨J,X⟩≥t: .50000 at exact θ², .50054 at θ²−1e−7, .50544 at θ²−1e−5, .53684 at θ²−1e−3, .56415 at θ²−1e−2, .63762 at 10.9, .67302 at 10.8, .70188 at 10.6849, .73047 at 10.5354, .79831 at 10. d=3: θ-face max .7435 (SCS)/.7534 (CLARABEL) at (2,2,3); valid 33-codes span bias [.54596,.76573] (SA witnesses all top orbit (1,1,3)) ⇒ uniform Bias-Dichotomy false at d=3; threshold must be ≤.54596. T6 (d3 BC_diag at δ=.54596 over all 19 orbits) remains untested.
3. **Arithmetic:** D_pc is supermultiplicative (count-vector convolution), not submultiplicative: L_pc=lim D_pc(7,n)^{1/n}=sup_n D_pc^{1/n} ∈ [Θ,θ] exists; only L_pc<θ ⇒ Θ<θ. D_pc(7,3)∈{33,34,35,36} stays open; conv(T) LP and trace/positivity relaxations are θ-tight at n=3 (value 36). Only the 57-orbit integer CP-SAT can cut. (L_pc<θ ⇔ Θ<θ is false.)
4. **Other corrections:** H₂ entropy–energy bound is a Jensen consequence; fixed-p log-concavity is false; the n=2 log-concavity proof is branch-conditional on an uncertified global optimum (DNN gap t*=2.405e−3); D_pc Farkas dual residual .0142 not exact; bias-mechanism retracted .6605/.8223 33-code biases (faulty initialiser).
5. **New exact fact (fresh-eyes2):** θ has degree 3 (θ³+7θ²−49θ+49=0; conjugates 1.2741, −11.5918) ⇒ θⁿ∉Z ⇒ α_n<θⁿ for all n: Θ=θ can never be attained at finite n (contrast C5: α(C5²)=5=θ²). A finite witness can only prove Θ<θ.

## 1. Synthesis matrix after Phase 2

| method / object | what it gives | closure shape | missing | status |
|---|---|---|---|---|
| **IT-GAP / log-concavity** | interval Δ or LC+m(s) ⇒ Θ<θ; exact n=2 rational KKT phases (21→20 at s*=.5635461759667169), SymPy/Sturm LC on both; Δ₂ .224005→.181535; new bound Δ≥−(1/n)ln(1−η)≥η/n; min .14164 | S | global n=2 optimality (DNN gap 2.4e−3); P1 block saturation or LC for all n; SP n≥5 | **closest to a proof** |
| bias order parameter | bias-filtered θ SDP at d2 10.53544 (max 10.68493); Θ=sup_δ Θ_δ; two-obligation lemma; support-conditional θ 10.441033 (10.441 at all 140 (ℓ,profile) pairs); d2 support is cyclic interval 3 or 4 | S/W: BU_δ+BD_δ | d3 kills uniform BDC; θ-face price smooth; no all-n engine; support condensation fails at d3/d5 | not an engine |
| D_pc / count vectors | supermult Fekete L_pc; D_pc(7,2)=10; n3∈{33..36}; trace identity Tr(2N̂)=7Q−M², T≡−M² mod 7; μ(36)=2.891e−5 | S | L_pc<θ all-n; only 57-orbit CP-SAT could cut n3 | weak |
| θ-rank / Positivstellensatz | τ(C7ⁿ)≤T infinitely often ⇒ Θ=L_T; τ=(2,≥3,≥3,≥3); τ_arith idea | D | uniform τ bound or L_T<θ; only data | open |
| equality-case rigidity (R) | R0 identity; affine-hull bias cap; D=ε+2Σ_j p(3e_j); Galois-norm bias floor; local-limit θ-design A1–A8 | R | no stability theorem; all defects weak/vacuous; θ-face has bias-0 optima | weak |
| homology / Lefschetz | L_n(g)=χ(Ind(C7ⁿ)^g); H₃(Ind C7²)=3·1+5good+6bad; homology not in degree 3 (β1–3=0, odd≥5) | invariant only | no bound relation | no |
| mixed-LM (L_int) (E′ proved) | d7 cliff Ψ76≥4026.3 vs 3786.6 | S? | missing all-d UB | open |
| char-7 M2 | missing FracHaemersRep C7² | invariant | ... | open |
| Branch A / local-limit design | A1–A8 checklist; α_n<θⁿ always | A | no construction engine | open |

## 2. Mechanism cards surviving adversarial review

### M1 — IT-GAP via log-concavity (closest to a proof; the lead bet)
Claim: for every n, m_n(s) is log-concave on [u1,1] (or P1 block saturation holds, reducing to n=2), and Δ_n(s)≥c on [u1,s0]. Then Θ≤θ exp(−(1−u1/s0)F_{s0}^{−1}(c)). With the new H₂ bound c=.14164: Θ≤3.30981 (observed Δ .181535 → 3.30684; integrated .013203 → 3.30779).
Evidence: n=1 log-concavity proved; n=2 exact rational two-phase (support 21 on [u1,s*], 20 on [s*,.60], s*=.5635461759667169), exact LC via SymPy/Sturm on both phases; Δ₂ strictly decreasing .224005→.181535; P1 n=6 KKT (p₂⊗p₂⊗p₂, residual ≤1e−15, Hessian PSD); n=4 p₂⊗p₂; n=3 p₁⊗p₂.
Missing: (A) global optimality of the n=2 branch (DNN fails at .60, t*=2.405e−3; K1/copositive next gate); (B) P1 or LC for all n; (C) SP (single-point Δ lower bound) for n≥5.
First tests: certify the n=2 branch globally (K1 / copositive); prove P1 via KKT response; prove LC via the envelope–response identity (log m)″=(Var−E)/s²−gᵀH^{−1}g/m.
Kill: a graph/n where LC fails; a global Δ₂ below .18; failure at the n=2 global-optimality gate.

### M2 — bias phase diagram (after correction)
Θ=sup_δ Θ_δ with Θ_δ a Fekete limit; needs both BU_δ (bias-conditioned all-n bound <θ) and BD_δ (rate→θ forces bias≥δ). d3 kills uniform BD_δ; bias-conditioned θ loses at d3 unless orbit-conditioned (1,1,3): 36.2405 < θ³; support-conditional θ at d2 10.441033 < bias 10.53544. No engine for the character-inverse theorem; a scalar multiplicative biased spectral point is impossible.

### M3 — count-vector capacity L_pc
D_pc supermultiplicative, L_pc∈[Θ,θ]; D_pc(7,2)=10 exact; n=3 θ-tight in all scalar relaxations; only 57-orbit integer CP-SAT may cut. Arithmetic tooth at n=3 is ≤1. No all-n argument.

### M4 — θ-rank / uniform Positivstellensatz
τ(C7ⁿ)≤T infinitely often ⇒ Θ=L_T. Data τ=(2,≥3,≥3,≥3); needs a uniform θ-rank bound or L_T<θ. High-risk; no computation path yet.

### M5 — wild fusions
LC as a universal graph theorem; bias-conditioned entropy gap (minimiser bias .591→.639, same orbit (1,3)); support-conditional Lasserre-2 (bias/support-constrained degree-2 Lasserre; first test n=2: is Las₂+bias =10?); T6 d3 bias test.

## 3. The one-bet answer

**Bet: the closure comes from the log-concavity/entropy-gap mechanism.** It is the only lane where a concrete finite object (the 49-variable n=2 molecule, exact rational two-phase solution, exact LC) is already provably tied to an all-n implication, with only two named obligations left: certify the n=2 global optimum and extend P1/LC to all n. If that fails, the next bet is a new spectral point from θ-rank or a fresh mechanism — not more bias arithmetic (d3 killed the uniform bias dichotomy) and not count-vector arithmetic (tooth ≤1).

## 4. Next actions
1. M1: global n=2 certificate (K1/copositive) + P1/LC proof; SP for n=5; test the envelope–response identity.
2. T6: d3 BC_diag at δ=.54596 over all 19 orbits (cheapest untested bias test); support-conditional Las₂ at n=2.
3. Reopen θ-rank / uniform Positivstellensatz if M1 stalls.
4. Record every correction in the ledger; no corridor move.
