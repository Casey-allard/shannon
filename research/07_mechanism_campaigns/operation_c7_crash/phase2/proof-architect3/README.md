# OPERATION C₇ CRASH — Phase 2 · seat `proof-architect3` (task-52)

**Date** 2026-12-16 · **Anchor** origin/main `01cd173` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase2/proof-architect3/README.md`
**Read:** PHASE2_BRIEF, PHASE0_SYNTHESIS, PHASE1_SYNTHESIS, phase0/proof-architect2, phase1/{bias-sdp,idel-higher,rigidity-bound,itgap-proof}; Phase-2: entropy-mechanism, bias-mechanism, arithmetic-mechanism, rigidity-mechanism, red-team3 READMEs (§5).
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954. Tags [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. One screen (what this seat adds)

1. **Closure ledger (§1)**: every live lead is one exact quantified obligation + one named missing lemma, in the S/W/D/R (+A) normal form. Only S, D, W, A can terminate a proof. A synthesis matrix marks untried compositions.
2. **New proof template (§2)**: the *amplification normal form* (base family; finite certificate; limit functional; amplifier; margin). Every lane has a base object and a limit functional; the amplifier is always a ∀n statement, and only Fekete/AG-1 bookkeeping is proved.
3. **New facts / corrections** (all checked on wick):
   - **Bias multiplicativity is FALSE for the bias used in the census.** For M_all(C)=max_{ℓ≠0}|Ŝ_C(ℓ)|/|C|: **M_all(C×D)=max(M_all(C),M_all(D))**. For the *primitive* bias M_prim(C)=max_{ℓ_i≠0∀i}|Ŝ_C(ℓ)|/|C|: **M_prim(C×D)=M_prim(C)M_prim(D)**. Both [Proved]; checked: d=2 optimum C has M_all=M_prim=.711521; C×C has M_all=.711521, M_prim=.506262. So Phase 1 conflated the two; 'powers become unbiased' is true only for M_prim [Refuted for M_all]. Max-multiplicativity makes {M_all≥δ} product-closed ⇒ **Θ_δ:=lim_n (max{|C|:M_all(C)≥δ})^{1/n} exists** (Fekete) and **Θ=sup_{δ>0}Θ_δ** [Proved]. The bias programme is exactly two all-n obligations BU_δ + BD_δ; neither exists.
   - **The 'bias separator' is n=2-only; d=3 kills it both ways [Numerical].** θ-face max diag bias: n=1 =0 (diag forced to 1/7, entries in [.142810,.142904]); n=2=.50054; **n=3=.7435 (SCS) / .7534 (CLARABEL) at (2,2,3)**, .7353 at (2,3,3) — above the chiral 33-code's .7077. Independently verified: valid size-33 codes in C₇³ exist with M_all=.5459598 and .7657292, both top orbit (1,1,3)-type (bias-mechanism SA witnesses; 0 bad pairs; FFT bias reproduced). So d=3 optima span at least [.546,.766] — the θ-face value lies inside. Bias-Dichotomy (near-extremal ⇒ bias≥δ) has no d=3 support (a 33-code has bias .546).
   - d=2 θ-face separation (.50054 vs all 980 optima in .7115–.7741) remains an exhaustive n=2 fact only.
4. **Closest to a proof: IT-GAP** (§4 C2): R30-1 is an exact all-n identity and its implication is proved; the missing amplifier is LC (∀n: s↦ln m_n(s) concave on [u1,.60]). Next: θ-rank (one missing degree theorem, no candidate). Bias now has two all-n gaps and a d=3 defect; arithmetic has only a finite n=2 gap; the R-column is dead except for the n=2 bias coincidence. entropy-mechanism has since proved LC₂ exactly on the two rational KKT phases (SymPy Sturm) and Δ≥η/n≥.14164 for n≤4; remaining gaps: global optimality of the n=2 branch (DNN fails, t*=2.405e−3), LC n≥3 / P1, SP.

## 1. Closure ledger after Phase 1 (S/W/D/R + A)

Only five quantifier shapes can end a proof:
- **S (sequence)** ∃c>0 ∀n: U_n ≤ (θ−c)^n, U_n≥α_n (equiv. limsup U_n^{1/n}<θ).
- **D (θ-rank)** ∃T: τ(C₇ⁿ)≤T infinitely often AND L_T<θ (AG-1 ⇒ Θ=L_T); [or ∃T: τ≤T ∀n and L_T=θ ∀T ⇒ Θ=θ].
- **W (witness)** a finite object f with proved f(C₇)<θ (a new spectral point).
- **R (rigidity)** (Θ=θ) ⇒ stability ⇒ forbidden statistic ⇒ contradiction.
- **A (achievability)** ∀ε ∃n: α(C₇ⁿ) ≥ (θ−ε)^n (proves Θ=θ; the upper bound θ is known).
**I (identity)** and **F (finite datum)** never terminate a path. Proved transfer devices: Fekete supermultiplicativity (α, D_int, Las_T, Θ_δ); the R30-1 identity; AG-1.

| lane | exact obligation (quantifiers) | shape | amplifier status | missing lemma (literal) |
|---|---|---|---|---|
| IT-GAP | ∃s0>u1,c>0 ∀n∀s∈[u1,s0]: Δ_n(s)≥c (or LC+SP) | S | R30-1 + (P1)–(P3) [Proved] | **LC**: ∀n, s↦ln m_n(s) concave on [u1,.60] (sufficient; [u1,1] stronger); or interval IT-GAP |
| bias BU | ∃δ>0: Θ_δ≤θ−c | S | Θ_δ Fekete [Proved] | **BU_δ**: all-n bias-conditioned bound (only d=2 10.6849; d=3 orbit-conditional 36.24) |
| bias BD | ∃δ,c>0 ∀n∀C: M_all(C)<δ ⇒ |C|≤(θ−c)^n | S | — | **BD_δ**: rate-relative Bias-Dichotomy (n=2 exhaustive only) |
| θ-rank | ∃T: L_T<θ (⇒Θ<θ); or ∃T: τ≤T ∀n (+ L_T=θ ∀T ⇒ Θ=θ) | D | AG-1 [Proved] | **TR-B**: ∃T L_T<θ; or **TR-A**: n-uniform degree-T SOS |
| IDel | L_ID:=lim_n D_int(7,n)^{1/n}<θ ⇔ ∃ε>0∀n D_int≤(θ−ε)^n | S | D_int supermult. ⇒ Fekete [Proved] | **L_INT**: no all-n integer inequality (n=2 gap; n=3 tooth ≤1) |
| R0/ε (R) | — | R | retired Phase 1 | none (identity-only LP exact: ε=0 achieves θⁿ) |
| flat extension | — | R | defect non-canonical | killed (Phase 1) |
| bias separator (R) | (Θ=θ)⇒near-extremal C_n⇒stability⇒contradiction | R | d=2 only; **fails d=3 both ways** | stability/integrality inverse theorem; n-uniform separator |
| θ-ceiling | L_T=θ ∀T | hypothesis | not a theorem (d≤4 numerical is another family) | — |
| spectral point | ∃f(C₇)<θ | W | — | Li O(C₇)≤4 only live (numerical 3.5) |
| construction | ∀ε∃n α_n≥(θ−ε)^n | A | — | none (best rate 3.25884) |

**Synthesis matrix (method × closure; * = untried composition):**
- bias × IT-GAP*: the recorded IT-GAP minimisers are strongly biased — I computed M_all=.554958 (n=1,u1), .591009 (n=2,u1), .638763 (n=2,.60). A *bias-conditioned* entropy gap (prove Δ_n≥c only for M≥δ, where the minimiser sits) is untried; at n=2 it is a 49-var problem.
- bias × arithmetic*: N̂(ξ)=|z(ξ)|² is an algebraic integer and M_all=max_ξ N̂(ξ)/M². Count-vector/Galois realisability of a biased profile is untried.
- θ-rank × bias*: is there a rank–bias tradeoff on the θ-face? (rank-9 d=2 point has bias 0; the max-bias face point's rank unknown.) Untried.
- entropy × stat-mech: Λ_n(s)=E_q[d_H]/n is the order parameter; LC ⇔ sΛ′≤Λ (downward jumps allowed; n=1 has one at s≈.618 and is log-concave). No phase-transition proof exists.
- bias × local limits: `rigidity-mechanism` R-2 block-Marton cap (β_k=sup on P_k); β₂=.50054, β₃≤.7435, β^aff₃=1.0 — the only all-n-shaped bias route; localization unproved (§5).
- homology/Hodge, number-theory heights, representation theory: matrices clean, no closure shape.

## 2. New proof template: the amplification normal form (ANF)

A *mechanism* is a 5-tuple (B; C; L; A; ε): **B** base family {B_n}; **C** a finite certificate with margin; **L** the limit functional and why it exists; **A** the **amplifier** — the ∀n statement that removes n; **ε** the margin. Writing only (B,C) is an invariant, not a mechanism (proof-architect2 §4). Audit = name A and its letter. The amplifier slot is always a ∀n lemma of one of four shapes: concavity/interpolation (LC), uniform degree (TR), all-n statistic bound (BU/BD), all-n integer inequality (L_INT).

**Master implication diagram**
```
                       Θ<θ
        ┌───────────────┼──────────────────┬─────────────────┐
      S │               D │                  W │               R │
  all-n bound      θ-rank dichotomy      finite witness     contradiction
  (Fekete / LC)    AG-1: τ≤T i.o.⇒Θ=L_T   f(C7)<θ           (Θ=θ)⇒P⇒¬P
        │               │                  │                 │
  IT-GAP / bias /  TR-B: L_T<θ, or     Li O(C7)        stability/integrality
  IDel             TR-A: τ≤T ∀n          (only live)     inverse theorem (none)
                                              A: construction α_n≥(θ−ε)^n ⇒ Θ=θ
```
**The two-obligation (statistic) lemma.** For any statistic σ(C) and threshold δ:
  Θ<θ ⇔ ∃δ,c>0: [∀n∀C: σ(C)≥δ ⇒ |C|≤(θ−c)^n] AND [∀n∀C: σ(C)<δ ⇒ |C|≤(θ−c)^n].
The first is an all-n upper bound; the second a rate-relative dichotomy ('near-extremals are σ-large'). This is the precise form of proof-architect2's two-column rule. The n=2 bias facts supply only the d=2 slices of both. Any σ-lane needs both; neither alone suffices (Θ=sup_δ Θ_δ).

**Quantifier dictionary.** θ=3.3176672073940954, u1=1/(2cos(π/7))=.5549581320873712, θ=7/(1+2u1). W_s=I+sA(C₇); m_n(s)=min_{p∈Δ(Z₇ⁿ)} pᵀW_s^{⊗n}p; Λ_n(s)=(s/n)m_n′(s)/m_n(s); Δ_n(s)=min_{p∈argmin m_n(s)}(H(p)+ln m_n(s))/n; α_n=α(C₇ⁿ); Θ_δ as §0; D_int, D_pc as Phase 1; τ(n)=θ-rank; L_T=lim_n Las_T(C₇ⁿ)^{1/n}; L₁=θ, L_T↓L_∞≥Θ.
**R30-1 [Proved]**: (1/n)lnα_n = lnθ − ∫_{u1}^{1}Λ_n(s)ds/s. **(P1)** interval IT-GAP⇒Θ<θ; **(P2)** integrated⇒Θ<θ; **(P3)** single point + LC ⇒ Θ≤θe^{−F_{s0}^{−1}(c)(1−u1/s0)}. **(AG-1) [Proved]**: τ(n)≤T i.o. ⇒ Θ=L_T.

## 3. Audits (claimed equivalences, corrections)

A1 [Refuted/Proved] Bias multiplicativity. For M_all: M_all(C×D)=max(M_all(C),M_all(D)) (characters with η=0 give |Ŝ_C(ℓ)|/|C|; mixed terms multiply, ≤ max). For M_prim: product law holds. Verified: d=2 optimum M_all=M_prim=.711521; C×C M_all=.711521, M_prim=.506262; 367-code M_all=.664907, M_prim=.536696. Consequence: only M_prim powers are unbiased; the 'unbiased near-optimal families' argument [Refuted].
A2 [Numerical] Bias separator is not n-uniform: n=1 0; n=2 .50054; n=3 .7435–.7534 (> 33-code .7077). At d=2 all-orbit BC(M≥.7115)=10.6849<θ² (orbit-(1,3) 10.5354). At d=3 orbit (1,1,3) separates (36.24<θ³) but (2,2,3),(2,3,3) are blind (BC=θ³). Additionally, valid 33-codes have M_all .54596 / .76573 (top orbit (1,1,3)-type) — optimal bias is not bounded below at d=3. Separator needs orbit + integrality input, not stability.
A3 [Proved] M_all(C)>0 for every nonempty independent C (else all nonzero Fourier coeffs vanish ⇒ indicator constant ⇒ C=Z₇ⁿ, not independent) ⇒ Θ=sup_{δ>0}Θ_δ.
A4 [Proved] D_int, D_int^≥ are ⊠-supermultiplicative: N_{C×D}=N_C⊗N_D preserves N(0)=M, N=0 on B\{0}, symmetry, N≤M, sum=M² (or ≥), N̂≥0; so L_ID exists. D_pc is also ⊠-supermultiplicative (arithmetic-mechanism; A13) and not submultiplicative, so L_pc exists.
A5 [Proved] AG-1 needs 'infinitely often' (not ∀n); L_T=lim=sup_n. 'Any Θ<θ proof forces τ(n)→∞' needs the Lasserre ceiling L_T=θ∀T (unproved).
A6 'BC_diag d=2 =10.5354' is orbit-(1,3), phase-0 conditional; the unconditional (M_all≥.7115, all orbits/phases) number is 10.6849. Both SDP numerics (CLARABEL; phase scans 3–15 points, interior maxima not certified).
A7 [Proved] (P1)–(P3) correct as quantified, with Δ_n = worst case over minimisers. A single-point bound alone is not enough without LC.
A8 [Numerical] θ-face bias: d=1 (mine, CLARABEL; max ≤1.2e−4; diag forced to 1/7), d=2 .50054 (bias-sdp), d=3 .743510/.75344 (SCS/CLARABEL), .735304, .643811, .636634, .508416 for (2,2,3),(2,3,3),(1,2,3),(1,3,3),(1,1,3) (d3_face_max_diag.json; SCS value relaxed 1e−6). d=3 indicative, not certified.
A9 [Proved] calibration for any bias bound: C₅² has a θ-tight code with M=1 (e.g. {(x,2x)}), so Θ_δ(C₅)=√5 for all δ≤1. Any BU that overkills it is wrong.
A10 [Numerical] 'θ-face max bias d=2 .50054 vs optima .7115–.7741' is an exhaustive n=2 fact (980 optima), not a theorem about n→∞; contradicted at n=3 (A2).
A11 [Proved] R30-1's consequence 'any single identity cannot contradict Θ=θ' (rigidity-mechanism §1): every (E1)–(E8) is O(δ_n)→0. The R-column needs a uniformly positive deficit, not an identity.
A12 [Proved, bias-mechanism B2] No scalar bias price: if |C|≤θⁿg(M_prim(C)) for all independent C with inf_{M>0}g>0, then applying to C^{×k} gives |C|^{1/n}≤θg(M_prim(C)^k)^{1/(kn)}≤θg₀^{1/(kn)}→θ. Hence a constant-factor bias bound cannot imply Θ<θ; one needs an exponential-in-n price or Θ_δ<θ.
A13 [Proved, arithmetic-mechanism] D_pc is ⊠-supermultiplicative (count-vector convolution), Fekete ⇒ L_pc:=lim D_pc^{1/n}=sup exists ∈[Θ,θ]; D_pc is NOT submultiplicative (10>3²), so no upper-bound amplification. At n=3 every scalar trace/positivity and 456-facet conv(T) relaxation is θ-tight ⇒ D_pc(7,3)∈{33,…,36} open; D_int(7,3)∈{35,36}; L_pc is a supermultiplicative (not spectral) point.
A14 [Numerical] θ-face max bias is tolerance-dependent: exact θ² → .50000; slice θ²−1e−7 → .50054; θ²−1e−5 → .50544 (red-team3). Quote tolerance; the .50054-vs-.7115 contrast is a point on a smooth price curve, not an equality cliff — I retract the word 'separator'.

## 4. Mechanism cards (4)

### C1 — Bias–rate spectral pair (bias)
**Exact claim.** Θ_δ:=lim_n (max{|C|^{1/n}: C⊂Z₇ⁿ indep., M_all(C)≥δ})^{1/n} exists [Proved, §0-A1]. Bias mechanism: (BU_δ) Θ_δ≤θ−c and (BD_δ) M_all(C)<δ⇒|C|≤(θ−c)^n for some δ,c>0 ⇒ Θ≤θ−c.
**Old no-go broken.** (i) 'bias is multiplicative ⇒ bias dies under powers' (refuted; max-multiplicativity makes {M_all≥δ} product-closed ⇒ Θ_δ is a spectral point); (ii) treating the θ-face bias gap as an n-uniform separator (fails d=3).
**Why a mechanism.** An exact product law turns one-parameter constrained capacities into Fekete limits; the two-obligation lemma is a complete proof architecture.
**Nearest prior.** Fourier bias in additive combinatorics; bias-separator Phase 1; BC SDP; Lovász theta; asymptotic spectrum (Zuiddam).
**Path to Θ.** BU+BD at one δ ⇒ Θ≤θ−c.
**First test.** d=3: certify θ-face max bias (β₃=.7435–.7534); compute BC_diag for (2,2,3) at δ>.7534; census of 33-code biases (min .546, max .766 so far — is there a code with M→0?). Then all-n BU: is there an n-uniform bias-conditioned SDP/type-LP?
**Kill criterion.** Θ_δ=θ ∀δ (codes of rate→θ with M_all≥δ exist); or BD fails (M_all→0 family at rate→θ).
**Status.** No all-n BU or BD; d=2 only. [Idea]/[Numerical]

### C2 — IT-GAP via log-concavity of the thermal curve (entropy-gap) — **CLOSEST TO A PROOF**
**Exact claim.** (LC_n) ∀n: s↦ln m_n(s) concave on [u1,.60] (⇔ s↦Λ_n(s)/s nonincreasing a.e.; [u1,1] is stronger than needed); (SP) ∃s0∈(u1,.60),c>0: Δ_n(s0)≥c ∀n. Then Θ≤θ exp(−F_{s0}^{−1}(c)(1−u1/s0))<θ [Proved (P3)]. Alternative: (ITGAP) ∃s0,c>0 ∀n∀s∈[u1,s0]: Δ_n(s)≥c ⇒ Θ<θ [Proved (P1)].
**Old no-go broken.** A thermodynamic identity, not a relaxation: a finite-n entropy gap + concavity in the coupling s is an amplifier no conic hierarchy has.
**Why a mechanism.** R30-1 is exact for all n and the implication is proved; LC is the single missing analytic lemma.
**Nearest prior.** R30-1; Lovász theta edge-weight interpolation; log-concavity of independence polynomials (claw-free); Gibbs/KKT envelope arguments.
**Path to Θ.** Conditional on Δ_n(.60)≥.1815 ∀n: Λ_n(.60)≥.04189, I_n≥.003145, Θ≤3.3073; interval version ≤3.3067.
**First test.** (i) LC₂: done by entropy-mechanism on both rational KKT phases (SymPy Sturm; s*=.563546176); fixed-p log-concavity fails (my numerator 2c0c2−c1²−2c1c2s−2c2²s²=+4.35e−4; their Var−E=+.01622), so an envelope/KKT argument was mandatory; (ii) LC counterexamples n=4–6 (T7); (iii) certify Δ₂(s)≥.18 on [u1,.60] by interval arithmetic and η₂≥.14164 (EM-1; SP under P1), plus global optimality of the n=2 branch (DNN fails t*=2.405e−3); (iv) test P1 at n=7–8.
**Kill criterion.** LC counterexample; or Δ_n(s)→0 along n; or P1 fails with no alternate SP proof.
**Status.** Implications proved; LC₂ exact on the n=2 branch, LC n≥3/P1 open (n≤6 KKT), SP: Δ₂ strictly decreasing .224005→.181535 (exact on branch) ⇒ c=.1815; η-bound gives c=.14164 for n≤4. **What remains literally**: (A) global optimality of the n=2 phase branch; (B) P1 (or LC for all n) + interval Δ₂≥.18; (C) SP for n≥5. [Proved structure + Numerical support]

### C3 — θ-rank: a uniform-degree Positivstellensatz (θ-rank)
**Exact claim.** (TR-A) ∃T ∀n: τ(C₇ⁿ)≤T — equivalently one n-uniform degree-T SOS identity for STAB(C₇ⁿ); then if L_T=θ ∀T, Θ=θ. (TR-B) ∃T: L_T<θ ⇒ Θ<θ. Also [Proved] any Θ<θ proof forces τ(n)→∞ (given the ceiling).
**Old no-go broken.** Lasserre level as n-dependent resource τ(n), not a fixed finite level.
**Nearest prior.** Gouveia–Parrilo–Thomas theta bodies (odd cycle τ=2); Lasserre; AG-1 (Step 23).
**Path to Θ.** AG-1 (proved): τ(n)≤T i.o. ⇒ Θ=L_T. TR-B gives Θ<θ; TR-A + ceiling gives Θ=θ.
**First test.** τ(3) (level-3 C₇³, 15,444 states), Las₂(C₇⁵) to sharpen L₂∈[3.2721,θ]; can the θ-optimal moment functional fail flat extension uniformly?
**Kill criterion.** L_T=θ ∀T (ceiling) kills TR-B; any uniform degree theorem must reproduce C₅ (τ=2) and G₂₇ (τ≤2).
**Status.** Only D-schema; no candidate degree theorem. [Idea]

### C4 — Count-vector arithmetic (IDel/D_pc)
**Exact claim.** ∃ε>0 ∀n: D_int(7,n)≤(θ−ε)^n (⇔ L_ID<θ; exists [Proved]).
**Old no-go broken.** Integrality (count-vector realisability), invisible to convex hierarchies; D_pc(7,2)=10 proved.
**Why a mechanism.** L_ID is a Fekete limit; D_int is ⊠-supermultiplicative.
**Nearest prior.** Delsarte; integral Delsarte (Step 23); D_pc; Chvátal–Gomory.
**Path to Θ.** Θ≤L_ID; L_ID<θ ⇒ Θ<θ.
**First test.** D_int(7,3) 35 vs 36; D_pc(7,3); an all-n rounding inequality.
**Kill criterion.** D_int(7,3)=36=⌊θ³⌋ and no gap at d=4 → n=2 gap is a finite artifact.
**Status.** No all-n mechanism; n=3 tooth ≤1. [Numerical]

## 5. Fusion / adversarial attack (peer memos read: entropy-mechanism, bias-mechanism, arithmetic-mechanism, rigidity-mechanism, red-team3)

**Agreements / cross-checks.** All five peers confirm the M_all-vs-M_prim correction and the d3 θ-face values (.7435 SCS / .7534 CLARABEL at (2,2,3)); bias-mechanism's SA and my FFT recheck give valid 33-codes with M_all∈[.54596,.76573] (all saved top type (3,1,1)). red-team3: the θ-face max is tolerance-dependent (exact θ²: .50000; .50054 on the θ²−1e−7 slice; .50544 at θ²−1e−5): I retract 'separator' and quote tolerances; the θ-face/bias contrast is a smooth price curve (max bias .465/.553/.630/.712/.827 at value 10.9/10.8/10.6849/10.5354/10). bias-mechanism B2 [Proved, A12]: constant-factor bias prices are asymptotically vacuous (apply to C^{×k}); only an exponential price or Θ_δ<θ closes. arithmetic-mechanism [Proved, A13]: D_pc is ⊠-supermultiplicative (L_pc exists) and NOT submultiplicative; at n=3 every scalar/trace/positivity/456-facet conv(T) relaxation is θ-tight ⇒ D_pc(7,3)∈{33,…,36} open, D_int(7,3)∈{35,36}; its small-k count-vector hierarchy τ_arith is a second D-schema (Idea only).
**Entropy-mechanism advances (adopted).** (i) EM-1: Δ_n(s)≥−(1/n)ln(1−η_n)≥η_n/n for every minimiser, η_n=1−‖p‖₂²/m_n(s) (exact KKT form), min .14164 on the n≤4 grid ⇒ conditional interval IT-GAP ⇒ Θ≤3.30981. (ii) EM-2: n=2 log-concavity exact on both rational KKT phases (SymPy Sturm; s*=.563546176); LC holds on [u1,.60]; P1 block saturation KKT at n=6. (iii) EM-3: the n=2 rational-branch certificate (global optimality [Numerical]; DNN fails t*=2.405e−3) + P1 is the finite all-n amplifier. (iv) EM-4 = my F1.
**Hostile audit of peers.** rigidity R-1 (D=o(δ)) is confounded by δ (d6/d7 δ=.168 vs d3–5 .087–.109; D/δ non-monotone .77,.63,.67; single witnesses; within d2 D∈[.109,.115]) → [Conjecture, weak]; accepted. R-2 localization unproved, likely false for spread characters, β_k may→1; R-3 Galois floor θ^{−O(n)}; R-4 checklist only. bias B1/B2 = my C1; no H1 engine (stability gives bias upper bounds; θ-face has bias-0 optima); observed-orbit BC relative deficit .043→.0075 (d2→d3) means H2 needs an exponential price; B4 level-count coupling negative; B5 density increment absent. arithmetic MC-1/2: n=3 tooth gone, L_pc may be θ; MC-3 rests on an n=2 coincidence. red-team3 T6 (BC at d=3, δ=.54596, 19 orbits) and T7 (n=5 LC/minimiser) are the right next falsifiers; T7 = my C2 test (ii).
**Attacks on me (accepted).** (a) 'LC = no first-order transition' is wrong: LC ⇔ sΛ′≤Λ; downward Λ jumps are allowed (n=1 has one at s≈.618 and is log-concave) — fixed in §1. (b) LC is needed only on [u1,.60], where margins are large (slope 0.70→0.50), not [u1,1] (margin −1.7e−3 at .9). (c) F1 bias-conditioned IT-GAP must be restricted to minimiser/KKT laws: independent-set laws have bias 1 and Δ=0, so the unconditional statement is false. (d) my fixed-p quadratic-coefficient witness is the degree-2 instance of Var_{q_s}(h)−E_{q_s}[h]=+.01622; the general criterion is (log m_n)″=(Var−E)/s²−gᵀH^{−1}g/m_n.
**Fusion proposals (updated).** (F1) bias-conditioned IT-GAP on the KKT locus: whenever Δ_n(s)<c, must the minimiser have M_all≥δ? finite at n=2; the minimiser's 4-fold (1,3) bias .591→.639 supports it. (F2) amplifier-sharing: name the proved all-n structure (local limits E5, R30-1, Fekete) a mechanism reuses. (F3) pair D=o(δ) with a positive-deficit obstruction for W_n-supported Boolean spectra. (F4) θ-rank × bias: rank of the θ-face max-bias point (rank-9 d2 optimum has bias 0). (F5) arithmetic × bias: add |z(ℓ)|/M≥δ to D_pc at n=3. (F6) EM-1's η_n + P1: prove η₂≥.14164 on the n=2 KKT locus (interval arithmetic) and extend η-block additivity; gives the log-free conditional Θ≤3.30981.

## 6. If I could make one bet...
I would bet the first true statement that moves the corridor is an entropy-gap statement, not an SDP: IT-GAP is the only lane with an exact all-n identity (R30-1) already proved, a proved implication, and a missing analytic lemma (LC) about a 7-state thermal system with numerical support and no counterexample. Concretely: prove LC₂ by KKT/envelope, and look for a conditioning argument (bias-conditioned Δ) that survives n→∞. My confidence that this specific course reaches Θ is low (~15–20%); my confidence that any of the five current lanes is 'one lemma from a proof' is lower still except for IT-GAP. The structural bet: the wall needs a genuinely new amplifier (concavity/interpolation or an integrality inverse theorem), not another inequality.

## 7. Files, reproduction, honest negatives
- Seat dir: this README only. Probes ran in /tmp on wick: n=1 θ-face bias (pa3_n1bias.py; CLARABEL; max diag bias ≤1.2e−4; diag entries [.142810,.142904]); bias×product (pa3_biascheck2.py: M_all(C×C)=.711521164370856); n=2 IT-GAP minimiser quadratic coeffs (pa3_quad.py: numerator +4.35e−4); bias of IT-GAP minimisers (pa3_minbias.py); d3 33-code witness verification (pa3_d3check.py: 0 bad pairs; FFT bias .765729/.545960); primitive/all bias (pa3_prim.py); log-concavity check for 30 random 5-vertex n=2 graphs (30/30, 12-pt grid; consistent only).
- Sources: phase1/* READMEs, PHASE1_SYNTHESIS; d3_face_max_diag.json; d3_bc_allorbits_07077.json; face_max_diag_allorbits_d2.json; phase2/bias-mechanism/d3_33code_sa_results.json; phase2/rigidity-mechanism/README.md.
- Honest negatives: (i) bias multiplicativity error (mine to report); (ii) θ-face bias separator dies at d=3; (iii) no new implication from the bias lane to a proof; (iv) no LC proof; (v) no new spectral point or construction; (vi) R-1 evidence is confounded by δ (my attack).
- Dead ends confirmed: R0 ε-column; flat extension defect; θ-ceiling (fixed-level); homology; Li O near 3.5.
- Calibration: consistent with C₅ (θ=√5; C₅² code bias 1) and G₂₇ (α=6, θ=9).
- Peer memos: five read in full at 22:18-22:19 ET (entropy-mechanism, bias-mechanism, arithmetic-mechanism, rigidity-mechanism, red-team3); wild-mechanism and fresh-eyes2 had not posted; lead runs the dedicated fusion pass.
