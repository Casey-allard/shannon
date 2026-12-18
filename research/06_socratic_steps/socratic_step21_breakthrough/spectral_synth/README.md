# Step 21 / Face I — spectral-point mechanism synthesis (task-11)

**Seat:** spectral-synth · **Date:** 2026-12-16 · **Status:** synthesis complete (no new theorem; 3 live candidate sheets + 1 framework sheet; all screens calibrated)
**Deliverable directory:** /home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/

**Files**
- *README.md* — this synthesis.
- *screen_candidates.py* — executable admissibility filter and candidate screen (all asserts pass).
- *results_screen.json* — numbers emitted by the script.
- *refs/* — new imports used here: 2610.20775 (Petz–Rényi continuum), 1903.01857 (Vrana), wz_survey (Wigderson–Zuiddam survey), with extracted text.
- Read-only inputs used: 00_BRIEF.md, 00_REVIEW/STATE_SYNTHESIS.md, 00_REVIEW/ATTACK_PLAN.md, Step-20 seat files, S29_A_TRACIAL_SPECTRUM.md, Stage 26 cycle-21 blackboard, STEP19_BLACKBOARD_SYNTHESIS.md, r3_literature_weighted_pentagon.md.

Tags: **[Proved]** (follows from a cited theorem or a short argument), **[Numerical]** (on-record measurement), **[Idea]** (candidate only), **[Refuted]** (screened out).

---

## 0. Bottom line

1. **The admissibility filter is written down and machine-checked** (*screen_candidates.py*, every assert passes). For a spectral point f ∈ Δ(𝒢) write x = f(C7), y = f(C7̄), c = f(C5). A point with x < ϑ must satisfy:
   - x ∈ [3.2588407547, ϑ), y ∈ (7/x, min(c, 7/3)], c ∈ [√5, 5/2];
   - hence y > θ(C7̄) = 2.1099163 and xy > 7: **a strict complement surplus** (the W32.3 triple crossing Δ(7/3) > 0);
   - if c = √5 (G1-tight), W32.3 also forces g_φ(5/2)=√5, g_φ(3)=3, g_φ(7/2)<ϑ, and g_φ(12/5)>2.143594 whenever x<3.265544;
   - at x=Θ_lo the window is y∈(2.148003, 2.236068]; at x=3.30 it is (2.121212, 2.236068]; at x=3.31 it is (2.114804, 2.236068];
   - no mean/interpolation of known points enters; a window point must be a genuinely new extreme point of the spectrum.
2. **New negative import [Proved].** The October-2026 Petz–Rényi continuum ϑ_α (Mghirbi–Douglas, arXiv:2610.20775) is a genuinely new continuum in the *entanglement-assisted* spectrum, **but** α ↦ ϑ_α is nondecreasing with ϑ_0=ϑ and ϑ ≤ ϑ_α ≤ α*. On C7: ϑ_α(C7) ∈ [ϑ(C7), α*(C7)=3.5]. **Every member is ≥ϑ(C7); none can enter the window.** The same one-line screen kills the other quantum/tracial/entropy candidates listed in §2.
3. **Three live candidate sheets (all [Idea], ordered by promise), plus one framework sheet:**
   - **S1 — weighted-pentagon fixed-type gap.** Prove C(C5,p*) < λ(C5,p*) for a non-uniform type (equivalently Θ_w(C5;p*) < ϑ_w(C5;p*)). This is the only recognised open core where the missing object is literally a *weighted spectral point*. Current best: 99.87% of ϑ_w at m=3; beating C23 needs 99.9893%.
   - **S2 — tracial asymptotic point.** The Tracial-NC root sequence (3.0000, 3.2096, 3.2786 at n=1,2,3) is still below ϑ; its Aitken extrapolation is 3.312577 ∈ [Θ,ϑ). n=4 is the first missing datum. If lim Tracial_NC(C7ⁿ)^{1/n} < ϑ then Θ < ϑ (no tracial duality needed).
   - **S3 — mixed Lovász–Motzkin proportional-rank family Θ_mix(θ).** Θ(C7) ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ and Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ; Θ(C7)<ϑ ⟺ ∃θ: Θ_mix(θ)<ϑ. The family is Wave-1..6 "virgin"; "is θ ↦ log Θ_mix(θ) affine?" was never asked; a transfer-matrix first test is cheap.
   - **S4 (framework only) — Vrana convex-corner/entropy functor.** A spectral point is equivalent to a family of convex corners C_f(G) satisfying (C1)–(C4) (Vrana Thm 5.10). No concrete new corner is proposed here; calibration filters and a trap are given.
4. **Screened out** (§2): Rényi continuum; O_p (locks at 3.5 on C7); tracial Schatten-Lp (→ϑ); tracial Haemers (3.5); Vrana log-convex interpolation (geometric mean at vertex-transitive C7); Körner graph entropy (α*=3.5); tensor/support/quantum functionals (≥H_f=3.5); zerosumfree/permanent/Gurvits–Sinkhorn/ℓp→ℓq; chromatic bridge (restatement); spectral-consistency LP; catalysis (cancels); directed spectrum (retracts); list/immersion variants (no multiplicative parameter known).
5. **What remains:** this seat finds no new point and proves no new bound. The three sheets have disjoint, cheap first tests (S1 type-LP on the weighted pentagon; S2 Tracial-NC at n=4; S3 d=4..6 mixed-kernel values + affineness). S1 is the only one attacking a recognised open core; S2 is the cheapest to move from existing data; S3 is the most untouched.

---

## 1. Admissibility calculus (what ANY window point must satisfy)

### 1.1 Setting, notation, citations

- Δ(𝒢): functions f on finite graphs with f(G⊔H)=f(G)+f(H), f(G⊠H)=f(G)f(H), f(K1)=1, and monotone under the cohomomorphism order (Step 20 notation: G ≤ H iff there is a homomorphism Ḡ→H̄). Zuiddam: Θ(G)=min_{f∈Δ} f(G). [Proved, cited]
- Known points (Step 20, seat Ω R2.1): ϑ at (x,y)=(3.3176672, 2.1099163); fractional clique cover χ̄_f at (3.5, 7/3); fractional Haemers H_f^F at x=3.5 with y∈[2,7/3] (all characteristics); projective rank at x=3.5; Vrana's family between ϑ and χ̄_f. **Every known point has x ≥ ϑ.**
- Certified corridor: 3.2588407547461085 (audited C23 lower) < Θ(C7) ≤ ϑ(C7) = 3.3176672073940954; pure-kernel Lean floor 3.258840066218353.
- Constraints from Step 20 R2.0 (corrected window): xy ≥ 7 (from C7⊠C7̄ ⊇ K7), y ≤ χ̄_f(C7̄)=7/3, y ≤ f(C5) (C7→C5 is a cohomomorphism C7̄→C5), c=f(C5) ∈ [√5, 5/2].
- W32.3 (gen24 wild report, Thm W32.3(a)): for every spectral point, g_φ(r):=φ(K̄_r) is monotone nondecreasing on rational r≥2 with g_φ(k)=k (integers), g_φ(7/3)=y, g_φ(5/2)=c, g_φ(7/2)=x; g_ϑ(7/3)=θ(C7̄), g_ϑ(5/2)=√5, g_ϑ(3)=3, g_ϑ(7/2)=ϑ(C7). A G1-tight (c=√5) window point has the sign triple Δ(7/3)>0, Δ(5/2)=0, Δ(3)=0, Δ(7/2)<0, and if x<3.265544 also g_φ(12/5)>2.143594.
- No-mixture: a log-convex / probabilistic-refinement mean of known spectral points evaluates at a vertex-transitive graph to the geometric mean (Vrana log-convexity; Cycle 23 Prop B23.2), which is ≥ϑ here; so no interpolation of known points enters the window. [Proved]

### 1.2 Necessary conditions (the filter)

(F1) f(K_n)=n; f(G)≥α(G); x≥Θ ≥ 3.2588407547. The finite-power ladder x^n ≥ α(C7ⁿ) is automatic once x is above the audited floor (x=3.25884: x⁵=367.55>367, x¹⁰=135 090>134 753).
(F2) xy = f(C7⊠C7̄) ≥ α(C7⊠C7̄)=7.
(F3) y ≤ min(c, 7/3); c ∈ [√5, 5/2]; x ≤ χ̄_f(C7)=3.5.
(F4) **Window.** x<ϑ ⟹ y ∈ (7/x, min(c,7/3)]. Because x<ϑ, 7/x>7/ϑ=θ(C7̄): y is strictly above the Lovász value on C7̄. So a window point has strict complement surplus xy>7. It cannot be product-tight unless x=ϑ.
(F5) **G1-tight case** c=√5: y∈(7/x, √5], plus the W32.3 sign triple and the 12/5 bound. (If c>√5 the window is slightly wider; no triple crossing is forced. Do not assume G1-tight without proof.)
(F6) Monotone circular curve g_φ: all rational monotonicity constraints of W32.3 apply; e.g. g_φ(r)≤c for r≤5/2, g_φ(r)≥y for r≥7/3, etc.

### 1.3 The window (numbers from *screen_candidates.py*; G1-tight upper end y≤√5)

    x        y_min=7/x      y_max=min(c,7/3)=√5 (G1-tight)
    3.2588407547   2.148003      2.236068
    3.260          2.147239      2.236068
    3.265544       2.143594      2.236068
    3.270          2.140673      2.236068
    3.280          2.134146      2.236068
    3.300          2.121212      2.236068
    3.310          2.114804      2.236068
    3.317667       (2.109916)    2.236068   <- at x=ϑ the lower end touches θ(C7̄)

  For a non-tight c the upper end is min(c,7/3). The **shortest** gap to close: at x=3.30, y must exceed 2.121212 by 0.011296 over θ(C7̄)=2.109916; at x=3.25884 by 0.038087.

### 1.4 Calibration quartet for any candidate (mandatory before believing a drop)

- **G1 (C5):** must not over-kill C5: the candidate must give Θ(C5)=√5 (or at least c≥√5). Known points give 2.5 (χ̄_f, H_f) or 2.236 (ϑ); a G1-tight candidate must give exactly √5.
- **G27:** any new spectral point should give ≤7 on G27 (the fractional-Haemers point gives 7 < 9 = ϑ(G27)); a point giving >7 there is dominated on the testbed. (This is the W32.3 "escape fitting rank ≥3.5" criterion.)
- **W32.3:** the window and the triple crossing of §1.2 must hold (automatic for a true spectral point).
- **Null/ghost + R15 achievable-rate test:** the argument must fail at R=3.2588 (REVIEW_MASTER §6) and must not produce a drop on the null graphs.

---

## 2. Screening ledger (what is dead, what is screened out, and why)

### 2.1 New imports from the 2026 literature

**Petz–Rényi continuum ϑ_α (Mghirbi–Douglas, arXiv:2610.20775, 14 Oct 2026) — [Proved] screen, not a candidate.**
The paper defines ϑ_α(G) for α∈[0,2] by log ϑ_α(G)=inf max_x D_α(ρ_x‖σ) over compatible families (orthogonal supports). Theorem A: every ϑ_α is a point of the *entanglement-assisted* spectrum X(G,≤*). Prop 3.3: (i) ϑ_0=ϑ, ϑ_1=2C_min, ϑ_2=Σ; (ii) α↦ϑ_α is **nondecreasing**; (iii) ϑ ≤ ϑ_α ≤ α*. On C5 the family fills [√5,5/2]; on C7 it is contained in [ϑ(C7), α*(C7)=3.5] (α*(C7)=3.5 by the LP max Σv_i, v_i+v_{i+1}≤1, v≥0; dual edge weights 1/2). **All members ≥ϑ(C7); none can be in the window.** The sandwiched-Rényi family (Prop 3.5) is the same set after reparameterization. Verdict: genuine new continuum, no below-ϑ point; this closes the "quantum Rényi family" import as a candidate.

**Vrana (1903.01857) and the Wigderson–Zuiddam survey (2025) — machinery, not a candidate.** Vrana Thm 5.10: a spectral point ↔ a convex-corner functor C_f(G) satisfying (C1)–(C4) (see S4); log f(G,·) is the entropy H_{C_f(G)}. The survey's known-point list is exactly the list above; no other explicit spectral point is known.

### 2.2 Screened out (with exact obstruction)

- **Conic / constant-degree SDP / SOS / NPA / quantum-sound:** sealed (STATE_SYNTHESIS §3 family 1); not re-tested.
- **Linear rank, submodular, tensor-partition, projective rank, oblique idempotents, border minrank, PSD principal-minor, diagonal-sign-invariant seminorms, permanent/immanant:** sealed (§3 family 2).
- **Local / fixed-k / low-support / entropic / adaptive low-degree:** sealed (§3 family 3). The Q-Ψ pilot (another seat) closes the LP-strength variant.
- **Fourier / phase-blind / Galois / 2-adic:** sealed (§3 families 4,6; Step 19).
- **O_p (Yinan Li, all p; Stage 37 — also directed O_p):** O_p ∈ Δ_q; on odd cycles the family locks at the fractional clique cover. On C7: Γ_p ≤ 2 numerically for all tested p (Conj 37-C1: Γ_p(C_{2m+1}) ≤ 2 ⇔ O_p(C_{2m+1})=m+½), so O_p(C7) = 7/2 = 3.5 > ϑ; O_p(H27) ≤7<9 is real but not C7. [Numerical + conditional; Stage 37 "closed in practice"]. Not a window candidate.
- **Tracial Schatten-Lp valuations Φ_p^tr (Thm S29-A2.1):** ≥ϑ(G) for every vertex-transitive G and =ϑ at p=∞. [Proved]. **Tracial fractional Haemers / tracial vN Haemers H_f^{vN}:** ≥3.5 on C7 via the non-product submodular wall (Thm CS38-Submod-Wall; Kaplansky parallelogram). [Proved]. **Tracial-NPA_k fixed level:** ⊠-supermultiplicative, so no finite level decides — the limit is candidate S2. [Proved, Thm S29-A1.5].
- **Vrana log-convex (probabilistic-refinement) interpolation:** at a vertex-transitive graph the refinement-maximising P is uniform (Cycle 23 Prop B23.2), so the interpolant's value at C7 is the geometric mean of the endpoints' values ≥ϑ. Cannot enter the window. [Proved].
- **Körner graph entropy / complementary graph entropy:** H(G,U)=log(|V|/α) (C7: log 7/3); the OR-colouring dual max_P H(Gbar,P)=log α*(C7)=log 3.5; MKS edge-splitting, list channels and clique-cover duals all lock at α*=3.5 (Cycle 15, exact on C7, C7²). No point below ϑ. [Numerical].
- **Tensor pullbacks (clique-supported k-tensors, slice rank, Strassen support functionals, CVZ quantum functionals):** gen1 Thm 9: every T-fitting s-tensor functional is ≥H_f=3.5 on C7 (all s, b, r). Sealed. [Proved].
- **Zerosumfree semiring ranks, Boolean/tropical ranks, Gurvits–Sinkhorn, ℓp→ℓq, Hashimoto, p-Motzkin–Straus:** Wave-1..3 seals (Thms P4-2a..d, P4-W3.1..4). [Proved].
- **Chromatic bridge** lim_d χ(C7^d)^{1/d}=7/Θ: an equivalent restatement, no construction mechanism. [Proved]
- **Spectral-consistency LP** (pinned values on K̄_m and relations): gives only ≥ χ̄_f (Stage 38 S2). **Catalysis:** F(C7⊠H)/F(H)=F(C7) for every spectral point (Stage 38 S3). [Proved]
- **Directed/chiral spectrum:** directed O_p retracts to O_p on undirected graphs (Thm CS37-7); directed points on symmetric C7 do not beat known points. [Proved for the retraction; no new point known]
- **list-decoding / list-chromatic / immersion variants:** checked the record: no multiplicative parameter is known for these to be a spectral point; the only "immersion" object in the record is the C6 radius-2 immersion barrier (Stage 27 B11, local-observability, sealed). No sheet. **Θ*, Θ_q, Θ_NS:** all ≤ϑ; after 2610.20775 no known element of X(G,≤*) is <ϑ on C7 — a genuinely new quantum point would be needed and none is in sight. No sheet.
- **asymptotic spectrum distance / graph limits:** no explicit point construction; not pursued.

---

## 3. Candidate mechanism sheets

### S1 — Weighted-pentagon fixed-type gap (type-adaptive spectral point)  [Idea]

**Claim to be proved.** There is a full-support P ∈ int Δ(V(C5)) with C(C5,P) < λ(C5,P). Equivalently Θ_w(C5;p) < ϑ_w(C5;p) for that non-uniform weighting.

**Exact definition.** For P ∈ P(V(C5)) and ε↓0,
  C(C5,P) := lim_{ε↓0} lim_{n→∞} (1/n) log α( C5^{⊠n}[ T^n_ε(P) ] ),
where T^n_ε(P) is the set of words whose empirical type is ε-close to P; and Marton's bound
  λ(C5,P) := min_{(u,c) orthonormal representation of C5} Σ_i P_i log 1/⟨u_i,c⟩² .
Known: C ≤ λ; λ(C5,·) is the entropy w.r.t. the theta body TH(C5̄); λ(C5,P)+λ(C5̄,P)=H(P); max_P λ=log ϑ; C(C5,U)=λ(C5,U)=log√5 and this is the only known equality case. C(C5,P) is open for every non-uniform full-support P (Tuncel–Nayak–Koulgi–Rose 2009; Charpenay–Le Treust–Roumy 2023/2025).
**Gadget.** P* = C5[359,19,8,8,348], ϑ_w(P*)=367.58856 (5th root 3.25891023); α_w(P*^m)=367, 134753, 49475407 for m=1,2,3 (raw ratios to ϑ_w: 0.998399, 0.998636, 0.998699; to beat C23 at d=5 needs 99.9893%). [Numerical]
**Why this gives a spectral point.** By Vrana's G-join formula log Θ(C5[q]) = max_p [ C(C5,p)+Σ p_i log q_i ]. If C(C5,p*)<λ(C5,p*) then Θ_w(P*)<ϑ_w(P*), and the Step-19 pentagon sandwich (Thm D2: Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)) gives Θ(C7)<ϑ. Zuiddam then produces a point f ∈ Δ(𝒢) in the window; Vrana's refinement gives the type-adaptive function F(C5,·) that beats λ at p*. So the missing object of this route is literally a *weighted spectral point*.
**Why it is not sealed.** It is on the frontier list ("a non-uniform weighted-pentagon bound"); no seal family covers type-adaptive capacities: not conic/SDP/SOS (no degree), not rank, not local/low-support, not Fourier, not finite-certificate. No published sub-ϑ bound for any weighted odd cycle; Hu–Tamo–Shayevitz LP was checked on 7 weightings and equals ϑ_w (Proposition H: cannot separate); finite m≤4 null; short-cycle families cap ≤367.5164; HTS/ϑ* / minrk* all ≥ϑ_w. There is no hidden "already tried" result in the record.
**Calibration check.** (G1) at uniform P: C=λ=log√5 must hold; λ(C5,U)=log√5 is a hard check of any type-LP. (G27) any resulting spectral point must be ≤7 there (check it). (W32.3) the point lies in the window by §1.2; numbers in §1.3 are non-empty. (Null) the type-LP at uniform must reproduce log√5 exactly.
**Nearest prior art.** Step 19 Thm D2 and §4.6; r3_literature_weighted_pentagon.md; Marton 1993; Vrana 2021 Prop 4.1 / Def 3.8; Tuncel et al. 2009; Charpenay–Le Treust–Roumy 2023/2025; CKLMS 1990; Polak–Schrijver 2019.
**First test (cheap, disjoint from the record's dead ends).**
  (T1a) Do NOT rerun HTS/θ*/minrk* (Proposition H says all ≥ϑ_w; hts_check_out.txt: 7 weightings match). Instead compute the **type-refined fractional Haemers** value of the weighted pentagon: for n=2,3 types around p*, evaluate H_f^F(C5^{⊠n}[T_p]) for F ∈ {F2,F3,R}. This is listed in the record as an untested cheap gap. If any type-bound is <λ(C5,p*) → Θ(C5,p*)<λ → Θ(C7)<ϑ.
  (T1b) Build the **D5≀S_n-symmetrised type LP** at n=2,3 for C5 (same idea as the Q-Ψ B_d-symmetrised type LP, but on the C5 orbit types), with the type margin p* fixed. Compare its optimum with e^{nλ(C5,p*)}. At uniform p this must reproduce √5ⁿ.
  (T1c) Primal search: find weighted codes of type p* in C5^m for m=5..8 (CP-SAT or local search) and compare to e^{mλ}. (Record best m=3 is 99.87% of ϑ_w.)
  **Success:** an upper bound strictly below e^{nλ(C5,p*)} for some n (plus independent dual certificate); or a weighted code whose rate reaches the C23 threshold 3.2588407. **Kill:** all type-bounds equal λ at p* (suggests C=λ) and no primal improvement beyond m=16.
  **Cost:** LP/SDP small (minutes–hours CPU). Decision value: highest.

### S2 — Tracial asymptotic point (Tracial-NC limit / Θ_tr)  [Idea + Numerical]

**Definition.** α_tr(G) = sup { Σ_v τ(P_v) : P_v orthogonal projections in a finite tracial von Neumann algebra (M,τ), P_uP_v=0 on edges }; Θ_tr(G)=lim_n α_tr(G^{⊠n})^{1/n} ∈ [Θ(G), ϑ(G)]. The candidate "tracial point" is the limit of the degree-3 tracial noncommutative bound
  L_NC := lim_n Tracial_NC(C7^{⊠n})^{1/n},
where Tracial_NC is the exact degree-3 tracial SDP bound of Stage 29 (Thm S29-A1.3, B3-Wedderburn exact). Since α(C7ⁿ) ≤ Tracial_NC(C7ⁿ), **L_NC < ϑ would prove Θ(C7) < ϑ directly** (no tracial duality needed). Equivalently: construct the ⊠-submultiplicative tracial valuation of Stage 29's Open Lemma S29-Tracial-Mult.
**On-record data [Numerical].** Tracial_NC(C7ⁿ) = 3.00000000 (n=1), 10.30141420 (n=2), 35.24365683 (n=3); roots 3.000000, 3.209582, 3.278639, all below ϑ=3.317667. Ratios to ϑⁿ: 0.90425, 0.93590, 0.96512. Aitken Δ² extrapolation of the three roots = **3.312577**, inside [3.25884,ϑ). A naive geometric-deficit model from n=2→3 gives 3.1795 < Θ_lo, so that model is rejected; the data are consistent with the limit anywhere in [Θ_lo,ϑ], including ϑ. No conclusion yet.
**Why not sealed.** The seal list explicitly leaves "anything about Θ_tr" open. Fixed-level tracial NPA is ⊠-supermultiplicative (Thm S29-A1.5) → no finite level decides; the exact collapses (tracial Schatten-Lp →ϑ; tracial Haemers →3.5; Tracial-NPA_k fixed level) are all proved, and Stage 29's Open Lemma names the residue precisely: a nonlinear, non-fitting, asymptotic tracial valuation. A growing-level limit is not a fixed-level Lasserre/SDP seal and is not a rank/submodular seal.
**Calibration.** G1: Θ_tr(C5)=√5, α_tr(C5)=2=α(C5); at n=1, G=G27, Tracial_NC must stay sane (n=1: 3.0). G27: n=1 value for G27 not computed here; the candidate's derived spectral point must be ≤7. W32.3: any spectral point delivered by Zuiddam obeys §1.2; if L_NC<ϑ then indeed a window point exists (and y must be >7/x>2.1099). Null: the n=2/3 Tracial_NC values already reproduce the exact α (10, 33) as lower bounds and stay below ϑⁿ.
**Nearest prior art.** Stage 29 Track 29-A (Thm S29-A1.3 table, Open Lemma S29-Tracial-Mult), Stage 16 Thm 16-B1 (α_tr(C7̄)<θ̄7), Stage 17 (tracial CPTP dilution), REVIEW_MASTER §3 ("zero tracial advantage at r≤16,20, n≤3").
**First test.**
  (T2a) Compute **Tracial_NC(C7^{⊠4})** by the B4-Wedderburn reduction (2401 vertices; the n=3 calculation was 343 vertices / 10 irreps of B3). Compare its root to ϑ. This is the single missing data point: the current Aitken estimate 3.312577 is below ϑ.
  (T2b) Cheaper diagnostic: extend the exact B3/Wedderburn pipeline to n=4 only at the level of the first blocks (or an upper/lower bracket); or compute the sequence for the related "Class_M>=0" cone (roots 3.0, 3.2032, 3.2750) to see whether the tracial gap is closing.
  **Success:** root 4 continued decline below the extrapolated line, e.g. Tracial_NC(C7⁴)<ϑ⁴=121.15; then proceed to n=5 and a proof of a limit <ϑ. **Kill:** root 4 rises above the Aitken line toward 3.3177; or a matching lower-bound argument shows the limit is ϑ.
  **Cost:** one B4-SDP at n=4 — hours; the largest single computation proposed here.

### S3 — Mixed Lovász–Motzkin proportional-rank family Θ_mix(θ)  [Idea]

**Definition (Cycle 21, Stage 26).** For integers d≥k≥0 let Ψ_{d,k}(C7) be the upper bound obtained from the mixed kernel M_{d,k}=L_{u₁}^{⊗(d−k)}⊗Q_{C7}^{⊗k} (the "mixed Lovász–Motzkin" matrix; L_{u₁} is the Lovász-optimal Motzkin–Straus matrix and Q_{C7} the Lovász matrix of C7), with α(C7^{⊠d}) ≤ Ψ_{d,k}(C7) ≤ ϑ(C7)^d and Ψ_{d₁+d₂,k₁+k₂} ≥ Ψ_{d₁,k₁}Ψ_{d₂,k₂}. Define
  Θ_mix(θ) := lim_{k/d→θ} Ψ_{d,k}(C7)^{1/d}.
Then (Bridge 1, both proofs in the record) for α_θ=θ+(1−θ)u₁:
  Θ(C7) ≤ Θ_COP(α_θ)(C7) ≤ Θ_mix(θ) ≤ ϑ(C7),   Θ_mix(θ) ≥ ϑ^{1−θ}Θ(C7)^θ,
and **Θ(C7)<ϑ ⟺ ∃θ∈(0,1): Θ_mix(θ)<ϑ**. Fixed-k collapse: Ψ_{d,k} ≥ α(C7^k)ϑ^{d−k}, so proportional rank k=⌊θd⌋ is mandatory and fixed-r seals (Thm D20-2's r≥n/2 threshold) do not apply. Known finite values: Ψ_{2,1}(C7)≤10.4341959791<10.5<ϑ²=11.0069; Ψ_{2,1}^∞(C7)=7+ϑ=10.317667; Θ_fiber(2,1)=10=α(C7²); Ψ_{4,2}≥10ϑ²=110.069; Ψ_{3,1}≥(7+ϑ)ϑ=34.2306; Ψ_{4,3}≥33ϑ=109.483.
**Why it is not sealed.** Cycle 21 calls the family "100% virgin"; the Wave-1..6 master seals cover fixed-level conic/SDP, rank, low-support and local objects, not a proportional-rank mixed kernel family: it is a non-DNN, non-conic object whose kernel mixes the Motzkin–Straus and Lovász matrices. Fixed-k seals (r≥n/2 breaking) stop exactly at proportional rank, which is the only live regime; "whether θ↦log Θ_mix(θ) is affine was never asked". The family is also the natural probe of whether the "Θ_COP(α)" sandwiched family has any gap at all.
**Calibration.** G1: Ψ_{d,k}(C5)=5^{d/2} exactly (the Hoeffding/Binomial bridge was verified 85/85 across d=2..6); any candidate must reproduce 5^{d/2}. G27: check the same kernel on G27 (the bound must be ≤7 there; a positive control). W32.3: any induced spectral point sits in the window; the resulting Θ_mix value must be ≥Θ_lo. Null: the finite values must beat the product benchmarks (already done).
**Nearest prior art.** Stage 26 cycle 21 quorum blackboard (U-R1++, Bridge 1, Thm U21-1/2a/b); Stage 18 Θ_COP(α); Vrana; Hoeffding/Binomial two-proof of Bridge 1.
**First test.**
  (T3a) **Affineness test:** compute Ψ_{d,k} for d=4,5,6 at θ=1/2, 1/3, 2/3 (LP/SDP) and plot log Θ_mix against θ; check whether the known two-point lower bound ϑ^{1−θ}Θ^θ (using the C23 floor) is already tight, and whether θ↦log Θ_mix(θ) is affine. If affine, then all θ are decided by θ=1 (Θ) and the family gives nothing new; if not, the concave gap is the target.
  (T3b) **Transfer matrix:** generalize the 30-class transfer matrix that proved Ψ_{2,1}^∞=7+ϑ to some θ∈(0,1) (e.g. θ=1/2: ask whether the growth rate of Ψ_{2r,r}^{1/(2r)} is <ϑ).
  **Success:** a fixed θ with all-d bound Θ_mix(θ)<ϑ (a transfer-matrix or analytic recurrence) → Θ<ϑ, then Zuiddam gives a point. **Kill:** affineness holds or Θ_mix(θ) remains ≥ϑ for all computed θ.
  **Cost:** LP/SDP for small d: hours; the transfer matrix: analytic work, low compute.

### S4 — Framework only: Vrana convex-corner / entropy functor  [Idea]

**Definition.** By Vrana Thm 5.10, a spectral point f is equivalent to a functor G ↦ C_f(G) (a convex corner on V(G)) satisfying:
 (C1) C_f(K1)=[0,1];
 (C2) C_f(G)⊗C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)*⊗C_f(H)*)*;
 (C3) C_f(G⊔H)=C_f(G)⊕C_f(H);
 (C4) if φ:H→G is a homomorphism then φ*(C_f(G)) ⊆ C_f(H).
Then log f(G,·) = H_{C_f(G)} (the CKLMS entropy w.r.t. the corner) and f(G)=max_P f(G,P).
Known corners: VP(G) (vertex-packing polytope) → fractional clique cover; TH(G) (theta body) → Lovász ϑ; fractional-Haemers corner → H_f.
**Candidate.** Find any new corner functor outside these. This is the clean home of "entropy-based" candidates: a new entropy H_{C(G)} is a spectral point iff C satisfies C1–C4.
**Calibration trap (checked here).** Two natural corners are invalid: the fractional stable-set polytope FRAC(G)={x≥0:x_i+x_j≤1 on edges} and QSTAB(G) (equal on C7) have uniform entropy H=−log(1/2)=log2; a short numerical maximisation over P (SLSQP+Nelder–Mead, max at uniform) gives max_P H_FRAC=log2 → f(C7)=2 < α(C7)=3. So they violate the axioms (C2/C4); this is a fast sanity filter: any candidate corner must at least give f(G)≥α(G) on C7, C5², G27 etc. (A candidate corner that gives f(C7)<3 cannot be a spectral point even though it is an "entropy".) [Numerical]
**Why not sealed.** It is a framework, not an object; no seal reaches arbitrary corner functors. But no concrete new corner is proposed (this is the honest weak point).
**First test.** Parametrize low-dimensional corner families between VP(G) and TH(G) (for small G: C5, C7, C5²), enforce C1–C4 numerically on the 9-graph testbed, compute their entropies, and look for a corner whose f(C7) lies in the window. Any candidate must pass the f(G)≥α(G) filter and G1. Low priority: no explicit candidate exists yet.

---

## 4. What remains / handoff

- No window point, no new upper bound, no contradiction from this seat. The three live sheets are [Idea] only; the screening results are [Proved]/[Numerical].
- **Recommendation.** Rank by decision value: S1 (recognised open core; the exact missing object is a weighted spectral point), then S2 (cheapest to move from existing data: one n=4 SDP), then S3 (most virgin; affineness question is cheap). S4 is a framework, not a task.
- **Avoid duplicating dead ends:** HTS/θ*/minrk* on weighted pentagons (Prop H / hts_check_out.txt), O_p on C7 (3.5), tracial Schatten-Lp (→ϑ), tracial Haemers (→3.5), Vrana interpolation (geometric mean), Körner entropy (α*=3.5), tensor functionals (≥3.5), and the new Rényi continuum (≥ϑ on C7).
- **Cross-seat links:** S1's type-LP machinery overlaps the Q-Ψ seat (B_d-symmetrised Delsarte); the C5 orbit-type LP is a different, small LP. S2's B4 computation overlaps the exact-value/tracial track; S3's mixed kernel is the Cycle-21 object.
- **What would change the conclusion:** S1 success ⇒ Θ<ϑ; S2 L_NC<ϑ ⇒ Θ<ϑ; S3 any θ with Θ_mix(θ)<ϑ ⇒ Θ<ϑ. Failing all three, Face I is back to "no candidate".

---

## Appendix A — reproducibility

Command (wick, CPU only):

    cd /home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B screen_candidates.py

The script asserts: window non-emptiness for x∈[Θ_lo,ϑ); the W32.3 circular benchmarks (8 rationals) and their monotonicity; the known-point admissibility table; ϑ·θ(C7̄)=7; the Rényi interval [ϑ,α*]; Tracial-NC = alpha lower bounds and its Aitken consistency; the weighted-pentagon arithmetic (θ_w=367.58856, roots 3.257866/3.258021/3.258062, gap 6.95e-5); and the Cycle-21 finite numbers. Output: *results_screen.json*. Cost: <1 s, single thread.

## Appendix B — imported references and provenance

- N. Mghirbi, S. Douglas, *The Lovász number is not alone: a continuum of Rényi points in the entanglement-assisted spectrum of graphs*, arXiv:2610.20775 (14 Oct 2026) — abstract, Thm A, Prop 3.3, 3.5, Def 2.2. Saved as refs/2610.20775.pdf/.txt. (Mentioned in docs/archive and review notes only; not previously used.)
- P. Vrana, *Probabilistic refinement of the asymptotic spectrum of graphs*, Combinatorica 41 (2021) 873–904, arXiv:1903.01857 — Thm 1.1, Prop 4.5, Thm 5.10. Saved as refs/1903.01857.pdf/.txt.
- A. Wigderson, J. Zuiddam, *Asymptotic spectra: theory, applications and extensions* (Aug 2025) — graph section, open problems; saved as refs/wz_survey.pdf/.txt.
- Record (no new files): Step 20 STATE_SYNTHESIS.md §4.1, 02_SYNTHESIS_R2.md, ATTACK_PLAN.md; gen24 wild report Thm W32.3; Stage 29 S29_A_TRACIAL_SPECTRUM.md; Stage 26 cycle21 quorum blackboard; STEP19_BLACKBOARD_SYNTHESIS.md §4.6; r3_literature_weighted_pentagon.md; Cycle 15 sift report; Stage 34/37 reports (O_p); Wave 1–6 master seals (THEORY_LEDGER.md §2).
