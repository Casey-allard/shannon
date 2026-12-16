# Lead's own read-through of the unread and scanned review slices (2026-12-16)

For each slice: what it established that bears on deciding Θ(C₇), and which of this session's r8–r14 / round 7–8 "findings" it already contains.

## upper_attack_v6 — RESEARCH_LOG.md (read in full by the lead)

### Gen 1–6 (lines 1–150)
- **Gen 5 Thm G16′:** σ_k(p_S(ω)) = p_S(kω), nonlinear Galois laws on Z₂, Z₃. **This is round 7's Γ-1** ("Galois orbits are lines"). Γ-1 is not new.
- **Gen 4–5 Thm G13, G15, Cor G15b, G18:** 𝔭-adic valuation in ℚ(cos π/p) with (p) = 𝔭^{(p−1)/2} totally ramified. This gives exact linear capacity of C_p^c, Θ_lin(G) ≤ p^{deg Ḡ/(p−1)}, and seals the multi-letter 𝔭-adic block hierarchy at 7^{2/3} = 3.6593 (Lean: `LinearPrimeCayley.lean`). **Round 8 Seat α's arithmetic at the prime above 7 (α-1, α-2, α-3) re-derives this family.** α cited G15, but its "places of ϑ" identity is G15's value, and the multi-letter closure is G18.
- **Gen 1:** "Galois Non-Tiling & Dispersion Sandwich" (fourier Thm 1); "Galois-2/3 Triple Conservation" (Thm D2/W4.1); minrk_𝔽(C₇³) ≥ 49 over all fields; CQ Rényi Θ_α ≥ ϑ; Family 379 wire-network and partition-rank closures at ≥ 3.5.
- **Gen 1 Thm D1 (Pythagorean theta-body chain rule):** 98.9–100% of Lovász slack in optimal non-wreath codes (d ≥ 4) sits in "fiber suboptimality". Related to r12's gluing loss view.
- **Gen 2:** Biv-GKB packing LP beats ϑ⁴ at d = 4 (121.0229) but its gap decays to 6.4e-5 by d = 5. An early instance of "finite gap that does not tensorise".
- **Gen 3:** U_{8,2} pure-kernel subspace with ϑ(G_U) = ϑ⁸ exactly; Ψ(κ) < 1 at some κ ∈ (0.25, 0.3837] ⇔ Θ_(lin) < ϑ.
- **Gen 6 Thm S21:** Schrijver ϑ′(G_{U_{8,2}}) < ϑ⁸ strictly.

### Gen 7–12 (lines 150–270)
- **Lasserre / N₊ limits were settled for the 3-point version long before Stage 38.**
  - Gen 8 S31(c): the clique LP snaps to ϑⁿ for every n ≥ 4.
  - Gen 9 S32: 3-point Las₂(C₇⁴) ≤ 119.667 < ϑ⁴.
  - Gen 10 S35: Las₂(C₇⁵) ≥ 400.40, which is 99.92% of ϑ per coordinate.
  - **Gen 11 S37: an all-n proof that lim Las₂^{3pt}(C₇ⁿ)^{1/n} = lim N₊(C₇ⁿ)^{1/n} = ϑ.**
  - S38/G11-S3: full 4-point Las₂(C₇²) = 10.009281.
  - The only part still open is the full (all-point) Las₂ limit; Stage 41 retired the full-block computations. **My OPEN_PROBLEMS §8 entry "Lasserre-2 limit" must say this.** My Las₂(C₇) = 3 is trivial and known.
- **±3 parity, sum-freeness and one-±3 concentration were Gen 11–12 work, before r14:**
  - **W19.3 (Gen 11):** "{±3} is sum-free mod 7", used for an L³ cubic-integrality separation of C₇ from C₅. **My r14 orientation law ("3+3 leaves the ±3 class") is this sum-free fact.**
  - **W19.1:** zero-fiber-defect parity rigidity |S| ∈ {0, kⁿ}, also separating C₇ from C₅.
  - **W20.2 (Gen 12):** exact Bragg extinction of the (n₃ = 1, n₂ = 0) component. An exhaustive DFS over all 242,972 independent sets of C₇² containing 0 gives liminf P_disc ≥ 0.4419 and P_cont ≥ 0.4682. **This is the one-±3 / Delsarte-level concentration that r14 §1–2 re-derived.**
  - **G36(c)′:** exact σ₃ parity cancellation on V₅^{⊕k}.
  - **W20.1:** closes all pure global L² + L³ moment bounds for n ≥ 4 using explicit nonnegative-Fourier witnesses. **This is a direct precedent for why r14's parity amount could not separate codes from ghosts.**
- **Gen 12 W20.4:** the continuous-torus circulant-PSD / box-clique Shor relaxation saturates at ϑⁿ for n ≥ 4. Same saturation pattern as S31(c).
- **Gen 7 W15.4:** cross-cut noise decays at base √5/ϑ.
- **Gen 12 W20.3:** the non-convex 𝒦ₙ(ρ; Bessel) relaxation is a tautology, ρ_crit(n) = α/ϑⁿ.

### Gen 13–18 (lines 270–390)
- **Gen 13 S42 already closes the whole arithmetic family that round 7 and r9 went back into.** It uses the exact A₂ hexagonal Dirichlet unit lattice of ℤ[ζ₇]^×, with regulator R₇ = 0.5255. It proves constructively that no bound built only from algebraic integrality, (1−ζ₇)-adic congruences (all residues r at once), Galois norms, Lovász conservation and Parseval can beat ϑ. G13-S2 shows exact unit extinction on S₁..S₁₀. **So r9 (Galois height, unit flatness, group-ring norm) and round 7 K-Γ2 restate S42.** The "Galois obstruction" precedents in BREAKTHROUGHS §6.1 should add S42 and Gen 5 G16′.
- **Gen 13 G38:** σ₂ is the unique exponential Galois discriminator between C₇ and C₅. Codes trap 96–100% of σ₂ mass in the off-Lovász odd-n₁ wedge p₂ ≥ 0.556 p₁, and there is a hyperplane-spectrum Parseval identity. **This is the precedent for round 7's Galois entropies J/J′ and the Galois gap γ.**
- **Gen 13 W21.1′:** thin-Bragg localization E[n₃/n] ≤ 0.052; S₁₀ has 99.3% of its mass at n₃ ∈ {1, 2}. **This is again r14's one-±3 concentration.**
- **Gen 13 W21.3 (permanent barrier):** the whole 2-point continuous-torus / power-spectrum paradigm is sealed for n ≥ 4, including all-order generating-function conservation. **r13 (face-energy fractions) and r14 (parity amount) are 2-point power-spectrum statistics, so W21.3 predicts their null results.**
- **Gen 14 W22.2′/W22.3′:**
  - Fano–Galois identity (1+ζᵏ)(1+ζ^{2k})(1+ζ^{4k}) = 8^{δ_{k=0}}.
  - Critical order k_crit = log 7 / log(7/ϑ) = 2.606.
  - B_n-symmetrisation destroys rank one, sealing all convex 3-point relaxations at k = 3 granularity.
  - **This connects to my "three-channel idempotence" kill in r11.**
- **Lasserre⁺ thread, Gen 14–17:**
  - Las_{2+2box} closes 99.993% of the Las₂(C₇²) gap (W23.3).
  - S45: pure-LP Farkas proof that Las₂⁺(C₇⁴) < ϑ⁴.
  - S48′: all sublinear-round N₊^{o(n)} relaxations tend to ϑ.
  - S49/S50′: connected 4-point rescue; Las₂⁺(C₇⁴) ≥ 71.6 certified; zero Stage-3 modes on C₇⁵.
  - The planned Gen 17 task was "close lim Las₂⁺ = ϑ analytically". **This is Stage 38 Q1's prehistory; none of round 8's or my Lasserre remarks added to it.**
- **Gen 16 W24.3 prefix-cliff theorem:** ϑ′(C₇ᵗ ⋆ C₇ᵏ) = min(7ᵗ, ϑ^{t+k}), plus the Perron–Frobenius D_r lift. **This is a prefix/suffix gluing statement, a precedent for r12's box-gluing and routing view on the SDP side.**
- **Gen 17 W25.3:** Schatten-p ψ_p separates Haemers G₂₇ but has inf ψ_p(C₇) ≥ 3.874 > 3.5, so it is parked.
- **Gen 18 W26.1:** all sound ⊠-closed s-tensor supports collapse to minrk / H_f ≥ 3.5.

### Gen 18–23 (lines 390–505)
- **Gen 20 W28.1/W28.4 seals my and round 7–8's Galois-twisted functional family.**
  - W28.1 already uses the cyclotomic cubic N(β) = β³ − 2β² − β + 1, which is exactly the minimal polynomial of t₁ = 1/(2cos π/7), together with Galois-norm conservation and tri-root projections.
  - W28.4: Galois-union G_Gal^{(n)} supermultiplicativity saturates unconditionally at 3.317471, which is 99.994% of ϑ. This seals all single-copy signed Galois-orbit and tri-root linear duals unless additive closure is used.
  - **Round 7's F_c / Galois-twisted bounds and round 8's α-seat bounds are in this sealed family.** BREAKTHROUGHS §6 must cite W28.4.
- **Gen 21 W29.1 is the precedent for R7/R8 ("Galois-silent" odd cycles).** It proves cubic Galois-norm integrality: G_I(x) ∈ ℤ∖{0} on C₇ⁿ but G_I ≡ 0 on C₅^{2m}, so C₅ is Galois-silent. R7/R8 add C₃ and C₉ to that list.
- **Gen 20 W28.5:** no purely 2-point (μ_I-linear) inequality can beat ϑ. With W21.3, this explains r13's and r14's null results.
- **Lasserre⁺ numbers:**
  - Gen 19–20 unconditional all-n floor: lim Las₂⁺(C₇ⁿ)^{1/n} ≥ 3.2396. Stage 38 later raised it to 3.2721.
  - Gen 22: Las₃⁺(C₇²) = 10 exactly, and Las₃⁺(C₇³) ≤ 34.19, whose cube root 3.2456 is below Θ's lower bound. This is a single-n value: Las₃⁺ is supermultiplicative, so it is not an upper bound on Θ.
  - **Gen 22 W30.1:** ⊠-supermultiplicativity with zero catalytic gain across all finite-level ϑ′, Las_k, Las_k⁺, CPSD and NPA_k hierarchies. **So no single-copy finite-level SDP can give an upper bound below its own n-th-root limit; the "L∞ open" item is exactly this limit.**
- **Gen 21/22, parity hyperplanes C₇ⁿ[𝟏^⊥] (G66, G68, S74):** Schrijver is strict on C₇⁴[𝟏^⊥] (55.10 < 56.43), and Las₂⁺ is lower still. **A parity-sublattice line already existed, relevant to r14's parity route.**
- **Gen 21 W2-2:** mod-7 wraparound clique-cube bispectrum. Gen 22 W2-6: Gowers U³ of optimal codes scales as 7^{−0.545n}.
- **Gen 23:**
  - All 9 G3-closed 3-tensor Haemers functionals (Strassen ζ^θ, CVZ F_θ, G-stable rank, slice rank, geometric rank) are ≥ 3.5.
  - All-α multi-letter Rényi capacities are ≥ 3.5.
  - The stated Gen 24 frontier is "break the Complement-Product Lock", which is the W32.3 window.

### PRIOR_BARRIERS_INDEX §1–5, §17 (pre-campaign closures)
- **§4.1 discovery_v5 "Exact Active-Mode Conservation Law" and kernel dominance.** Optimal packings concentrate 92.0% (d = 5) rising to 99.33% (d = 10) of Parseval mass in the {±3}-kernel modes, which are the Lovász face. **r13's headline "33-codes put 92.4% of energy on the Lovász face" re-derives this.** The conservation identity Σ weights·|1̂_S|² = 1 − ρ_d is the same face decomposition.
  - The same section says that constant slack ρ_d ≤ 1 − c₀ is not enough; one needs (1−ρ)/ρ = Ω((1+ε)^d). **This is the same lesson as my r12 §9 ("clearing the threshold would not decide Θ").**
- **§4.2 Complement-Product Lock** = calibration window W32.3.
- **§2–3:** conic/SDP/Lasserre/SOS hierarchies collapse to ≥ ϑ; associative and Clifford ranks, Vrana simplex collapse (B2), lex-blowup ϑ (B3), Petz Rényi (B4), ℤ₇-circulant Sinkhorn (B1), and M1–M6 (including M3 continuous-torus Blichfeldt and M5 container/Shearer → 3.5).
- **§17:** earlier campaigns on `/mnt/nvme2tb/` cover:
  - Marton/PFR/BSG/Kelley–Meka box-escape;
  - the 132-dimensional face rank-1 PSD dual collapse;
  - SPD(n) geodesics;
  - hyperbolic/Lorentz/Krein bounds;
  - octonion and Clifford (SpiralCore) collapse;
  - **a Kuramoto failure**;
  - Sprint 5's 40 Socratic rounds;
  - **discovery_v4's "Galois CV²"**.
  - **The owner's physics, geometry and DNA ideas from this session (hyperbolic, octonion/E8, phases, rotations) overlap these sprint closures; see the outside-repo slice below.**

### Gen 24 (CROSS_POLLINATION, the last generation)
- **Cone seals:**
  - W2-18: projector-frame / operator-system Φ_q ≥ ϑ.
  - W32.1: quaternionic ϑ_ℍ ≡ ϑ; non-tracial NPA_k ≡ ϑ.
  - S80(a): all 1-marginal cones ⊇ SEP give M ≥ ϑ.
  - **W32.2/W32.3:** ⊗-closed copositive cones lie inside PSD; the **W32.3 complement-sacrifice window** is the calibration gate in CLAUDE.md.
- **Linear side:**
  - (15,4) double contraction at R = 4/15 > 1/4 (G77).
  - Branch-3 hard core isolated as W_E = U with dist(U^⊥) ≥ 3 (G78).
- **Multi-copy Las₂⁺ snap cascade** on G₃^m and G₅^m (S79).
- **No overlap with r8–r14 beyond the calibration window.** The campaign ended with the linear question Θ_lin < ϑ still open, and Branch 3 δ ∈ [0.0163, 0.1395] partly closed.

**upper_attack_v6 summary for the duplication audit:** the "new" Step 19 items that this campaign already contains are:
- Γ-1 (G16′);
- round-8 α 𝔭-adic arithmetic (G13/G15/G18);
- r9 units and Galois height (S42);
- the Galois-twisted F_c family (W28.4);
- "Galois-silent" C₅ (W29.1);
- J/J′ σ₂ discriminator (G38);
- r13's 92% face energy (discovery_v5 §4.1);
- r14's one-±3 concentration (W20.2, W21.1′), its sum-free orientation law (W19.3), and its null parity amount (W21.3, W28.5);
- the r11 three-channel kill (W22.3′);
- the r12 prefix/suffix gluing (W24.3, an SDP analogue).

## c7_frontier_v2 (Stages 21–23 lab, "Walls 1–38")

### CORE_THEORY_MAP.md (read in full)
- **"Why n = 7 is unique":**
  - −1 is a non-residue mod 7;
  - the Lovász root 2.247 forces the non-Perron conjugate −11.59;
  - the 1-D optimal density is a raised cosine leaving 2 of 7 planes empty;
  - ℤ₇^×/{±1} forms a 3-cycle with a small positive middle eigenvalue ŵ₁(±2) = +0.555 (= t₁).
  - **My Step 19 framing of t₁ and the ϑ conjugates as new structure was not new.**
- **O3, "Galois-norm absorption":** an exact Galois dichotomy (V_{I₅} ≡ 1 versus |N(1−V_S)| ≥ 1), and N(1+2α₇) = −7 makes E[W_S^{(2)}] ~ 2.604^d absorb single-point Galois-norm bounds. **Fourth independent precedent for the round 7–8 / r9 Galois obstruction.**
- **O1:**
  - SA₃ + clique + MET 3-point LP hierarchies collapse to ϑ^d for all d ≥ 4 (Lean `thm_C23_frobenius_4567_all_d_ge_4`);
  - Las_{1.5}(C₇⁴) = 119.54 < ϑ⁴;
  - the c₃ = 0 restriction U_d collapses, so coupling to ±3 (c₃ ≥ 1) is strictly needed. **Precedent for r14's "±3 is where everything happens".**
- **O6 = W32.3 complement sacrifice.**
- **O4/O7:** "integrality-gap inversion": coherent (1,3,6) alignment matters more than LP value.

### THEORY_LEDGER.md §2, the master seal list: 45 seals over waves 1–6 (read in full)
- **The owner's E₈ idea was already tried.** P3-H2.v1 tested discontinuous multi-coset E₈ / D₄+D₄ / Cl(0,7) mod-256 packings, and P4-H4.v1 tested H_Fano / H_CD8 quotients with "E₈ Spinor-128 escalation". MS-W2-1 retired the single- and two-copy H_Fano/H_CD8 SDP lifts (they collapse to 367^{1/5}). MS-W4-7: Clifford Cl(0,n) collapses to ϑ.
- **The owner's "tangent movement / sliding packing" picture is the continuous torus line.**
  - MS-W2-8: the "conserved 7/8 disclination and lazy avalanche law".
  - MS-W4-5: global unpinned continuous L∞ packing on T_{3.5}^d (smooth-max, basin hopping, L_p → L_∞ homotopy) jams universally at the 4-cycle winding-1 barrier r_global = 0.875.
  - Together with Stage 26 `cycle3_deformation`, the continuous-motion idea was explored twice.
- **The owner's golden ratio also appears.** MS-W4-3 is the universal O + C₅ frustration wall: every lost word costs 4.236 = 2 + √5 = φ³ "petal words" (max 1 + 4√5 < 10 on C₇²). This is the only place φ enters the C₇ packing.
- **r12's gluing and bridge picture has primal precedents:**
  - MS-W6-6: zero-bridge product dominance and heavy-bridge clamping, giving no gain from coordinate gadget bridges;
  - MS-W5-6: multi-sheet translation-quotient collapse;
  - Stage 26 box-gluing.
- **Face dimension:** MS-W5-2 gives the B_d-symmetrised optimal face dim F_Lov^{B_d}(C₇^d) = d(d−1)(d+4)/6 = #mixed Z_Gal (0, 2, 7, 16, 30). This is the symmetrised counterpart of Stage 26's 7ⁿ − 5ⁿ − 2n and of my Lemma C1 (rational part 0, 0, 48, 768). Lemma C1 should cite it.
- **MS-W4-6:** all entanglement/separability cone relaxations (SEP, DPS_∞, PPT, CCNR) equal ϑ for every graph.
- **MS-W1-2:** NPA-(1+AB) collapses to the commutative 3-point cone.
- **MS-W2-4/W2-5:** "Z_Gal" Galois 1-point/2-point/3-point floors collapse. Fifth precedent for the Galois obstruction.

### Seminar 1 synthesis (read in full; first-principles physics seminar with wave-harmonics, field-fluid and algebra seats)
- **Sixth precedent for the Galois obstruction.** The "cubic Galois obstruction": the non-Pisot conjugate 1/(2cos 3π/7) = 2.247 forces ∏_σ |Ψ^{(σ)}(x) − 1| ≥ 1 for x ∉ S, versus 0 on C₅². This is R7/R8 essentially verbatim.
- **The ±3 / {0,±1,±2} split was the Seminar 1 primary candidate.** The indefinite Krein operator I + γA(C₇) = E_γ − O_γ has a bosonic part on {0,±1,±2} and a fermionic part on {±3}, with super-metric Σ = I₅ ⊕ (−I₂), threshold γ > β₇ = 1/(2cos π/7) = t₁, and a 3-loop supertrace. **My r14 "sign of ±3 / clock flip" reading of the owner's imagery and the Step 19 parity route sit inside this Krein/fermion framing.** Its outcome is in Stage 3 (Exp U1); see below.
- **The owner's "magnetic moment / spin / centripetal" ideas were Seminar 1 Candidate 2:**
  - E×B drift upgraded to skew gyroscopic B^T = −B;
  - energy-conserving gyroscopic holonomy unwinding on T_{3.5}^d;
  - Aubry–Mather shears.
  - "Wall 4": L∞ gradient flow has zero vorticity and freezes at contact-colour holonomy cycles, r = 7/8.
- **Flat-Toeplitz rigidity:** M_flat(C₇^d) = α(C₇^d). A flat rank-M Toeplitz photonic projection forces a Boolean independent set. Precedent for r11's "idempotence" kills.
- **Exact floor equivalence:** the open-2-cube packings on T₇^d equal α(C₇^{⊠d}), giving a free quantization snap.
- **Linear code of size 343 in C₇⁵** (rate 3.2141).

### Stage 3–6 synthesis verdicts (frontier_v2)
- **Stage 3 killed Seminar 1's Krein ±3 supertrace (Exp U1), Wall 7.** No trace polynomial Tr((A_γ^{⊗d}F)^k), k ≥ 3, minimised over the simplex keeps √5 on C₅ or beats ϑ: 3-wave densities break it at k = 3, Muirhead Hessian instability at k ≥ 4. **Wall 6:** every positive-Gram spectral-flatness penalty collapses to ϑ. **This is the precedent for my r11 idempotence kills and for why the r14 ±3 framing cannot be turned into a bound directly.**
- **Stage 5 already used the owner's popcount idea.** The RTX 4090 ran bit-sliced XOR + POPCOUNT with E₈/Icosian GPU operations. **My "use ternary bitwise popcount XOR instead of matmul" step in r12 was an existing technique.** Wall 13: the Korobov resonance 7⁵+1 = 44·382 appears only at d = 5.
- **Stage 6:** retired the D₂ reveal-field template (86.8% of η is MeanDef), plus conic closure and a "Galois exclusion".

### Seminars 2–4 (headline sections and kill logs read)
- **Seminar 2 UB-2 is the seventh Galois precedent, and it covers round 8 Seat α's local-field arithmetic.** In O_K = ℤ[β₇] (β³ − 2β² − β + 1 = 0, conjugates 0.555, −0.802, 2.247):
  - the Gram conjugates satisfy H₀H₁H₂ = −J₇;
  - 7 is totally ramified, (t−3)³;
  - 2 is inert, O_K/(2) ≅ 𝔽₈.
  - The **purity × handle-alignment** factorisation |I|/ϑ^d = (‖T‖²_op/‖T‖²_HS)·(alignment) cannot saturate both factors at once for d ≥ 2.
  - Alternating cube-packing duality explains ref367's Bragg star.
- **Seminar 2 UB-1:**
  - extensive fermionic log-det via Fischer;
  - the note β₇^{−2} = 4cos²(π/7) = 3.24698 < 3.2588.
- **Seminar 2 LB-1:**
  - overlapping co-graph blow-up;
  - the perfect-graph no-go;
  - Ramsey leverage, with P₁₇ the maximum on ≤ 17 vertices.
- **Seminar 4: a 6-axiom framework and 16 blackboard kills, which include the owner's imagery:**
  - SpiralCore Cl(0,6), octonion ϑ_𝕆 and Albert J₃(𝕆) cones embed in real PSD (kill 2);
  - the Kuramoto field is listed under F1;
  - Gromov symplectic width ≡ 4 (kill 7);
  - forward heat flow / MLSI points the wrong way (kill 8);
  - discrete Borsuk–Ulam collapses (kill 6);
  - Cohn–Elkies ≡ ϑ′;
  - Perelman W-entropy and Mahler measure were considered under F4/F5.
  - **So the owner's physics ideas this session (E₈/octonion, spin/rotation, heat/flow, geometry) had a full seminar pass before, and these kills apply.**
- **Seminar 3:** lower-bound cavity-port engines. Its upper-bound "Wall 11" prunes are not directly relevant.

**c7_frontier_v2 summary for the duplication audit:**
- the Galois obstruction (seventh precedent);
- t₁ / 0.555 and the conjugate structure;
- the ±3 fermionic split (Krein, killed by Wall 7);
- popcount on the GPU;
- the owner's E₈/octonion, Kuramoto, spin, flow, symplectic and continuous-sliding ideas;
- the φ³ = 4.236 frustration leverage.

## Stages 28–30

### Stage 29 00_STAGE28_CEILING_AUDIT.md (executive summary and §1–2 read)
- **Stage 28 (92 theorems, 5 cycles) already did chirality and orientation in depth.** It had multi-orientation observers over all 3ⁿ orientations σ ∈ {−1,0,+1}ⁿ, "chiral craters", Temp-0/1/2 chiral L² flatness, "achiral 4-knights", the mirror product C̃_{2n} = Cₙ ⊠ (−Cₙ), and the "(+0−) 3-AP sum-rule 7". **My r14 orientation law and the owner's chirality/handedness ideas restate this ground.**
- **Stage 29 Ceiling-1/2 shows the same thing r14 §7 found again: codes look like random sets.**
  - Almost every Stage 28 exponential base is matched exactly by a structureless Bernoulli(ϑ^{−n}) set C_Pois.
  - The thinned binary decision-tree ghost G_tree^{(k)} inside a single neighbourhood P₃^{⊠n} neutralises all ~38 single-neighbourhood "physics" theorems.
  - **r13/r14's "no separation from random / ghost" results are this ceiling seen again.**
- **Stage 29's "missing axiom 1" is exactly what r12 worked on:** "Global Multi-Neighbourhood Sheaf / Odd-7-Cycle Frustration Gluing" (C_u ∩ N[v] ≡ C_v ∩ N[u] across all vertices). Stage 29 Track B (mg_sheaf) attacked it; outcome below.
- **Missing axioms 2–4:**
  - non-factorisable k ≥ 3 algebra / Gowers / PFR / non-fitting Strassen spectrum;
  - n-dimensional torus geometry: W₂ transport, Keller d ≥ 8, k-point Cohn–Elkies;
  - multi-codeword statistical mechanics: 1RSB, Franz–Parisi, Shearer beyond 2-body.

### Stage 29 report §1–2 (read)
- **R29-1 is the direct precedent for round 7 Γ-3 "parity balance" and for r14's whole frame.**
  - It is the "Coordinate-Slab Triple Balance Law". Lovász's zero-penalty locus is the whole stop-band cross 𝒵ₙ = ∪_j S_j with S_j = {ξ : ξ_j = ±3} (the 3-sum-free coordinate slabs).
  - It forces triple balance ≥ (1/n²)·4.4517ⁿ·e^{−o(n)} on every Lovász-tight Type II₁ system, saturated with equality (196 = 196) on EF[5,3]₇.
  - **r14's "one-±3 stop band", the sum-free orientation law and the Γ-3 parity balance are all inside R29-1 (and W19.3, W20.2).**
- **Track 29-B, the Mersenne–Galois direct sum S = C ⊕ {0,1}ⁿ (7 = 2³ − 1):**
  - the antipodal sheaf lock U_{±3}, with s* = cos²(π/7);
  - the Galois-twisted doubling law d_{τ₂}[X;X] ≤ 4 d₋[X;X];
  - PFR reduction of Branch I to almost-injective mod-7 subset-sum maps (Open Lemma S29-B2-Main);
  - constant-order Kelley–Meka p_crit = 36.37;
  - Gowers U²/U³ live at d = 7.
  - The **sheaf / gluing axiom** from the ceiling audit was attacked here as the "antipodal sheaf lock". **Precedent for r12's gluing framing.**
- **Track 29-A:**
  - "Universe I" (α_tr = α) is supported at finite d;
  - Tracial-NPA₂ certifies α_{M_r(ℂ)}(C₇²) = 10 for r ≤ 14;
  - **the top dual SOS block sits on the "chiral Galois knight mode ξ = (1,2)"**;
  - all-level tracial NPA is supermultiplicative.
- **Track 29-C:**
  - the non-conic simplex spin glass Θ_COP(α) = min_p pᵀ(I + αA)^{⊗n}p (the k = 2 Krein form of Seminar 1). It is unmelted to d = 8 but its envelope numbers are heuristic, not certified.
  - **This is the owner's "spin / glass / phase" physics in exact form**;
  - the d = 8 Mackey–Keller 256-clique;
  - |L| ≤ 3^d piercing: beating 3^d requires cubes that wrap across the seam;
  - L_p cubical transport.
- Stage 29's ranked Stage 30 options: J₃-dual (Option 1), void-W engine (Option 2), Branch-I PFR (Option 3).

### Stage 30 report §1 (read)
- **The owner's golden-ratio idea was already a Stage 30 finding.**
  - R30-1 is the exact coupling-constant integration (1/n) ln α(C₇ⁿ) = ln ϑ − ∫_{u₁}^1 Λₙ(s) ds/s, with u₁ = t₁ = 0.55496.
  - C₇¹ is solved in closed form, with a sharp first-order jump at exactly s₁* = (√5−1)/2 = u₁(C₅), the golden ratio.
  - **My r12/owner-imagery note "φ + 1 = φ² is C₅'s finite closure u + u² = 1, against t₁ for C₇" restates this.**
- **Track 30-2:**
  - exact **2-point / Lovász / Delsarte blindness**: every autocorrelation relaxation gives slope 0 at every n, so positivity is a strictly rank-one phenomenon;
  - a three-term defect identity.
  - **Another precedent for why r13/r14's 2-point statistics were null.**
- **Track 2A:** the exact identity E_act(C) = |C|(1 − |C|/ϑⁿ). **This is the face-energy identity behind r13's 92%.**
- **Bare R29-1 is identically saturated on every non-degenerate linear code.** So the "parity balance" does not separate anything by itself, which is r14's finding.
- **Linear min-face slopes form an exact arithmetic progression whose step is forced by u³ − 2u² − u + 1 = 0**, the t₁ cubic again.
- Closed routes:
  - closed-neighbourhood I + A and k-clique tensors (border-subrank degenerations);
  - the Krein partial trace;
  - complement-triangle tensors;
  - W8 box count;
  - signed-box moments;
  - Voronoi L_p-OT.
- **Single bottleneck stated:** the surviving linear endgame, Schrijver inside the double-active band 𝒜₂(M).

## Outside the repo: /mnt/nvme2tb/shannon_exact_attack (verdict sections scanned)
- **The owner's Hopf / chirality / Kuramoto / E₈ ideas were tested here directly** (`sprint2_uor_spiralcore/REPORT.md`). Every "Hopf / Chiral / Laplacian / Kuramoto / prime-router" bound fails the gate harness:
  - unconstrained Hermitian Lovász collapses to ϑ;
  - **the Hopf chiral phase cone collapses to ϑ′** and fails G1 (Gilbert32) and G2 (C₇ ⊠ C₇^c);
  - E₈ (240 roots), Cl(0,6), Cl(0,7) and Fano-octonion operator algebras were built and tested.
  - **So the owner's "S³ → S² Hopf collapse", "chirality" and "E₈" proposals this session had been run and gated before. I should have said so at the time.**
- **agent4_physics:**
  - the 2^d-cube Bethe free energy gives 3.5^d;
  - strip-TRW gives α;
  - Kikuchi CVM is not an upper bound.
  - All fail the gates.
- **sprint2_noneuclidean:**
  - Lorentz / ℍ^d ball packing collapses to ϑ′;
  - Faraut–Harzallah CND metrics collapse to ϑ′;
  - de Sitter umbrellas fail G1;
  - Krein bounded-negativity duals fail G1/G2 or recover ϑ;
  - Brändén–Huh Lorentzian matrices fail;
  - ℚ_p ultrametric and ℤ/m ranks reduce to Bukh–Cox.
- **agent6_synthesis:** Marton/PFR, BSG, Sanders/Kelley–Meka and sunflowers give nothing below 3.5^d. No product-compatible conic cut exists under any tractable tensor-stability axiom.
- **sprint5_socratic_frontier (40 rounds; ledger verdicts scanned):**
  - local/global pair + triangle + K_{2^d} LPs collapse exactly to 3·7^d/(3·2^d + 1), whose d-th root tends to 3.5;
  - Las₂(C₇²) = 10.0128;
  - ⊗-closed copositive cones collapse to PSD;
  - Golden–Thompson, TwoRDM-RLT1 and SyncNPA all fail the gates;
  - sphere_amorphous and coding_polarization tracks pass their audits as lower-bound/structure work.

**Coverage after this pass:** slices 01, 07, 11 and 18 (previously unread) are now read by the lead at the level of their logs, syntheses and verdict sections.

## Slice 17: docs/archive/DEAD_ENDS_REGISTRY.md §1 (upper-bound walls 1–38, read in full)
- **Stage 14 "Theorem 3.1": all O(d)-moment Galois identities embed in Las_m.** This is the prior of round 8's "Las₂ is Galois-blind" and of my Lasserre remarks.
- **Stage 11:** E1*-Occ |Nm(P̃−1)| ≥ 1 and ∏W ≡ +1 were killed by a 5-way adversary set. Eighth Galois-norm precedent.
- **Stage 19 Wall 32 closes the owner's "phase shift / e^{iπ} / n + iπ" proposal from this session.** All complex and compact-group phase-multiplicative schemes are a universal no-go for d ≤ 4 (Thm C2.4: min_θ max_{d≤4} cos(dθ) = 0.309 > 0). Flat R((t)) schemes force k+1 ≥ ϑ.
- **One-±3 and sum-free precedents again:**
  - Stage 13: n₃ ≤ 1 signed waves; n₃ ≤ 2 decays like 0.5447^d;
  - **Stage 16: "Sum-Free Cubic-Skewness Law" (TTT = PTT = PPT = 0)**, which eliminates ghosts.
- **Stage 10 Wall 20 and Stage 17:**
  - "non-quotiented group-element odd-7-cycle holonomy" was the stated escape;
  - flat U(1)-bundles (H2) were pruned in Stage 17.
  - **Precedent for r12's routing/holonomy energy and for H2 in `SLACK_HOLONOMY.md`.**
- **Stage 21 `routing_twistor/ROUTING_TWISTOR_REPORT.md`:** the owner's twistor idea had its own report before Stage 26's cycle3_twistor.
- **Stage 17:** heuristic Bethe/Kikuchi, dilute phase α_c = u₁.
- **Stage 20:**
  - face mass p(S) ≤ |S|ϑ^{−d};
  - ϑ^d ∉ ℕ;
  - container bounds;
  - Θ* left as the harder open problem (P3).
- **Stage 18:** T_{β₇} ≡ T_{c_Hess}^{⊗d}; Θ_COP(α*) = 3.3138 clears 93.5% of the gap at α*, but only at finite d.
- **Stage 22 Wall 36A:** Schrijver + all 2^d-cliques + MET + HYP + odd holes/antiholes collapse to ϑ^d for all d ≥ 4.
- **Stage 22 Wall 37A, Stage 23 Wall 38A:** SA₃ + 3-point cliques + MET = ϑ^d for all d ≥ 4.

## docs/RESEARCH_CHRONICLE.md (read in full: families A–H, Stage 25–41 addenda, Steps 1–18)
- **The owner's Hopf / spin / magnetic proposals also had Socratic Step 7: "Spin-b Hopf/Dirac & Coriolis–Hofstadter inertia".** Stage 41 Strike 3.3 covers twistor-Plücker, SU(2) quaternionic and non-abelian Klein-four erasure. Stage 35 is the "complete chiral/octupole/Phase-Erasure resolution". Stage 37 covers chiral-flux Lee–Yang shattering.
- **Family E, boolean_3wave_attack, is the precedent for r11's idempotence kills and for round 7's "F_c parity balance via idempotence".** It establishes the hard-core 3-wave annihilation identity S² = B∗σ², but continuous signed solutions satisfy it without forcing a gap, so binary {0,1} coupling is required.
- **Family D:** box-complex / Hom / ℤ₇ and D₇ Fadell–Husseini cohomology is capped at τ = 2. Cellular sheaves collapse to ϑ. Phase-multiplicative schemes are a no-go for d ≤ 4.
- **Stage 26 Thm D22-3:** every K₂ axis leaks cos²(3π/7) = 0.0495 on the ±3 carrier. **Thm D21-1:** there is no PSD+NN dual for Ψ_{d,k}. Zero-SDP certified beats of ϑ⁴, ϑ⁵, ϑ⁶ exist at finite d.
- **Stage 27:**
  - the 3-Universe Dichotomy (Θ ≤ Θ_tr < ϑ, Θ < Θ_tr = ϑ, Universe III);
  - Θ(H₇) < ϑ² as the "Rosetta Stone";
  - B11: the C₆ radius-2 immersion barrier makes every single-observer property hold in bipartite C₆ⁿ.
- **Stage 38:** exact signed Las₂(C₇²) = 10.0127612.
- **Stage 41:**
  - formal retirement of fixed-level Las₂ for Θ (supermultiplicativity of both versions);
  - L∞⁺(C₇) ≥ 3.2721;
  - "leverage explains Law M3-D1" retired;
  - standalone (3,3,3) search retired.
- **Steps 1–18:** OR-power duality; char-2 separations on C̄₇^{*n}; the domino-holonomy kill (Step 6); Θ_tr attack (Step 17); head-to-head (Step 18).

## Slice 03: Stage 26 CORE_THEORY_MAP.md §2.2 and §4 (read)
- **r12 was already listed as a sidelined "goldmine" with its numbers.**
  - Astra6.2's five unmined converse engines: disjoint-box amortised gluing (D_avg > 4.972337 ⇒ Θ < ϑ; D_avg ≥ 5 ⇒ Θ ≤ √11); directed routing energy; commuting Hall matchings ((45/49)^t versus 100% on C₅); the 2-component collision-energy barrier 1/9; and **the "33 → 32 opposite-handedness loss"**.
  - Anomaly §4.2: **"directed routing energy already crossed below ϑ (53/16 = 3.3125) on synchronized products"**, asking what links weak mixing ‖V‖₂ → 1 to gluing loss.
  - **r12 §6–8 (product kernels, Γ* = D/a, ‖V‖ and β, the 0.3574 against 0.3647 threshold) worked on exactly this listed open clue.** It found that only finite-n numbers cross and that the tensor-stable bound stays below the threshold. That answers anomaly §4.2 negatively for kernels of this form. It is not a new line.
- **§2.2 item 5 lists the "Coupled Multi-Coordinate Nonlinear {0,1}-Idempotent Galois-Doubling 1+2+4 = 0" and the "Inverse-U³ quadratic phase coupled to C₇'s ±3 carrier" as reopened.** These are the precedents for round 7's idempotence/F_c and for r14's ±3 focus.
- **"Opposite-handedness loss 33 → 32" is a Stage 26 orientation result.** It is the precedent for the r14 orientation law, together with `cycle3_deformation`'s rooted orientation.
- §4.4: the Θ(C̄₇) 97.5% versus Θ_lin(C̄₇) 90.7% asymmetry, and η_eq = −0.0944 on C₇ versus +0.309 on C₅, are called "the sharpest structural compass".

## Slices 05–06: c7_new_math (cycles 1–30 are plans; reports for cycles 31–37 scanned; archive index read)
- **Cycle 37 already tested the owner's "S³ → S² Hopf dimensional collapse" and E₈ proposals from this session, almost word for word.**
  - The work: "ℝ⁸ → S⁷ / E₈ / octonion–Clifford–icosian–Hopf–mod-256 synthesis", i.e. T⁴ ↪ S⁷ (Clifford torus) and the Hopf projection S⁷ → S⁴, which collapses T⁴ to the S³ equator.
  - Exact obstruction: adjacent (1,1,1,1) has inner product 0.6235, smaller than non-adjacent (2,0,0,0) at 0.6944, so isotropic S⁷ bounds fail.
  - E₈ → H₄ in ℤ₇⁴ gives only 49.
  - Octavian ideals show an exact parity obstruction at N = 11 (3/11 < 2/7 < 4/11).
- **Cycle 16 `ternary_mod256_engine.py` is the matmul-free {−1,0,+1} engine. My r12 adoption of the owner's "ternary bitwise popcount XOR instead of matmul" re-implemented an existing project tool.**

## DUPLICATION AUDIT: this session's "findings" (rounds 7–8 seats, r8–r14) against prior work
| Session item | Prior work that already has it | Verdict |
|---|---|---|
| R7/R8 Galois obstruction; "Galois-silent" C₅ | Seminar 1 "cubic Galois obstruction"; Seminar 2 UB-2; Gen 21 W29.1 (G_I ≡ 0 on C₅); Stage 11 E1*-Occ; c7_frontier_v2 O3; plus the seven earlier precedents in §6.1 | **known**; only the C₃/C₉ cases are new |
| Γ-1 (Galois orbits are lines) | Gen 5 G16′ | known |
| round-8 α 𝔭-adic arithmetic and places of ϑ | Gen 4–5 G13/G15/G18 (Lean `LinearPrimeCayley`); Seminar 2 (ramification mod 7, inert mod 2) | known |
| r9 Galois height, units, group-ring norm; K-Γ2 | **Gen 13 S42** (A₂ unit lattice; nothing from integrality + Galois norms + Parseval beats ϑ); Stage 36 T1.4 | known |
| F_c / Galois-twisted functionals; Galois gap γ; J, J′ | Gen 20 W28.4 (Galois-union saturates at 99.994% of ϑ); Gen 13 G38 (σ₂ unique discriminator) | known family; the specific J/J′ normalisation is new but inside the sealed family |
| "Las₂ is Galois-blind" | Stage 14 Thm 3.1 (all O(d)-moment Galois identities embed in Las_m) | known |
| Las₂ limit as open item | Gen 11 S37 (3-point Las₂ and N₊ limits = ϑ); Gen 16 S48′; Gen 19–20 floors; Stage 41 retirement; Gen 22 W30.1 | the open part is the full Las₂⁺ limit only; Las₂(C₇) = 3 is trivial |
| Lemma C1 (rational face part 0, 0, 48, 768) | MS-W5-2 (symmetrised face dim d(d−1)(d+4)/6); Stage 26 7ⁿ − 5ⁿ − 2n | new numbers, known object |
| r10 integrality / third-word counts | Stage 26 dual CYCLE2_MIXED_CUBIC, cycle3_incidence; PR #3 "next test" | known (already corrected) |
| r11 face annihilators / Z_Bridge2; three-channel idempotence | Stage 26 Z_Bridge2; boolean_3wave S² = B∗σ²; Seminar 1 flat-Toeplitz rigidity; Stage 3 Walls 6–7; Gen 14 W22.3′ | known |
| r12 gluing identity, exchange rigidity | Stage 26 cycle3_box_gluing (PR #1) | known (already corrected) |
| r12 routing energy, Γ*, kernel scans, threshold 0.3647 | Stage 26 ROUTING_ENERGY; CORE_THEORY_MAP §2.2 item 2 and anomaly §4.2 ("53/16 crossing on synchronized products") | **known open clue; r12's contribution is the negative answer for product and joint kernels (max tensor-stable 0.3574 < 0.3647)** |
| r12 popcount/XOR cost table | c7_new_math cycle 16 ternary engine; frontier_v2 Stage 5 GPU XOR+POPCOUNT | known tool |
| r12 AR / Lemma P | none found | **appears new** (Lemma P: α(C₅^{2m})/α(C₅^{2m−1}) > √5) |
| r12 permutohedron | Stage 40 Move 3 (n = 3 A₂ sheets) | n-general framing new; content thin |
| r13 92% face energy | discovery_v5 §4.1 kernel dominance (92.0% at d = 5 → 99.33% at d = 10); Stage 30 E_act identity | **known** |
| r13 rational-direction usage at chance | none found | new but null |
| r14 one-±3 concentration | W20.2 Bragg extinction; W21.1′ thin-Bragg; Stage 13 n₃ ≤ 1 waves; Stage 40 M3-D1; Stage 38 D1-1 | known |
| r14 orientation law (±3 sum-free; co-oriented creation) | W19.3 ({±3} sum-free mod 7); Stage 16 sum-free cubic-skewness law; Stage 28 chiral and orientation observers; Stage 26 rooted orientation, 33 → 32 handedness loss | **known**; the specific co-oriented class table is a restatement |
| r14 parity balance / Γ-3 / F_c parity | Stage 29 R29-1 (coordinate-slab triple balance; saturated on linear codes per Stage 30) | known |
| r14 "codes ≈ random", null separations | Stage 29 Ceiling-1/2 (C_Pois and G_tree ghosts); Stage 30 2-point blindness; W21.3; W28.5 | known ceiling |
| Owner's E₈, octonion, Hopf, S³ → S² | sprint2_uor_spiralcore; c7_new_math cycle 37; frontier_v2 P3-H2/P4-H4; Seminar 4 | tested and closed |
| Owner's spin, magnetic, gyroscopic, chirality | Seminar 1 candidate 2 (E×B, gyroscopic flow); Socratic Step 7 (spin-b Hopf/Dirac, Coriolis); Stage 35 chiral flux; Stage 37 | tested and closed |
| Owner's phase / e^{iπ} / n + iπ | Stage 19 Wall 32 (phase-multiplicative no-go, d ≤ 4) | closed |
| Owner's golden ratio | Stage 30 R30-1 (jump at (√5−1)/2 = u₁(C₅)); MS-W4-3 (φ³ = 4.236 frustration) | known |
| Owner's tangent / sliding motion | Stage 26 cycle3_deformation; MS-W2-8 / MS-W4-5 (7/8 jamming); Seminar 1 Wall 4 | known |
| Owner's twistors, tilings, Penrose | Stage 21 routing_twistor; Stage 26 cycle3_twistor; Stage 41 twistor-Plücker; frontier_v2 Stage 4–5 quasicrystal / Bragg-star work | known |
| Owner's hyperbolic / Riemannian geometry | sprint2_noneuclidean (Lorentz/ℍ^d ≡ ϑ′) | closed |

**Net:** of everything this session produced, only these appear new:
- (a) C₃/C₉ in the Galois-silent list;
- (b) Lemma P and the AR reduction;
- (c) the negative answer to the routing-energy anomaly for product and joint kernels;
- (d) the null results r13 (rational directions) and r14 §7 (orientation creation rates);
- (e) the specific numbers of Lemma C1.

None of these moves Θ(C₇).

# Linear thread (Θ_lin < ϑ), lead's read for the next step (2026-12-16)
## Stage 39 T4 dossier (§1–2.7 read in full)
- **Setup:**
  - Edmonds normal form H = [I_r | M | B₃], with M ∈ GL_r(𝔽₇) edge-free (T₁^r ∩ M T₁^r = {0}, T₁ = {−1,0,1}).
  - Covered set Σ(M) = T₁^r + M T₁^r; hole set Z(M) = complement of Σ(M); hole Cayley graph G(M) = Cay(𝔽₇^r, Σ(M)∖{0}).
  - Bochner hole packing (S31-2C.1): ϑ̄^{m₃} ≤ ϑ′(G(M)), where ϑ̄ = 1 + sec(π/7) = 2.10992.
  - **Goal: ϑ′(G(M)) ≤ (F₀ − ε)^r for every edge-free M, with F₀ = ϑ²/7 = 1.572417.**
- **Already proved:**
  - T4-1: rank-s stability 7^{−s} F_g(M₀) ≤ F_g(M₀+Δ) ≤ 7^s F_g(M₀); and F_{g⋆}(M) = 0.61883^r for every edge-free M.
  - T4-2: GL₂ census — all holes lie on ⟨ξ*, z⟩ = ±3, so ϑ(G(M)) = ϑ̄ for hole-bearing 2×2 matrices.
  - T4-3: LP_tile collapses to F₀^r, so Bochner positivity is essential.
  - **T4-BUT:** M = [[M₁₁, Δ₁₂], [0, M₂₂]] ⇒ ϑ′(G(M)) ≤ ϑ′(G(M₁₁))·F₀^{r₂}, via the convolution dual W.
  - Cor SparseCol: t₀ clean column blocks give F₀^r·0.85336^{t₀}.
- **Open, T4-DenseV:** M = M_{H5}^{⊕t} + UVᵀ with dense V (t₀ = 0) and rank 0 < s < 0.0993 r, plus general non-block matrices with ℰ₂ ≥ 1. Empirically, dense shears crush the hole density 22× (0.414 → 0.019 at r = 6). The suggested route is a multi-coset Bochner dual over all 7^s shifts.
## Stage 40 Move 4 (key results read)
- The lifted-GPI relaxation Γ saturates F₀^r on dense shears (killer V = [1,2,1,3], [1,3,1,3,1,3]). This refutes Opus's "one block per unit of rank" (c* = 0.0815) as a proof route. **The true ϑ′(G(M)) on those shears is much smaller (2.35–3.77 at r = 4), so T4-DenseV itself is NOT refuted** (I checked; an apparent F₀⁴ saturation is the relaxation's value).
- M4-4 U-Erasure Barrier: every symmetric GPI split erases U and saturates F₀^r. Asymmetric GPI with |B₂| = 1, keeping all a-coordinates, beats F₀⁴ by 9.9–16.8%.
- Cor M4-AlignedDenseV: rank-1 shears with ≥ δt blocks aligned to (1,0) are killed (factor 0.95779^{k−1}).
- M4-3: exhaustive 3-D/4-D quotient classification.
## Stage 41 Move 4 (read)
- **Single-basis extremisers approach F₀:** sup over M of ϑ′(G(M))^{1/r} is ≥ 0.97344 F₀ at r = 4 (M_Opus) and ≥ 0.978739 F₀ at r = 6 (th_219, dense rank-1 shear). For Lovász ϑ it is 0.99784 F₀. Supermultiplicativity makes these universal floors. **T4-DenseV over a single fixed basis may therefore be false asymptotically.**
- **Edmonds re-pairing:** choosing another systematic basis [I | M′ | B₃′] of the SAME code sends M_Opus to ϑ̄² level (0.72823 F₀⁴) and th_219 to 0.72823 F₀⁶ (|Z| 12,950 → 5,350; Audit B found 4,494 holes, F₆ ≤ 0.6946). So the extremisers are bad-cut basis artefacts.
- **The stated Stage 42 target:**
  - (i) prove min over systematic bases M′ ~ H of ϑ′(G(M′)) ≤ c^r F₀^r with c < 1;
  - (ii) close Stage 32 Open Lemma S32-1-Main (A2-Blade proportional peel + quotient Nullstellensatz / R32-6 hyperplanes).
## Steps 12–13 (headline sections read)
- **Step 12 Core-Sum identity (basis-free, exact):** for every edge-free linear H ≤ 𝔽₇^d with dual V = H^⊥,
  |H| = ϑ^d / (1 + Σ_Core(V)), where Σ_Core(V) = Σ over nonzero ξ ∈ V ∩ {0,±1,±2}^d of u₁^{w₁(ξ)} u₂^{w₂(ξ)}, with u₁ = 0.80194 and u₂ = 0.35690.
  Hence **Θ_lin < ϑ ⟺ Σ_Core(H^⊥) ≥ e^{cd} − 1 for every edge-free H.** (I re-derived this: it is Poisson summation of h₇^{⊗d} over H.)
- Two-pole geometry (flat Dual-Bohr pole versus spiked coloop pole); Theorem B1 shortened-subcode factorisation; Theorem B3 Cauchy–Davenport rigidity.
- Edmonds minimisation brings th_219 to 0.6466 F₀⁶ (2,806 holes).
- MCMC minimax witnesses refute "pivot to a BUT subcode".
- DenseV shears were certified up to r = 22.
- **Step 13:** Core-only Schrijver duals (zero-±3 frequencies, cap K = 2) capture 87–100% of the gap through r = 8 at both poles. But the bare L² bound loses its exponential rate as r grows (0.982 → 0.993).
