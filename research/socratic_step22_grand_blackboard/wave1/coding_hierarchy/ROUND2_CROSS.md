# Step 22 Round 2 — seat \`coding_hierarchy\` ROUND2_CROSS (cross-pollination court)

**Seat:** coding_hierarchy (task-16) · **Date:** 2026-12-16 · **Anchor:** wick @ 110162c, CPU only
**Read:** ROUND1_SYNTHESIS.md + all 8 Wave-1 READMEs + peers' Round-2 files (geometry_fourier, type_lp_beyond, spectral_architect, rep_tracial_quantum, stat_mech, extremal_additive, wildcard_translator).
**New files this round (seat dir):** \`07_estd_dims.py\`, \`08_estd_transfer.py\`, \`09_estd_frame_m1.py\`, \`10_estd_frame_m2.py\`, \`11_r2_scalar_profile_fix.py\`, \`12_r2_fusion_passband_exactsize.py\`; \`estd_dims.json\`, \`estd_edges_T.npy\`, \`estd_edges_meta.json\`, \`estd_frame_m1_results.json\`, \`estd_frame_m2_results.json\`, \`r2_scalar_profile_fix.json\`, \`r2_fusion_passband_exactsize.json\`. README.md untouched. No running jobs.

## 0. Headline

- **ACCEPTED CORRECTION (my Round-1 number was not optimal):** the 1-dim-E scalar profile bound is **18.048229**, not 21.975837. \`spectral_architect\` found the witness y=½e_(V2,V3)+½e_(V3,V3)+; I verified it (λ=0.75, Δ=3/32, D_eff=10.6667, bound 18.04822903) and a 40-restart local optimiser confirms it is a local optimum. **Geometry_fourier's Round-2 A3 'confirmation of 21.975837' is wrong** (their QP scan has the defect of §A1). Conclusion unchanged: 18.05 ≫ LP 11.006916.
- **E=std frame-profile (H22-CH-2) first calculation IS tractable and was built:** 16 irreps, Σm_ω=19 (=13·1 + 3·2), 56 directed edges, all Hom_G multiplicities 1, T_e matrices of shapes 26×1×1, 12×1×2, 12×2×1, 6×2×2; build 0.2 s. **m=1 frame-profile optimum (found) = 39.817305** (λ=0.631007, Δ=0.031683); m=2/3/4 random frames never reach λ>s (best λ 0.156). So m=1 E=std is worse than the 1-dim-E scalar bound; H22-CH-2 is alive only for *structured* m≥2 frames (or a different W).
- **Attack on type_lp_beyond §A1:** their stated normalisation "X₀=1, Σ_m N_mX_m=7^d" is inconsistent: the code's X=φa has **X₀=M** (witness d=2: X₀=10), while ΣN_mX_m=7^d. Ratio 1.2553 unaffected (homogeneous). Documentation slip, verified.
- **Fusion (H22-006 × H22-003) run and negative:** the certified fixed-size (M=α_d) Delsarte-LP pass-band floor Pmin_d (ratios 1.024…1.021 × (θ/7)^d) inserted into geometry_fourier's BCK bound gives V_d < θ^d but only by ratios .992655,.997141,.999401,.999684,.999881 (d=1..5) — a gain that collapses far faster than the enumerated-P values (.947…). The only usable pass-band excess remains *actual-code* enumeration.
- **Top-3 ranking below (§4).** No job running.

## 1. Attacks on other seats' cards

### A1 — geometry_fourier R2 A3: the "confirmation" of 21.975837 is arithmetically wrong; correct scalar profile bound is 18.048229

They write (ROUND2_CROSS A3) "best = 21.97583683 for all four E = their 21.975837 to 1e−9 (no better profile)" and \`r2_check_coding_profile.json\`. Counterexample (found by \`spectral_architect\` R2 A2, verified here):
with my P,D (E=triv; \`n2_graph_results.json\`), take **y = ½ e_(V2,V3) + ½ e_(V3,V3)+** (indices 5 and 9).
Then S_ν = Σ_ω p_{ων} y_ω = [0,0,0,0,.125,.375,0,0,.125,.375], so λ = min_{ν:y_ν>0} S_ν/y_ν = **0.75**;
Δ = Σy²/D = 0.25/8 + 0.25/4 = **3/32**, D_eff = 10.6667; bound = (1−s)/(λ−s)·D_eff = **18.04822903**.
My 40-restart Nelder–Mead from this point returns 18.04822907 (its local optimum). Their cvxpy "QP scan over λ0" cannot see it for the same reason my first attempt did not: the constraint Pᵀy ≥ λy is satisfied by y∝D with λ(y)=1 for *every* λ≤1 (P has row sums 1), so "min Σy²/D s.t. Pᵀy≥λy" returns y∝D (Δ=1/49) for all λ and never reaches the boundary profile. Any scan of that form must add λ(y)=λ (disjunctive) or optimise the ratio directly.
**My own Round-1 claim "profile-optimised 21.975837" is retracted → 18.048229.** The card's conclusion (18.05 ≫ 11.0069) is unchanged.

### A2 — type_lp_beyond §A1 normalisation slip: X₀ = M (not 1); "Σ N_m X_m=7^d" still holds

README §A1: "X_m=(1/M)·avg_{ω∈O_m}|Ŝ(ω)|² = Σ_t a_t φ_m(t) (φ=K/N, **X₀=1**, Σ_m N_m X_m=7ᵈ)". Verified on the d=2 witness: X=φa gives **X[i0]=10=M** (not 1), and Σ_m N_m X_m=49=7^d. Both statements cannot hold together ("X₀=1" would force Σ=7^d/M). The implemented inequality in \`a05_grid_idem_cs.py\` uses the correct X (X₀=M), and the ratio is homogeneous in X, so the 1.2553 bound and the m=0 equality (which uses ΣN_mX_m=7^d) are unaffected. The README normalization line should be fixed before the card is quoted. (Minor; no conclusion changes.)

### A3 — attack on ROUND1's "H22-CH-2 is the one live external-import thread": the moving-subspace family now looks θ-ceilinged

Evidence from this seat: (i) at n=1 the **whole** representation-graph family (all admissible W: H-fixed ℓ₀ lives in triv⊕V1⊕V2⊕V3, all weightings scanned; E∈{triv,sign}) bottoms out at **3.384043 > θ=3.317667** (\`05_n1_Wscan.py\`); (ii) at n=2 the 1-dim-E scalar family gives 18.05 and E=std m=1 gives 39.82; (iii) cycle16 S16.1: the Haar-averaged 2-point matrix SDP on (D₇≀Sₙ,Sₙ) is θⁿ. Together: **Conjecture (ceiling): every representation-graph / frame-profile bound is ≥ θⁿ** (a moving rank-1/rank-m PD kernel argument; K=tr(P_xP_y) is a scalar PD kernel and F=(t−s)K is PD). Not proved. If true, H22-CH-2 can never reach 11.006916 and should be demoted regardless of any frame computation. First thing to try in Round 3 is a proof from the θ-SDP dual, not more frames.

### A4 (secondary) — H22-015's "finite-d roots below the chord" is not diagnostic for affineness
Confirmed rep_tracial_quantum's R2 A2: the mixed-LM QP is nonconvex (λ_min(M_{2,1})=−1.692) and active-set KKT is not a global certificate; finite-d Ψ^{1/d} are lower bounds on Θ_mix(θ) and the chord is also a lower bound — every consistent table has "roots below chord". No attack on the anchor 10.317667207394095 (I re-read their KKT equations; consistent with 7+θ). Ranked **open question only**.

## 2. Fusions

### H22-CH-F1 — pass-band × exact-size: H22-006 × H22-003 (first test RUN, negative)

**Claim (exact):** let Pmin_d := min P_pass over the Delsarte type-LP with fixed size Σa=α_d. Then
Pmin_d = (1.023648, 1.022594, 1.023789, 1.026812, 1.021471)×(θ/7)^d for d=1..5 (matches peers' numbers), and inserting the valid
P_null ≤ 1−Pmin_d into the signed BCK bound gives
**V_d = 3.2933, 10.97545, 36.4954, 121.1139, 401.8948** for d=1..5 = ratios **.992655, .997141, .999401, .999684, .999881** (all < θ^d, certified without enumeration).
**Type:** exact LP computation / fusion first test.
**Assumption broken (candidate):** "the exact-size α_d information (H22-003) plus the pass-band inequality (H22-006) supplies a certified δ_d and a BCK gain without enumerating independent sets".
**Nearest prior:** geometry_fourier H22-006 (bcK signed relaxation; their fixed-M ratios 1.024…), type_lp_beyond H22-003/H22-002 (Q-ψ type LP), geometry_fourier R2 (fixed-M minima).
**Path to Θ(C₇):** if min P_pass − (θ/7)^d were a uniform c^d>0 (or non-vanishing), the BCK slope law would give V_d<(θ−c')^d; the exact-size floor is only 1.02–1.03× and the BCK gain collapses (ratios above).
**First test (RUN, \`12_r2_fusion_passband_exactsize.py\`):** compute Pmin_d at Σa=α_d (scipy linprog on type_lp_beyond's data); insert P=1−Pmin_d into \`w1_bck_type_lp.max_fhat0\`; scan ε; compare with θ^d. Success: V_d<θ^d with non-shrinking gain.
**Calibration:** LP is the same object as type_lp_beyond/geometry_fourier; fixed-M ratios match their numbers to all printed digits; no G1 issue (d=1 value 3.2933 ≥ α=3; validity is LP-sound). No new spectral point.
**Result:** V_d<θ^d holds but the gain ratio →1 fast (0.74% at d=1 → 0.01% at d=5); worse than the measured-P BCK values (.947,.975,.983,.981,.987). **Fusion closed as a rate route**; only actual-code excess (enumeration) gave the bigger (still shrinking) numbers.

### H22-CH-F2 — (untested cross-question) frame-profile × mixed-LM: is there a "mixed-kernel" moving-subspace bound?
\`spectral_architect\` H22-015: Ψ_{2,1}(C7;1)=7+θ=10.317667 < θ²=11.006916 — a two-point quadratic-form bound below the Delsarte LP at d=2; my representation-graph/frame-profile family is ≥θ² (18.05, 39.82) and the n=1 scan is θ-ceilinged. **Sharp question:** is the mixed-LM kernel M_{2,1}=L_{u1}⊗(I+A) (or the family) realisable as a moving-subspace certificate (i.e. can the honeycomb frame-profile theorem be applied with the mixed-LM quadratic form replacing the Lovász kernel)? If no, then "moving-subspace is θ-ceilinged" does not apply to mixed-LM and H22-015 is the only 2-point route below LP. First test (cheap, not run): check whether M_{2,1} satisfies the frame-profile ansatz on the 16 E=std irreps (same 56-edge data, replace ell0/W by M's eigenstructure) — expected to fail because M_{2,1} is not a Gram kernel of a moving-projection family (it is only a quadratic form, not PD). Recorded as [Idea].

## 3. Updated own cards after Round 2

### H22-coding-hierarchy-1 — C₇² scalar representation-graph bound — State: refuted (for ansatz) — number corrected
Scalar (1-dim E) profile bound at W=V₁⊕V₁, s=0.3887395330: **18.048229** (y=½e_(V2,V3)+½e_(V3,V3)+, λ=.75, D_eff=10.6667); Perron λ=1, D_eff=49 → 49; single-vertex 21.9758. Still ≥ LP 11.006916. n=1 scan best 3.384043>θ. This is an honest correction of my Round-1 21.975837 (spectral_architect found the witness). **Unchanged verdict: cannot beat LP.**
### H22-coding-hierarchy-2 — E=std frame-profile (honeycomb Thm 6.4) — State: tested (first value), not refuted
**Transfer data (built, verified):** E=std (dim 2); Ω: 16 irreps; m_ω=dim Hom_H(E,V_ω): 13×1 + 2 for ω=(V1,V2),(V1,V3),(V2,V3), Σm=19; **56 edges** (ω→ν), **all Hom_G(V_ν, W⊗V_ω) multiplicities 1**; T_e: M_ω→M_ν (26×1×1, 12×1×2, 12×2×1, 6×2×2; 2 zero). Build 0.2 s; all isometric relations verified.
**m=1 frame-profile certificate** (A_ω∈M_ω, Σ|A_ω|²=1): best bound **39.817305** with λ=0.631007, Δ=0.031683 (q vector in \`estd_frame_m1_results.json\`; binding targets (sign,V1),(V1,V2)); 4000 random + Nelder–Mead. Valid certificate (λ>s; b constructed by the min-norm formula).
**m≥2:** 3000 random m=2 frames: all λ≤s (max λ=0.156); 1500 each m=3,4: no valid frame. Random search cannot find higher-m frames; **structured m≥2 not tried**.
**Disposition:** H22-CH-2 is weakened but open: m=1 is far worse than the scalar family; only a structured m≥2 frame (or a different W, e.g. product kernel) could compete. Together with the θ-ceiling conjecture (A3) this is now lower priority.
**Code fix recorded:** in 02_n2_repdata.py the H=std matrices for π=1 had been set to the plain swap (not a homomorphism); fixed to diag((−1)^b1,(−1)^b2)·swap. The character is unchanged (trace 0), so the Round-1 branching table is unchanged (re-verified), and the fixed std representation is a homomorphism (0 bad pairs).

## 4. Top-3 ranking of the whole board after Round 2 (1 line)

**1. H22-repTQ-1 (tracial n=4; reduction ready, no size obstacle) · 2. H22-001 (weighted-pentagon fixed-type gap) · 3. H22-015 (mixed-LM affineness)** — runner-up H22-CH-2 (only if a structured m≥2 frame or the θ-ceiling proof breaks); H22-006 is withdrawn (LP-implied).

## 5. Highest-value next step from this seat

Prove or refute the **θ-ceiling conjecture** for moving-subspace/frame-profile bounds (if true, H22-CH-2 dies and the board is left with the three cards above). Cheapest: attempt to build, from a frame-profile certificate, a feasible dual matrix M for the theta SDP (support on edges∪diag) with λ_max(M) ≤ the certificate bound. Until then: do not spend more time on scalar profiles; if E=std is pursued, initialise m=2 from pairs of m=1 candidates on the two multiplicity-2 blocks (V1,V2),(V1,V3),(V2,V3) — but the m=1 number 39.82 is not encouraging.