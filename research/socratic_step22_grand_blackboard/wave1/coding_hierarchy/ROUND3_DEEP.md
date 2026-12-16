# Step 22 Round 3 — seat \`coding_hierarchy\` ROUND3_DEEP: θ-ceiling for the moving-subspace bound at C7²

**Seat:** coding_hierarchy (task-16) · **Date:** 2026-12-16 · **Anchor:** wick 110162c, CPU only ≤8 threads.
**Question (lead):** prove/refute the θ-ceiling conjecture (can any moving-subspace / frame-profile bound beat θ(C7)?); attempt a θ-SDP dual M from the certificate, or a structured m≥2 frame beating LP 11.0069 at C7².
**New files:** \`13_theta_dual_from_cert.py\` → \`r3_F_K.npy\`; \`14_theta_lp_test.py\` (buggy — unbounded, superseded), \`14b_debug_lp.py\`, \`14c_theta_lp_test.py\` → \`r3_theta_lp_test.json\`; \`15_sharp_bound_opt.py\` → \`r3_sharp_bound_opt.json\`; \`16_sharp_ceiling_cert.py\` → \`r3_sharp_ceiling_cert.json\`; \`17_ceiling_check_all_q.py\` → \`r3_ceiling_check_all_q.json\`; \`18_min_B_over_q.py\` → \`r3_minB_over_q.json\`; \`19_sharp_landscape.py\` → \`r3_sharp_landscape.json\`. **No running jobs.**

## 0. Verdict (one screen) — partial theorem, no full proof, no counterexample

- **No proof and no counterexample of the general θ-ceiling conjecture.** We settle the scalar E=triv family at C7² after *optimal combination with the Delsarte LP*:
  - **Delsarte LP = θ² = 11.006915699** in the 10-orbital type scheme (verified independently, \`14c\`).
  - **The certificate's key inequality is LP-implied.** At the 18.048-profile, K_t gives max over the LP-feasible set ⟨K,a⟩ = **1.2227851398 < c=(1−s)/(λ−s)=1.6920214716**. Adding it leaves the LP value unchanged. So the moving-subspace certificate adds no cut in the type-LP dual.
  - **Sharpened bound.** For any profile q, using only the blockwise Cauchy–Schwarz half of the proof: N ≤ Δ(q)^{-1}·max_{a∈LP}⟨K(q),a⟩ = D_eff(q)·max_{a∈LP}⟨K(q),a⟩ =: **B_sharp(q)** (valid because a code's inner distribution a is LP-feasible). Its **minimum over q is θ² = 11.006915699**, attained at q=e_(triv,V1), e_(triv,triv)+, e_(V3,V3)+ (B_sharp=θ² exactly); random min 12.155. For the 18.048 profile B_sharp=**13.043041**. ⇒ **no LP-sharpened scalar moving-subspace bound can beat θ² at C7²** [Numerical; multi-start NM + 2000 random + all e_i].
  - **Direct θ-dual construction fails to certify.** M(c)=J−cF+c(1−s)d_E·I (F=(t−s)K, from the proof) has M_xx=1, M_xy≥1 on nonedges ⇒ θ≤λmax(M(c)). min_c λmax = **18.11754** at c=29.46 vs B=18.048229 — 0.38% above; not a proof. (A generalized-eigen "a* certificate" was tried and **fails**: eigenvalues of (G diag(a*) Gᵀ, θ²diag(1/D)) are 0,0,0,.567,.707,1.558,1.589,1.659,1.841,4.452 — not ≥1.)
  - Raw scalar family: min_q B(q)=18.048229 (40+ restarts; same as spectral_architect's witness) — no q found below; **e_std m≥2 structured search not attempted this round** (m=1 best 39.817 stands).
- **Conclusion:** the θ-ceiling holds *numerically* for the LP-sharpened scalar family (inf = θ² exactly); the raw family inf (18.048) > θ². We do not have a proof for arbitrary G or arbitrary frame-profile certificates.

## 1. The theta SDP in the C7² orphan scheme (calibration)

G=D7≀S2 on X=Z7²; 10 orbitals = multisets of |delta| in {0,1,2,3}:
ty (type_lp_beyond order) = [(0,0,0,2),(0,0,1,1),(0,0,2,0),(0,1,0,1),(0,1,1,0),(0,2,0,0),(1,0,0,1),(1,0,1,0),(1,1,0,0),(2,0,0,0)], orbit sizes N_t=[4,8,4,4,8,4,4,4,4,1], i0=9 (type (0,0,0,0)), edge types = indices 5,8 (i.e. (0,2,0,0)=type(1,1) and (1,1,0,0)=type(1,0)).
Delsarte LP: max Σ_t a_t s.t. a_i0=1, a_edge=0, a≥0, φa≥0 (φ=K/N, type_lp_beyond convention). Result **11.006915699018126** = θ²=11.006915699018135 (\`14c\`). So at C7² the θ SDP reduces to this LP.

## 2. The certificate kernel inequality is LP-implied (16.048 point)

At the 18.048 profile q = ½e_5 + ½e_9 (om=(triv,V1),…,(V3,V3)+; spectral_architect's witness), K_t(q)=tr(P_xP_y) on the 10 orbital types
= [0.00199,0.00607,0.00748,0.00077,0.01268,0.25615,0.00012,0.05875,0.53488,1.0] (their ty order).
The proof yields Σ_t a_t K_t ≤ c(q)=(1−s)/(λ−s)=1.69202147. We computed:
 max over LP-feasible a of Σa_tK_t = **1.2227851398** (< c), min = 1.0000000001.
Adding Σa_tK_t≤c to the LP leaves max Σa_t = **11.0069156990** (unchanged, \`r3_theta_lp_test.json\`).
⇒ the "extra" inequality produced by the moving-subspace argument is already a consequence of Delsarte LP positivity; no new cut.

## 3. Sharpened bound B_sharp(q) and its θ² ceiling [Numerical]

From the proof, for the inner distribution a of any code C (LP-feasible: a_0=1, a_edge=0, φa≥0):
  N = |C| ≤ Δ(q)^{-1} · Σ_t a_t K_t(q) / d_E  with Δ=Σ q_ω²/D_ω, d_E=1, K_t(q)=(Σ_ω q_ω g_ω(t))²,
  g_ω(t)=⟨φ_ω, ρ_ω(δ)φ_ω⟩  (spherical functions; g-matrix 10×10 from the E=triv φ).
This (blockwise CS + K) is valid for every profile q, independent of λ(q)>s.
**B_sharp(q) := D_eff(q)·max_{a∈LP}⟨K(q),a⟩** is a valid upper bound on α(C7²).

Numbers (\`15\`, \`18\`, \`19\`):
- q=½e5+½e9 (18.048 profile): B_sharp = 13.043041 (LPmax 1.222785, D_eff 10.6667).
- Single-type profiles e_i: B_sharp = [11.006916, 21.359336, 17.786703, 20.505187, 15.905454, 17.115293, 11.006916, 14.454731, 26.613564, 11.006916].
  **Three profiles attain θ² exactly**: e_(triv,V1), e_(triv,triv)+, e_(V3,V3)+.
- 200 Dirichlet random q: min 12.154973, median 27.254.
- Multi-start Nelder–Mead (20 starts from q0/uniform/random) on B_sharp(q) → **best = 11.006915699018117 = θ²** at q=e_(V3,V3)+ (LPmax 2.7517289, Δ=1/4).
- 23 feasible random q tested for c(q)≥LPmax(q): no violation (min ratio 1.797) — consistent with B(q)≥B_sharp(q), i.e. the LP-sharpened family contains the raw family.

**Conclusion (numerical):** min over all scalar profiles of the LP-sharpened moving-subspace bound = θ² exactly; the sharpened family cannot beat Delsarte LP at C7². (The raw family's min is 18.048; 18.048 ≫ 11.0069.)

## 4. Attempted θ-SDP dual from the certificate (fails by 0.38%)

F=(t−s)K is PSD (min eig −2.4e−16, diag (1−s)=0.61126), F≤0 on nonedges (max −4.1e−5), F_xx=(1−s)d_E.
For any c>0, **M(c)=J−cF+c(1−s)d_E·I** has M_xx=1 and M_xy≥1 on all nonedges ⇒ θ ≤ λmax(M(c)) for every c.
Scanning c: min_c λmax(M(c)) = **18.11754368** at c=29.46 (e.g. c=1 → 47.95, c=10 → …; \`13\`).
vs B=18.048229: the construction is 0.38% above the bound — it **does not** prove θ≤B (we already know θ=11.007 independently).
Why it misses: M(c) uses F only via a scalar shift; the proof's bound uses the blockwise trace CS (Σ_ω (trΠ_ωΣP)²/D_ω), which is stronger than the global trace CS. A refined dual would need to encode the block traces (not attempted).
(A generalized-eigen test of an "a* certificate": with LP-optimal a*, the matrix G diag(a*) Gᵀ vs θ²diag(1/D) has generalized eigenvalues 0,0,0,0.567,0.7071,1.5576,1.5888,1.6588,1.8412,4.4517 — NOT ≥1, so a* is not a certificate. It has 3 zero entries (types 3,5,8); a single LP vertex cannot certify the quadratic inequality.)

## 5. Obstruction / what a proof would need

To prove the general θ-ceiling for the scalar C7² family it suffices to show
  (∗) for all q: max_{a∈LP}⟨K(q),a⟩ ≥ θ²·Δ(q)   [we have the numerical evidence above].
The max is over the vertices of the 10-dim LP polygon. A rigorous route: enumerate the LP vertices (finite) and verify the finite collection of quadratic-form inequalities
  max_j qᵀ (G diag(a^{(j)}) Gᵀ) q ≥ θ² qᵀ diag(1/D) q  ∀q
(an SDP/nonconvex-feasibility check); or exhibit for each q a dual-feasible LP point giving α≤θ²Δ(q).
What the certificate alone gives is weaker: only the c-inequality (A) which is LP-implied (§2).
For E=std / frame-profile certificates nothing here applies: m=2 structured search not done; the frame-profile bound at m=1 is 39.817 (worse than scalar), so any hope is in structured m≥2 frames (or a different W).

## 6. Status summary
- θ-ceiling conjecture: **not proven, not refuted.** New [Numerical] evidence at C7²: LP-sharpened scalar family min = θ² exactly (3 attaining profiles); raw scalar family min = 18.048229.
- Delsarte LP=θ² and the LP-impliedness of the certificate inequality are exact/LP-verified.
- θ-dual construction M(c): explicit feasible family giving 18.1175; 0.38% gap; no proof.
- Next cheapest: enumerate LP vertices and certify (∗); then attempt a structured m≥2 frame only if (∗) fails. No jobs running.