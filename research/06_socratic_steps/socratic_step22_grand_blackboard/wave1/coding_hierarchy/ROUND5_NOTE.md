# Step 22 Round 5 — coding_hierarchy ROUND5_NOTE: θ-ceiling d=3 certified; rational λ; cross-pollination

**Seat:** coding_hierarchy · 2026-12-16 · wick 110162c · CPU only · no running jobs.
**Read:** ROUND4_SYNTHESIS.md, HYPOTHESIS_LEDGER/BLACKBOARD, rep_tracial_quantum/ROUND5_TRAcial.md, spectral_architect/ROUND4_FOLLOWUP.md.
**New files:** \`27_d3_scheme.py\`, \`28_d3_scheme_build.py\`, \`29_d3_setup.py\`, \`30_d3_cutting_plane.py\`, \`31_rational_lambda.py\`; \`r4_G3.npy\`, \`r4_D3.npy\`, \`r4_d3_phi.npy\`, \`r4_d3_cert.json\`, \`r4_d3_cut_status.json\`.

## 0. Verdict

- **(a) d=3 θ-ceiling: CERTIFIED [Numerical] — the d=2 certificate extends.** d=3 orbital scheme: 20 types, commutative (all 190 commutator pairs vanish; 20 eigenspaces → Gelfand); dims D3=[6,8,6,1,12,24,8,24,12,24,48,12,24,24,24,24,24,6,24,8] (Σ=343); G3 from the eigenmatrix; **d=3 Delsarte LP = θ³ = 36.517283269183736** (matches θ³ exactly).
  **Cutting-plane certificate** (NO vertex enumeration needed): start with 16 LP-optimal vertices (Σa optimizer + 15 random-objective optima); DNN SDP (M=Σλ(A_a−θ³Dinv)=P+N, P⪰0, N≥0) is feasible with **support on just 2 vertices**, λ=0.58764/0.41236. Fixed-λ re-solve: P min eig −2.2e−8, N min 0.0 (boundary), residual 3.5e−8. Independent: 20k Dirichlet q → min ratio 37.90 > θ³; q=e_triv gives θ³ exactly; signed q fails too (random signed min 13.31 < θ³). ⇒ (∗_3) ∀q≥0 certified.
- **(b) rational λ: YES; exact P,N: not done.** d=2: λ=(1/4,1/5,7/20,1/5) (on the 4 support vertices) is DNN-feasible; 200/200 random denominator-20 lattice λ around it feasible. d=3: λ=(3/5,2/5) feasible. But the canonical spectral split fails: N=M−P_+ has negative entries (d=2 min −1.47; d=3 −2.65) — a genuine SDP/DNN decomposition is needed. P,N remain floating; exact rational P,N in Q(ζ7) not constructed (see §2).
- **(c) cross-pollination:** the "LP-sharpened" template is specific to inequalities **linear in the inner distribution a** (2-point type data); the mixed-LM kernel is a quadratic form min_p pᵀM_{d,k}p, not an inner-distribution linear functional — no literal shared template (so the moving-subspace θ-ceiling does not transfer to mixed-LM; indeed mixed-LM beats LP: Ψ₂,₁=10.3177<θ²). Whether every scalar (inner-distribution-linear) profile family is θ-ceilinged is open; at d=2 the certificate's extra inequality was LP-implied, so the ceiling there is a consequence of LP tightness.

## 1. (a) d=3 extension in detail

**Scheme.** On Z7³: 20 orbital types = multisets of |delta| (equiv. 4-part compositions of 3); all 190 pairs of orbital matrices commute; generic combination has 20 eigenspaces → commutative association scheme / Gelfand. Eigenmatrix P_{ω,t}=N_t g_ω(t) (validated at d=2 against r4_G_matrix.npy), G3=P3/Nt (20×20; unrounded algebraic eigenvalues). D_ω = cluster sizes (dim V_ω; same convention as d=2: dims sum 343).
**LP data** from type_lp_beyond \`data(3)\`: ty 20 (i0=19, edges indices 9,15,18); φ (20×20). linprog max Σa = **36.517283269183736**; θ³=36.51728326918372.
**Cutting-plane loop** (\`30\`): SDP feasible at iteration 0, so no violation iteration was needed. Support 2/16 vertices: v0 (Σa-optimal) weight .58764, v15 weight .41236. (Vertex enumeration at d=3 is hopeless — C(35,16) — the cutting plane avoided it.)
**Verification:** fixed-λ DNN (CLARABEL) status optimal, P min eig −2.23e−8, N min 0.0, residual 3.47e−8; 20000 Dirichlet q: min max_a qᵀA_aq/(qᵀDinvq)=37.900 >36.517; q at trivial irrep (D_ω=1; K_t≡1) = θ³ exactly (so min ≤θ³ is automatic as at d=2). Signed q: random min 13.31 (2-vertex) / 17.69 (16-vertex) < θ³ → nonnegativity essential again.
**What breaks at d=4:** n=35 types; X=Z7⁴ 2401 points; 35 dense 2401² matrices (~1.6 GB) and 2401³ diagonalisation; no vertex enumeration. Cutting-plane could in principle run (LP in 35 dims, K from scheme eigenmatrix), not attempted this sitting.

## 2. (b) rational / exact status

- rational λ exists as above (we did not search for a *simple* exact proof; rational λ is only one input).
- P,N decomposition is the bottleneck: the naive spectral split does not work (N negative entries), and the CLARABEL solution is floating at ~1e−8 margins (tight at equality points).
- To make it exact: represent G3 (or G2) and θ² in Q(ζ7), fix rational λ, find rational (in Q(ζ7)) P,N by rationalising the SDP solution, verify P PSD by exact LDLᵀ and N≥0 by exact sign. Not done (one sitting).
- Note: (∗) is tight at q=e_triv (and at 2 further d=2 profiles) → any exact certificate must be boundary.

## 3. (c) cross-pollination: mixed-LM / general θ-ceiling

- Moving-subspace LP-sharpening: B_sharp(q)=D_eff(q)·max_{a∈LP}⟨K(q),a⟩ — possible because the honeycomb inequality is **linear in the inner distribution a**. Mixed-LM Ψ_{d,k}=(min_{p∈Δ}pᵀM_{d,k}p)^{-1} is a quadratic form in a probability vector p; its input is not an inner distribution, so "LP-sharpened" has no literal analogue. Mixed-LM is genuinely stronger than LP (Ψ₂,₁=10.3177 < θ²=11.0069); the θ-ceiling does NOT apply to it.
- Is the θ-ceiling a general theorem for all scalar profile families? The data support: at d=2,3 the LP-sharpened scalar moving-subspace family has inf=θ^d; at d=2 the extra inequality (A) is LP-implied (max LP ⟨K,a⟩=1.2228<c=1.6920), so the ceiling = "LP has no gap for these 2-point tests". We do NOT have a proof for general q/family; the natural conjecture is: for every d, min_{q≥0} D_eff(q)max_{a∈LP}⟨K(q),a⟩=θ^d, certified as at d=2,3 by a small DNN certificate over LP-optimal vertices.

## 4. Disposition
- H22-CH-2 (θ-ceiling): d=2 [certified, Round4], d=3 [certified, this round], both numerical (solver tolerance); d≥4 open; rationale for expectation: LP-sharpened inf=θ^d at d=2,3; trivial-irrep profile always attains θ^d; the sharpening inequality is LP-implied at d=2.
- Next: exact rational certification; d=4 cutting plane if cheap; no other seat dependency.