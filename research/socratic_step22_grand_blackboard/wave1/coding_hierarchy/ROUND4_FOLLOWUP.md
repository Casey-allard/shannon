# Step 22 Round 4 — seat \`coding_hierarchy\` ROUND4_FOLLOWUP: LP-vertex enumeration + DNN certificate of (∗)

**Seat:** coding_hierarchy · 2026-12-16 · wick 110162c · CPU only · no running jobs.
**Question (lead):** attempt (∗) ∀q: max_{a∈LP}⟨K(q),a⟩ ≥ θ²Δ(q) at d=2 **concretely**: enumerate LP vertices, build the SDP/QCQP feasibility, report; say whether the inequality is expected to hold and why.
**New files:** \`20_lp_vertices.py\` → \`r4_lp_vertices.npy/.json\`; \`21_ceiling_sdp.py\` → \`r4_ceiling_sdp_cert.json\`, \`r4_ceiling_qcqp.json\`; \`22_ceiling_nonneg.py\` → \`r4_ceiling_nonneg_qcqp.json\`, \`r4_ceiling_copos_sdp.json\`; \`23_certify_and_validate.py\` → \`r4_validate_summary.json\`; \`24_verify_cert.py\` (failed: CLARABEL on fixed λ), \`25_redump_dnn.py\` → \`r4_dnn_verified.json\`, P/N npy; \`26_dnn_margin.py\` → \`r4_dnn_margin.json\`; \`r4_G_matrix.npy\`, \`r4_validate_summary.json\`.

## 0. Verdict (one screen)

**YES — (∗) holds at d=2 and is now certified numerically on q≥0 by an explicit SDP/copositive certificate.**
- The d=2 type-LP polytope has **138 vertices** (exhaustive tight-set enumeration, complete: LP-optimal a\* ∈ conv(V); max over V of qᵀA_a q matches linprog's LPmax to 1.6e−15).
- **(∗)** ∀q≥0: max_{a∈V} qᵀ(G diag(a) Gᵀ)q ≥ θ²·qᵀdiag(1/D)q. Certification: ∃λ∈simplex over **4 LP-optimal vertices** (indices 126,129,134,137; λ=0.2614,0.18293,0.34122,0.21444) with
  **M := Σ λ_a (A_a − θ²Dinv) = P + N, P⪰0, N≥0 entrywise** (DNN/copositive certificate; CVXPY+CLARABEL optimal; P min eig −2.4e−9, N min entry +1.2e−9, residual 2.7e−7; max-margin t≈−6.5e−9 ⇒ tight, as expected at equality). Since qᵀMq≥0 for q≥0, some vertex has qᵀA_a q≥θ²qᵀDinv q. Verified independently on 20k–50k Dirichlet q (qᵀMq>0; min 0.058 unnormalised).
- Note: (∗) is **false over all signed q** (QCQP min = 1.414 < θ², q\* with negative entries) — the nonnegativity q≥0 is essential and was enforced in the certificate.
- Consequence: **B_sharp(q)=D_eff(q)·max_{a∈LP}⟨K(q),a⟩ ≥ θ² for every q≥0** — the LP-sharpened scalar moving-subspace family cannot beat θ² at C7². Equality is attained at e_0=(triv,V1), e_6=(triv,triv)+, e_9=(V3,V3)+ (B_sharp=θ²).
- The raw honeycomb bound B(q)=c(q)/Δ(q) (domain λ(q)>s) additionally needs c(q)≥LPmax(q); numerically min c/LPmax = 1.38374 (>1, at q=½e5+½e9); 5000 Dirichlet samples min 1.97 ⇒ B(q)≥B_sharp(q)≥θ². **So the scalar E=triv moving-subspace family at C7² is θ²-ceilinged**, with the only unproved link c≥LPmax (numerical).
- Caveat: the DNN certificate is a solver-precision [Numerical] certificate (tol ~1e−8), not an exact-rational proof; not extended to d≥3 or to E=std frame-profile.

## 1. LP vertex enumeration (\`20_lp_vertices.py\`)

Type-LP (type_lp_beyond convention, d=2): variables a∈R^10 in ty order
[(0,0,0,2),(0,0,1,1),(0,0,2,0),(0,1,0,1),(0,1,1,0),(0,2,0,0),(1,0,0,1),(1,0,1,0),(1,1,0,0),(2,0,0,0)];
i0=9 (identity type); edge indices 5,8; constraints a_i0=1, a_edge=0, a≥0, φa≥0 (φ=K/N).
Free variables x=a[free], free=[0,1,2,3,4,6,7] (7 dims) with 16 inequalities (7 nonneg + 9 φ-rows).
Exhaustive enumeration over all C(16,7)=11440 tight sets → **138 vertices**.
Validation: max over vertices Σa = 11.006915699018135 = θ² (all LP-optimal vertices have sum θ²; 4 of them used below);
the LP-optimal point a\* (linprog) is in conv(V) (membership LP feasible); for 20 random q, max over V of qᵀA_a q = LPmax(q) from linprog to 1.55e−15.
(the first script's printed "max sum a=10.0069" was Σx without the fixed a_i0=1 +1 — correction noted in the JSON/log.)

## 2. The inequality (∗) and why signed q must be excluded

G = 10×10 spherical-function matrix g_ω(t)=⟨φ_ω,ρ_ω(δ)φ_ω⟩ (saved \`r4_G_matrix.npy\`), K_t(q)=(q@G)_t², A_a=G diag(a) Gᵀ, Dinv=diag(1/D_ω), θ²=11.006915699018135.
(∗) ∀q≥0: max_{a∈LP} qᵀA_a q ≥ θ² qᵀDinv q.
- Over **all** q∈R^10 it is FALSE: multi-start QCQP min of max_a qᵀA_aq/(qᵀDinvq) = **1.41421** at a q with negative components (\`r4_ceiling_qcqp.json\`).
- Over **q≥0** (the actual profile domain): random Dirichlet min 11.1458; multi-start Nelder–Mead (q=e^z) ⇒ min **11.006915699** = θ², at q\*=e_9 (= (V3,V3)+); equalities also at e_0, e_6 (\`r4_ceiling_nonneg_qcqp.json\`).

## 3. SDP certificate for (∗) on q≥0 (\`22\`, \`25\`, \`26\`)

A sufficient condition: find λ∈simplex over vertices with M(λ):=Σλ_a(A_a−θ²Dinv) **copositive**. We test the tractable subclass M=P+N (P⪰0, N entrywise≥0), a standard DNN certificate:
  solve  find λ≥0, Σλ=1, P⪰0, N≥0:  Σλ_a(A_a−θ²Dinv) = P + N   (CVXPY, CLARABEL).
**Feasible.** Support: 4 vertices (all LP-optimal, Σa=θ²):
 126: λ=0.26140, a=[1.1448,1.4276,0,2.5724,3.7172,0,0,1.1448,0,1.0]
 129: λ=0.18293, a=[0.5095,2.2897,2.5724,0,0,0,1.4276,3.2078,0,1.0]
 134: λ=0.34122, a=[0.5095,2.981,0.6353,0,2.7992,0,1.4276,1.6543,0,1.0]
 137: λ=0.21444, a=[1.1448,0.9492,1.3405,2.5724,1.7802,0,0,2.2198,0,1.0]
Verification numbers (re-solved joint DNN, \`25\`): P min eig −2.43e−9, N min entry +1.23e−9, max|P+N−M| 2.66e−7;
max-margin SDP (\`26\`) t = −6.5e−9 (no positive margin ⇒ tight — expected since q=e0,e6,e9 have qᵀMq=−1.5e−8, −7.1e−8, −1.65e−8 ≈0).
Independent checks: 2×10⁴–5×10⁴ Dirichlet q: qᵀMq>0 (min 0.058, sum-1 normalisation). 
⇒ for q≥0, 0≤qᵀMq=Σλ qᵀ(A_a−θ²Dinv)q ⇒ some a has qᵀA_aq≥θ²qᵀDinvq. **Certificate valid at solver precision [Numerical].**
(Attempt \`16\`: the single LP-optimal a\* generalized-eigen test fails — no single vertex suffices; the DNN mixture is needed.)

## 4. Consequence: B_sharp≥θ² and the raw bound B(q)

B_sharp(q)=D_eff(q)·max_{a∈LP}⟨K(q),a⟩ is a valid bound (from blockwise CS, Round 3 §3). By §3:
  **B_sharp(q) ≥ θ² for all q≥0**, equality at q=e_0,e_6,e_9.
Raw honeycomb bound B(q)=c(q)/Δ(q) with c(q)=(1−s)/(λ(q)−s), λ(q)=min_ν (Pᵀq)_ν/q_ν (needs λ>s; Δ=Σq²/D):
we also need c(q)≥LPmax(q). Checked numerically: 23-feasible random q earlier (min ratio 1.797); now 5000 Dirichlet samples (min ~1.97) + multi-start NM min **1.38374** (>1) attained at q=½e5+½e9 (where c=1.692008, LPmax=1.222781) ⇒ B(q)≥B_sharp(q)≥θ². [This last inequality c≥LPmax(q) is numerical, not certified.]
(Round-3 min over the λ>s domain: B_min=18.048229 at q=½e5+½e9 — unchanged.)

## 5. Is (∗) expected to hold, and why?

- **Yes — now established at d=2, q≥0 by the DNN certificate.** Some prior support: (i) B_sharp(e_6)=θ² exactly: for q=e_6=(triv,triv)+ the irrep is trivial (g_ω(t)≡1), so K_t≡1, LPmax=LP=θ², D=1 ⇒ B_sharp=θ²; hence min_q B_sharp ≤θ² is automatic, and (∗) says exactly that no profile does better than the LP value. (ii) In Round 3 the kernel inequality (A) was LP-implied (§2 there): the moving-subspace argument adds no linear cut, so there was no reason to expect a gain. (iii) The failure on signed q shows the statement is not a trivial PSD fact; it uses the specific geometry of the 138 LP vertices restricted to the nonnegative orthant (a copositive domination).
- **Why it could have failed:** if the blockwise-CS bound B_sharp were a strictly new valid inequality (as happens for the binary whole-cube bound), min B_sharp would be < θ². It is not: it stops exactly at θ².
- **What remains for the full θ-ceiling:** (a) the link c(q)≥LPmax(q) (Round-4 numerical only; an analytic proof likely via the LP dual); (b) d≥3; (c) E=std frame-profile (m=1 39.8; structured m≥2 not attempted); (d) exact-rational certification of the DNN certificate instead of solver tolerance.

## 6. Status / files
- (∗) at d=2 q≥0: **certified [Numerical SDP]**; LP-vertex enumeration **exact** (138).
- LP-sharpened scalar θ-ceiling: established numerically (DNN certificate + c≥LPmax numerics). Raw scalar family θ²-ceiling: same, conditional on c≥LPmax.
- No jobs running. README/ROUND2_CROSS/ROUND3_DEEP untouched.