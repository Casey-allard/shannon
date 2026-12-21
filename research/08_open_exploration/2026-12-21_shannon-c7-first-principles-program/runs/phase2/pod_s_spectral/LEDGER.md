# Pod S — Phase 2 LEDGER (task-61, tree-6be26c8968d658d3)

Statuses: **PROVED**, **VERIFIED**, **FALSIFIED/RIGOROUS**, **NUMERICAL**,
**EVIDENCE**, **OPEN**, **KILLED**. All writes under `runs/phase2/pod_s_spectral/`.

| # | Item | Status | Evidence / exact reason |
| --- | --- | --- | --- |
| Q1 | **Reflexive hom-density identity** `t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|}` exactly strong-product multiplicative (`I+A_{G⊠H}=(I+A_G)⊗(I+A_H)`) | PROVED + VERIFIED exact | lead notes §1, w2, w5 hom_density_cert: t(K2,C5)=3/5, t(K2,C5²)=9/25, C7=3/7, C7²=9/49; exact rational counts. |
| Q2 | **Complement hom densities multiplicative?** | FALSIFIED | not multiplicative: t(K2,C5bar)=2/5, t(K2,(C5²)bar)=16/25 ≠4/25 (normalization 2|E|/n²); lead corrected. |
| Q3 | Positive-exponent reflexive monomials `f≥α` | KILLED (exact) | f(K̄_m)→0<m or f≡1; elementary proof w2/lead. |
| Q4 | Single negative monomials e.g. `1/t(K2,G^refl)` | KILLED (exact) | C5 5/3<2, C7 7/3<3; monotonicity counterexample t_K2(C5)=3/5>3/7=t_K2(C7) for C5≤_cC7; w5 `K2⊔K1≤_cP3` 9/5>9/7. |
| Q5 | **Reflexive monomial LP over all 38 connected F≤5** | optimum f(C7)=3.5 (NUMERICAL LP; exact identity explains) | w2 161-graph testbed + corrected G27: f(C7)=3.5 for lead 9-F and all-F≤5; adding K4/diamond/paw keeps 3.5. w5 reproduces dual/marginals/complementarity ~1e-15; exponents nonunique/ill-conditioned; no exact rational proof. |
| Q6 | **Exact C6→C7 identity for F≤5** `hom(F,C7^refl)=(7/6)hom(F,C6^refl)`, `t_F(C7)=t_F(C6)(6/7)^{d_F}` | PROVED/VERIFIED exact | all 31 connected loopless F≤5 exact integer checks (w2/w5); fails first at F=C6: 858,987 vs 1001; forces any such monomial with f(C6)≥3 and edgeless exponent≥1 to have f(C7)≥7/2. |
| Q7 | Reflexive monomial LP with larger F `{C6..C9,P6..P8}` | sub-θ finite-testbed point, but **FALSIFIED globally** | LP drops to √10=3.16228; with Θ_lo constraint →3.25884075. w5 exact disjoint-union counterexamples: extended LP `K2⊔K1⊔K1` f≈0.187<3, `P3⊔K1` f≈1.470<3; lead 9-F `K3⊔K1`≈0.590<2; connected monotonicity violations `conn5_2→conn5_8`: 3.1799>2.5992, extended 4.1118>4.0000. INVALID. |
| Q8 | Ordinary loopless hom-density monomials | KILLED (exact) | t_F(K1)=0 for edge-F, t_F(Kbar_m)=0 or1; no normalized cohom-monotone α upper bound (w2 proof). |
| Q9 | **Catalytic closure** inf/sup_H F(G⊠H)/F(H) | PROVED identities; no new point | multiplicative F→both =F; submultiplicative F→sup=F; supermultiplicative F→inf=F; θ,χ̄_f,H_f unchanged; α/ρ2 trivial inf; F^p fails validity (θ^{1/2}(C5)=1.495<2). |
| Q10 | **Target/cover closure** f_β(G)=inf{β(T):G≤_cT} | theory proved; β=Φ_box KILLED exact | always cohom-monotone; equals β if β monotone; valid monotone submult normalized Θ-upper bound if β submult,≥α,infβ=1. Φ_box: f_β(C7)=3 but submult would give f(C7²)≤9 contradicting α(C7²)=10. |
| Q11 | Operator norm `‖I+A_G‖_op` / `|V|/(1+ρ)` | KILLED | exactly multiplicative but K̄_m gives 1<m; C5 5/3<2. |
| Q12 | **Weighted-type / Vrana formal** strict C5 type gap → spectral point on C5[q] only; no C7 conclusion; C=min_f F_f not P1–P4; minimizer crossing θ vs H_f | PROVED/OBSTRUCTION | w1: θ(C5)=√5<5/2=H_f(C5), H_f(G27)≤7<9=θ(G27), H_f(C7)=7/2>θ; W32.3 f≤θ pointwise ⇒ f(C7)=θ. |
| Q13 | Exact C5 type classes n≤4 (120 types) | VERIFIED θ-tight | α=θ=θ′ to ≤2e-10; finite deficits θ<e^{nλ} converge to Marton, not asymptotic. |
| Q14 | Named types: H5(U) α=25 exact, θ=30.0000000, λ=log√5, e^{5λ}=55.9017, θ′=29.0018117<θ; H6(2,1,1,1,1) α=45 exact, θ≈45.000308, e^{6λ}=108 | VERIFIED/numeric | w1; n=7 types numerical. |
| Q15 | **New candidate F_θ′ (Schrijver θ′ refinement)** | LIVE finite-level only; G27 gate fails; P1–P4 open | α≤θ′≤θ; C≤Fθ′≤λ; exact uniform pin Fθ′(U)=log√5; cohom monotonicity of θ′ proved pushforward Y=PXP^T; θ′(H5(U))=29.00181<30; θ′(G27)=9>7; no asymptotic gap below λ. Missing uniform-in-n gap + P2/additivity. |
| Q16 | **ESH exact subgraph hierarchy (theta SDP + exact squared stable set on k-subgraphs)** | KILLED as strict engine (numerical) | C5,C7: ESH_3,4,5=α exactly; C7²: ESH_3=11.006915728, ESH_4=11.006915716 = θ²=11.006915699 within 2–3e-8 tolerance (no improvement; α=10); ESH_5 not completed (5061 orbits). No exponential deficit. |
| Q17 | **Cvetković inertia bound on C7^n** computed exactly via A+I tensor eigenvalues | KILLED | B_n=n0+min(n+,n-): 3,21,117,825,5853,45765,5514885897(n12),1.0148569e25(n30); B_n^{1/n}→7>θ; B2=21>θ²; exact zeros n=6,12,30; shifted scalar min_c n_+(I+cA_n)=B_n; variable π_+ nonmultiplicative. |
| Q18 | Schrijver θ′ on C5,C7,C7bar,C7²; FC cover; Φ_box/G_p prior | θ-tight or ≥θ | θ′≈θ; FC cover C7^n=(7/2)^n>θ; Φ_box C7⁴≤147 root 3.482>θ; G_p≥3.512. |
| Q19 | **Asymmetric enlargement C_λ=conv(TH(Ḡ)∪λVP(G))** | KILLED exact | f_λ(G)=1/max(1/θ(G),λα(G)/n); C7<θ requires λ>7/(3θ)=0.7033054214 while K̄2 C3/validity requires λ≤1/2 (exact gap 0.2033054); C7² at λ=1/2 gives 9.8<α=10; product ≥7 fails. λ=3/4 deceptive (C7=3.111,G27=6) but K̄2=4/3<2. |
| Q20 | **K̄2 forcing theorem** any C1+C3 corner functor ⇒ C(K̄_m)=simplex, f(K̄_m)=m; wrong-side corners killed | PROVED | w4: VP(G) C7 7/3<α; TH(G) C7 θ(C7bar)=2.1099<3; θ-antiblocker same; C(K̄2) square/cube f=1<2, C3 fails. |
| Q21 | **Tensor-root corners D_k^A/B** | OPEN axioms; value exactly θ for vertex-transitive | A C2-left proved/C4 open; B C4 proved/C2-left open; convexity/C2-right/C3 open; sets strictly enlarge TH on C5 (`x=(0.8,0.4,0,0,0.4)∉TH(C5)` but x⊗x∈TH(C5²)); C5=√5,C7=θ,C7²=θ²,G27=9; never below θ. |
| Q22 | Claim (d) single-corner C5 rigidity | set-level FALSE; C1–C4 functor open | `A=conv(TH(C5)∪{x})` strictly larger with max geo 1/√5=0.447213595; no admissible C1–C4 counterexample; K̄2 minimal exact witness for tested wrong/asymmetric operations. |
| Q23 | Phase-0/1 anchors, exact certs, tolerances | VERIFIED | w5: no anchor discrepancies; VSC C7²=10.9367220726 (CLARABEL; SCS agrees 3e-8); Φ_box exact rank-2/10/146 certs; inertia/ESH/asymmetric thresholds match; ESH probes slightly above θ² are tolerance; solver values below α/Θ_lo are noise. |
| Q24 | **NEW admissible strict monotone multiplicative invariant/closure below θ** | **NONE FOUND** | all candidates killed/invalid/θ-tight/conditional. |

## One-line Phase-2 outcome

No new strict spectral point/closure below θ; reflexive hom-density monomial
hypothesis exact-falsified for F≤5 (LP opt 3.5) and its sub-θ larger-F
extremals invalid on disconnected graphs; ESH/inertia/θ′/Φ_box/VSC closures
θ-tight or invalid; asymmetric corners killed by K̄2 forcing/product; tensor
roots open but value θ on vertex-transitive graphs. Corridor unchanged.
