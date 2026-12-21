# PHASE11_VERIFICATION — Pod V independent audit (Phase 11 / goal round 10)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 11 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-103` (`solve-p11-v`)
**Date:** 2026-12-21. All Phase-11 Pod V writes under `runs/phase11/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of Shannon capacity of C7 exist in Phase-11 material? NO.** Certified corridor unchanged:
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

**Phase-11 headline: the Gibbs-coupling diagonal-atom CE lower-bound positivity target is REFUTED for every c>0 (even c=0) at exact u1 GLOBAL minimizers; the CE inequality itself remains valid pointwise.** This does **not** refute the true entropy gap `H−L_n>0` or weak TRMI (actual gaps at the counterexamples are positive). **True entropy gap/weak TRMI/collision/PZ remain OPEN with no proof and no certified-global counterexample. n=2 global optimality still NOT certified** (exact strict-local KKT; K1 gaps; rigorous weak rational all-window lower bound; no global proof/counterexample).

**Ledger: 37 entries, 0 solution claims** = 6 lead-curated + w2 6 + w3 7 + w4 11 + w5 7 (w1 audits in `P11-W1-REPRO`); classes `VALID_FRAGMENT=16`, `REFUTED=6`, `OPEN=4`, `CONDITIONAL=4`, `PROVED_FRAGMENT=4`, `PRIOR_ART=2`, `OVERCLAIM=1`.

---

## 1. CE / entropy findings

- **CE inequality valid:** for global minimizer p, q_xy=p_x p_y W_xy/m, r_x=p_x/m; H(Y|X)≥Σp_x h_bin(r_x); H−L_n=H(Y|X)−nΛ_n ln(1/s) ⇒ `H−L_n >= CE(p):=Σp_x h_bin(p_x/m_n)−nΛ_n ln(1/s)`. Here h_bin is binary entropy (h1=−t ln t fails more: u1 H −.23090754; 24 rows fail).
- **CE positivity REFUTED at exact global minimizers:**
  - Uniform `p=1/7^n` at s=u1 is exact global minimizer for every n (Fourier support {0}; W_{u1}^{⊗n}p=θ^{-n}1; p∈kerR_n∩Δ). r=(θ/7)^n, Λ=2u1/(1+2u1)=.52604754180084, nΛln(1/u1)=.30976972621937 n.
  - M_bin: n1 +.382019891; **n2 −.08683245115 (c=−.04341622558)**; **n3 −.590250355251 (c=−.196750118417)**; n4 −1.03921421129; n5 −1.435940525; n6 −1.796570127; n7 −2.134953; n8 −2.460407 → −∞; per-coordinate asymptote −.309769726.
  - Actual gaps positive: uniform n2 1.493296523, n3 2.2399447844, uniform n ln(7/θ)=.7466482615 n.
  - H^k direct sums at u1 exact global: H×H n6 M_bin=.686996556−.900074094=−.213077538; H³ n9 −.671860654; H⁴ n12 −1.182279; H⁵ n15 −1.711047; H⁶ n18 −2.242245; H¹⁰ n30 −4.293555 → −∞. K⊥ n4/n5 global M=−.40453/−.97401; p1⁴ n4 −.022906638 exact. All actual gaps positive.
  - p_H n3 (tightest) CE=+.117455862 < weak target .224861604 < strong target .294034635 (actual gap .294034635). n3 max-atom vertex CE −.011131; random LP vertex −.042115; 15 random n3 vertices CE negative [−.061648,−.003139] while actual gaps ≥.873; 8 coset mixtures min CE −.555359714 actual gap positive; n2 100 random vertices CE .136838–.257588 (two below weak target .149908) actual gaps pass.
  - Therefore no `c>0` (not even M≥0) can be proved for this CE lower bound across global minimizers; target dropped. **NOT a counterexample to true entropy gap/weak TRMI.**
- **Why CE fails:** slack identity `M_bin=H−L−Δ`, Δ=Σp(1−r)H(w_x)≥0 off-diagonal conditional entropy. Uniform n2 H(Y|X)=2.112835 vs Σp h=.532707, Δ=1.580128; uniform n3 3.169253 vs .339059, Δ=2.830194; H×H Δ=.801147; H .176579; p* .287269; S62 .171199. Diagonal-atom bound ignores dominant off-diagonal entropy; proof needs full row conditional entropy/neighbor/multiplicity structure.
- **Cap-aware φ_s bound valid but insufficient:** row diagonal r, off-diagonal atoms ≤s>1/2; φ_s(r)=h_bin(r) if r≥1−s else −r ln r−s ln s−(1−r−s)ln(1−r−s); H(Y|X)≥Σp φ_s(r_x). Ψ=Σpφ_s−nΛln(1/s) negative uniform u1 n≥4 (n1+.382020,n2+.376014,n3+.002639,n4−.394651,n5−.768574,n6−1.118733,n7−1.452226,n8−1.775378); H×H n6 −.213078; repairs some sparse candidates only.
- **Quadratic h_bin≥4ln2 t(1−t):** M_quad positive sparse H .076345, p1⊗H .009535, but negative uniform/H×H −.215436; 29/36 rows positive; min positive c .013957 p1²⊗p2 n4; not uniform proof.
- **Uniform kernel** K=(θ/7)^n W^{⊗n} eigen 1,.801938×2,.356896×2,0×2, spectral gap .198062; no quantitative entropy decay bound.
- **True open targets:** no proof/no certified-global counterexample for H−L_n≥c n c>0, any weak TRMI β>0, H≥(17/16)L_n, H≥(2/3)nln7, collision ||p||²≤m_n^{17/16}/q_x≤m_n^{1/16}, PZ E2 condition E2≤(nΛ)²/(1−m_n^{1/16}). All 28 known window candidates actual c>0 min .0980115451 at u1 H n3; outside n2 crystals min .0698886 at s=.95, s=1 c=0. H≥H2=L+ln(1/q_x); exponential collision q_x=||p||²/m_n≤e^{-cn} c>0 would imply H−L≥c n and weak TRMI⇒conditional Θ<θ; missing lemma isolated. Rényi-2 row bound dominated by H2 (uniform n3 R2 2.1108<H2 2.2399; hyperplane .08125<.29403). Conditional Phase-7 Θ bounds conditional only; linear K⊥ subclass only; no unconditional Θ.

---

## 2. n=2 global findings

- **Global optimality NOT certified; no certified-global counterexample/better minimizer.**
- **Exact rational KKT candidates (strict local minima):**
  - s=.56=14/25 support21: m=13190812676266797/144694809804295625=.0911629981345412.
  - s=.58=29/50 support20: m=60526034141811/655999347571844=.0922653877108960.
  - s=.60=3/5 support20: m=143104/1534511=.09325707016762995.
  - Exact positive p; exact zero on-support residual (correct support-index evaluation); positive off-support dual slacks min .0003798391/.0032741909/.0066937285>0; true tangent Hessian on sum-zero support basis min eig .124271482/.109743941/.096264535>0 (w3/w4/w5 independent) ⇒ strict second-order local minima. m2<m1² strictly at s>u1 diffs 7.4261198e-5/.0004763089/.0009493802; u1 tie θ^{-2}.
  - Support orbits under (D7×D7)⋊S2 order392: orbit size98 stabilizer4; .58/.60 same orbit, .56 distinct; .56 nonproduct breaks translation symmetry (translation avg .09172244898>candidate+.00055945). w1 260 projected-gradient starts×300 iters best .09118998 at .56 above exact candidate; .58/.60 match; no lower sampled.
- **Lower bounds:** DNN SCS/CLARABEL floats not rigorous: SCS .56 .090852073974, .58 .090852205887, .60 .090851152034; CLARABEL .090851972235/.090851971397/.090851971757 disagree ~1e-6; root θ^{-2} column shorthand inaccurate. K1 copositive .091080363083(.56 numeric), .091954596054(.58 numeric), .092765173(.60 exact rational prior m_K1=92765173/1e9); gaps to candidates 8.2635e-5, 3.1079e-4, 4.9190e-4; K1 closes ~73% DNN→candidate at .56. w2 sos_k1_s056 infeasible likely quotient bug, not relied.
- **Rigorous weak rational all-window lower bound:** w5 s0=.55495813208737<u1, scale1e8, Wint24×49 rank24, m_rat=908519569864053/1e16=.0908519569864053; w4 independently reconstructs/audits N=A2(s0)−m_rat J−P entrywise ≥0 exact min0, P=WintᵀWint/1e16 Gram PSD, identity exact (`audit_n2_rational_bound.out`) ⇒ m2(s)≥m_rat for all window s≥u1 by A2 entrywise monotonicity. Bound is 1.5295821e-8 below θ^{-2}=.09085197228222658; rigorous bracket u1 [.0908519569864,.0908519722822]; gap ≥.00031102585 to .56 candidate. Valid rigorous weak all-window lower bound, NOT global optimum proof. No K2/interval global cert.
- **n=2 max-atom/entropy exact:** t=θ²p; W^{⊗2}t=1,t≥0,diag1 ⇒ t_x≤1 ⇒ p_x≤θ^{-2}=.09085197228222658 exact; fill k=11,r=.0006283048955 ⇒ H≥2.40164893935209>L2=2.39852377516012 margin+.00312516 but <(17/16)L2=2.5484315111 gap−.14678257 and <floor 2.594546865; finite n2,u1 only, weak, no uniform c/Θ.
- **Bugs caught:** Pod A w1 JSON residual_max≈.18/.16/.18 bogus (used support ordinals instead of support[i]); actual exact residual0. w1 tangent_eig_min≈1.8e−16 projection artifact (trivial constant zero); true min eig positive as above; root uses corrected values. w4 M_counterexamples crash hbin(0) at t=1 atoms. Pod S w5 ce_audit.log note “CE RHS positive” contradicts same line min_CE_RHS=−.555/all_CE_positive False; root correct; log typo only.

---

## 3. Corrections register (`P11-CORR-REGISTER`)

1. **CE positivity false at global minimizers:** uniform u1 n≥2, H^k direct sums, K⊥ n4/n5, p1⁴. CE inequality valid but margin negative; Phase-10 “positive at all known candidates” corrected; target dropped; return to actual H(Y|X)/H−L/weak TRMI. Not a counterexample to true gap/TRMI.
2. **Cap-aware/quadratic/slack:** φ_s valid but Ψ negative uniform n≥4/H×H; M_quad negative uniform/H×H; 29/36 rows positive min c .013957; slack Δ large; diagonal/cap bounds ignore off-diagonal entropy; full row/neighbor structure required. h1 variant fails more; main target binary h. w4 hbin(0) crash.
3. **n=2:** exact rational strict-local KKT only; w1 residual/tangent JSON bugs corrected; DNN floats disagree ~1e-6 (root θ^{-2} shorthand inaccurate); K1 .56/.58 floating, .60 exact rational prior; w4 independently verified rational DNN-type lower N≥0/Gram PSD/identity, rigorous but weak (1.53e-8 below θ^{-2}, .000311 below .56 candidate); global OPEN; no certified counterexample. n2 max-atom weak bound H≥2.40164894>L2 margin .003125 but <(17/16)L2 gap .14678 (w3 warning target 2.54843 not 2.3985); finite n2,u1 only.
4. **True entropy gap/weak TRMI/collision/PZ open/no certified counterexample:** no proof any c>0/β>0/H≥17/16L/collision/PZ/H≥2/3nln7; all28 window candidates c>0 min .0980115451; outside crystals fail; exponential collision sufficient missing lemma; Rényi dominated; conditional bounds unchanged conditional; no unconditional Θ.
5. **Carried:** exact finite α(Q_H²)=21 (four independent kInfeasible runs; α(G′)=20; no 22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only; **NO Θ(C7) bound/corridor movement.** H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. Pod E/S/A roots complete; Pod T/L phase11 absent; all five worker submissions present; no Pod V pycache. **NO complete proof.**

---

## 4. Worker inventory (Phase 11)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 85 files README/submission/scripts/outputs; manifest sha256 `28863c9c…` 81 files; ALL_PHASE11_SELFTESTS_PASSED, PHASE11_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Uniform u1 n3 CE −.590250355 exact; actual gap +2.23994; n2 KKT/Hessian/K1 audit; alpha=21 carried; no complete proof |
| **c7-v-w2** | 6 entries (REFUTED×1, VALID_FRAGMENT×3, CONDITIONAL×1, PRIOR_ART×1), README/submission/scripts/outputs, Pod E snapshot | CE binary target REFUTED at uniform n≥2, H^k, K⊥, p1⁴; φ_s/slack; true gap/TRMI open; no n2 global claim in Pod E; root honest |
| **c7-v-w3** | 7 candidates, README/submission/scripts/outputs | Pod S/A audit: CE negatives global; n2 exact local KKT vs K1/DNN gaps; rational DNN report; weak n2 max-atom bound; no proof/counterexample |
| **c7-v-w4** | 11 candidates, README/submission/scripts/outputs | Independent CE refutation; n2 exact rational KKT/SOSC; rigorous weak rational all-window lower via N≥0/Gram/identity; DNN float and w1 JSON bug catches; global open |
| **c7-v-w5** | 7 candidates, README/submission/scripts/outputs | Independent CE counterexamples; n2 KKT/Hessian exact checks; φ_s/quadratic/slack; corrected w1 indexing bug; rational DNN check; prior art/hygiene |

All five workers' submissions integrated. No Pod V `__pycache__`/`.pyc` remained at final check.
