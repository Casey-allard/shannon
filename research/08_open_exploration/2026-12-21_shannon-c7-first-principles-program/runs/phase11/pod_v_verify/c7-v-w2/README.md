# c7-v-w2 — Phase 11 audit of Pod E: Gibbs-coupling CE bound REFUTED; true entropy gap/TRMI open

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-103; tree-6be26c8968d658d3). **Scope:** only `runs/phase11/pod_v_verify/c7-v-w2/`; target read-only `runs/phase11/pod_e_entropy/`.
**Status:** FINAL. Root docs audited: PHASE11_BRIEF, PHASE11_RESULTS.md/json, LEDGER, BLOCKER, POD_REPORT.md, ROSTER; workers w1–w5.

## Bottom line

**The Phase-11 Gibbs-coupling binary entropy target is REFUTED for every c>0 (even c=0) on exact global minimizers.** No proof of the true entropy gap `H−L_n≥c n`, weak TRMI(β>0), collision/norm/H2, PZ condition, or `H≥(17/16)L_n` was obtained; no certified-global counterexample to those true floors; **no complete proof of Θ(C7); no unconditional Θ bound; corridor unchanged.** No n=2 global claim/certificate in Pod E phase 11; global optimality p*, n2 s<1, n4 remains OPEN.

## 1. CE target REFUTED (root correct; verified independently)
Target: `M_bin(p)=Σ_x p_x h_bin(p_x/m_n)−nΛ_n ln(1/s) ≥ c n` for all window global minimizers. **FALSE for every c>0.**
- **Uniform p=7^{-n} at s=u1 is an exact GLOBAL minimizer for all n**: uniform lies in P_n=ker R_n∩Δ; W_{u1}^{⊗n}p=θ^{-n}1, m=θ^{-n}, r=p_x/m=θ^n/7^n, Λ_u=2u1/(1+2u1)=.5260475418.
- Exact M_bin: n1 +.382019891; **n2 −.086832451 (c −.043416226); n3 −.590250355 (−.196750118); n4 −1.039214211 (−.259803553); n5 −1.435940525; n6 −1.796570127; n7 −2.134953004; n8 −2.460406511**; c_p→−Λ_u ln(1/u1)=−.3097697262. h_bin(r_n)→0 while nΛln(1/s) grows linearly. My receipt `outputs/111_CE_uniform_check.txt` matches w3/w4/root to digits.
- Also negative at exact global **H⊗H n6 M=−.213077538** (c−.035512923), H³ n9 −.671860654, H⁴ n12 −1.182279, K⊥ n4 −.40453350, n5 −.97400924, nonuniform p1^4 n4 −.022906638; vertex family H^{⊗m} m≥2 global vertices; h_1(t)=−t ln t version fails H n3 −.23090754 etc. My `outputs/110_CE_Hpowers_check.txt` matches H^k values.
- CE inequality `H(Y|X)≥Σp h_bin(r_x)` itself is valid (merge off-diagonal to one atom; refinement increases entropy), but `H−L=M+Δ` with `Δ=Σp(1−r_x)H(w_x)≥0` large (uniform n2 Δ=1.580128; H×H .801146). Negative M does **not** refute actual `H−L=nΔ>0` (uniform H−L=n ln(7/θ)=.746648n; H^k k·.294035>0). Root states this explicitly and correctly.

## 2. Cap-aware φ_s bound: PROVED but also insufficient
Each row K_x has diagonal r_x, off-diag atoms K_xy=r_yW_xy≤s (r_y≤1 by global KKT; a≥1 ⇒ W≤s). For s∈[u1,.6]>1/2, min entropy with atom r and others≤s: `φ_s(r)=h_bin(r)` if r≥1−s, else `−rlnr−slns−(1−r−s)ln(1−r−s)`. Valid; proved `H(Y|X)≥Σpφ_s(r_x)≥Σp h_bin(r_x)`. But Ψ=Σpφ_s−nΛln(1/s) also fails: uniform u1 r→0, φ_s→h_bin(s) bounded while target n*.3097697 grows: Ψ n1 +.382020,n2 +.376014,n3 +.002639,n4 −.394651,n5 −.768574,n6 −1.118733,n7 −1.452226,n8 −1.775378; H×H −.213078. φ_s repairs p1^4 +.290171,H⊗p1² +.061524,H⊗p2 +.053406,uniform n2 +.376014,n3 +.002639; window candidates H .117456,Hdef .149966,S62 .274159,S65 .277468,p* .267864,n2 S20 .285856,p1⊗p2 .334283,p2⊗p2 .331774. Still false as uniform target. Proof must use full off-diagonal row entropy H(K_x)/multiplicity C(n,a)2^a weights r_y s^a/KKT coverage/support.

## 3. True gap / slack / positive margins
`M_bin=H−L−Δ`, Δ=Σp(1−r)H(w)≥0. Actual `H(Y|X)−Σp h_bin(r)`: H n3 .176579; uniform n2 1.580128; uniform n3 2.830194; H×H n6 .801146; p* .287269; S62 .171199. Positive sparse M_bin: H n3 .117456(c.039152); Hdef .149966/.049989; S62 .247836/.082612; S65 .243936/.081312; p* .201101/.067034; n2 S20 .249466/.124733; p1 .242940; p2 .263733; p1⊗p2 .197735; p2⊗p2 .227417; n4 p1⊗H .033585 c.008396 tightest positive. 36-row table 29 positive/7 nonpositive; quadratic h_bin(t)≥4ln2 t(1−t) verified but M_quad negative uniform/H×H (−.215436) insufficient. These are finite margins only; no uniform proof.

## 4. Still OPEN/unrefuted
True entropy gap `H−L_n≥c n` (c>0), weak TRMI(β>0), H≥17/16L_n, H≥2/3nln7, collision ‖p‖²≤m^{17/16}, qx≤m^{1/16}, PZ condition E2≤(nΛ)²/(1−m^{1/16}): **no proof; no certified-global counterexample**. Any positive gap c gives TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via phase7; all conditional only. Prior conditional bounds unchanged: 1/16→3.3141480544; 1/32→3.3161364819; .09→3.3121615592; β0→3.3127793430; .005→3.3174837906. Linear K⊥ theorem, phase6 u1 global TRMI(1/8) counterexample ratio .093411<1/8/all-KKT/SOCS refutation, phase5 stationary theorem, finite α(Q_H²)=21 theorem, K1 n=2 exact lower .092765173 gap .000491897 stand. p*, n2 s<1, n4 global OPEN; no new n=2 global certificate in Pod E; no unconditional Θ; EOH out of scope; corridor unchanged.

## 5. Root-doc audit
PHASE11_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON correctly REFUTE CE binary target (uniform u1 n≥2, H^m, K⊥, p1^4), keep true H−L>0/TRMI open, distinguish actual positive H−L from negative M, prove φ_s but call it insufficient, list positive sparse margins, report w5 PASS7/7, no n=2 global claim, no unconditional Θ. No material overclaim found. Note: w1 `gibbs_margin_table` initial negative rows list uniform n3 s=.6 (non-global) and H²/H³; w3/w4 explicitly identify uniform at s=u1 as global (`uniform_is_global_at_u1=True`, `exact_global_at_u1=True`), which root uses correctly. h_1 alternative values not independently recomputed (not main target). My receipts 110/111 independently match root uniform/H^k values.

## Receipts (this scope)
- `scripts/60_entropy_indep.py` carried; `scripts/120_build_submission_p11.py` → `submission.json` (6 entries: REFUTED×1, VALID_FRAGMENT×3, CONDITIONAL×1, PRIOR_ART×1; 4 doc issues); carried 03/04/poll.
- `outputs/110_CE_Hpowers_check.txt` (H^k CE margins); `outputs/111_CE_uniform_check.txt` (uniform-u1 CE margins); `outputs/pod_e_poll.log`, `outputs/pod_e_snapshot_final.json`.

All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
