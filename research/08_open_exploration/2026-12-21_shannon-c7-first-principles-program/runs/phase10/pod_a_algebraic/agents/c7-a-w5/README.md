# c7-a-w5 — Phase 10: entropy-gap / weak-TRMI independent verification

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-10 task:** task-98.
**Write scope:** `runs/phase10/pod_a_algebraic/agents/c7-a-w5/` only.
**Scope:** entropy-gap / weak-TRMI independent verification and certification.
**Status:** FINAL. Constants and known candidates reproduced; n=1 exact/interval certified across [u1,3/5]; no counterexample found; peer proof steps and definitions checked.

## 0. One-screen results

- **Definitions confirmed.** `W_s=I+sA(C7)`, `s∈[u1,3/5]`, `u1=1/(2cos(π/7))=0.5549581320873712`, `θ=7cos(π/7)/(1+cos(π/7))=3.3176672073940954`, `m_n(s)=min_{p∈Δ_n} p^T W_s^{⊗n}p`, `L_n=−ln m_n`. `q_{xy}=p_xp_y(W^{⊗n})_{xy}/m_n`; `Λ_n=E_q[a]/n`, `a=#adjacent coords`; **`I_q=L_n−nΛ_n ln(1/s)=D(q‖p⊗p)≥0`** (sign checked directly: at hyperplane formula 3.147748615734457 vs KL direct 3.147748615734449, residual 8e-15). `q_x=‖p‖²/m_n`; `H2=−ln‖p‖²=L_n+ln(1/q_x)`; `q_x≤m_n^{1/16} ⇔ ‖p‖²≤m_n^{17/16} ⇔ H2≥(17/16)L_n`. No m_n/L_n or sign error found.
- **(a) u1 hyperplane n=3 reproduced** (`x0+2x1+3x2=0 mod7`, 49-point subgroup/code; uniform p):
  `m=θ^{-3}=0.02738429342151753`, `L=3lnθ=3.5977856627401743`, `H=ln49=3.8918202981106265`,
  `c=(H−L)/3=0.09801154512348405` (vs required `L/(16·3)=0.0749538679737536`, margin `+0.023057677`),
  `H−(17/16)L=+0.0691730314491914`, `qx=(1/49)/m=.745250678962933`,
  `m^{1/16}=exp(−L/16)=.7986267379203957`, **qx≤m^{1/16} holds** (`ratio .9331652`),
  `‖p‖²/m^{17/16}=.9331652`, `H−2ln7=0` exactly. `E_q[a]=.7642479631112`, `Λ=.25474932104`,
  `I_q=3.14774861573446`, TRMI ratio `(H−L)/I_q=.0934110919470123`.
  **Exact/KKT certificate:** `W1(u1)` PSD (eigenvalues computed, min=0; `u1` kills mode ±3), `W3=W1^{⊗3}` PSD; `W3 1_H/49 = m·1_all` on all 343 states (max deviation 6.9e-18); `m=θ^{-3}`. Since `p>0` on H and `W3p=m1`, p is global minimizer of the convex QP `min p^TW3p` on Δ (KKT sufficient). y=2cos(π/7) root bracket sign-change checked.
- **All known window candidates pass** (`candidates_check`, read-only from Phase-10 Pod E `entropy_gap_table.json` + cap-collision table): 11/11 rows satisfy `H≥(17/16)L_n`, `qx≤m_n^{1/16}`, `H≥(2/3)n ln7`; cap-collision rows all pass; tightest actual c and tightest H17 margin is u1 hyperplane H. Families covered: hyperplane/linear-code H at u1 and deformation s=.6, product `p1⊗p1⊗p1`, `p1⊗p2`, `p2⊗p2`, non-product/KKT S62/S65/p*, n2 S20, uniform n3.
- **(b) n=1 exact/interval certifiers built** (`scripts/entropy_cert.py`, `scripts/phase10_results.py`):
  * Exact rational-point certifier: enumerates all 127 nonempty supports, solves exact KKT over Q, verifies primal/dual feasibility, sorts all candidates. At rational window points `s=14/25,57/100,58/100,59/100,3/5`, Branch A is the global minimizer with **exact rational** `m=(1+s−s²)/(5−s−s²)`, support `{0,1,2,3,5}`, `p=(1,1−s,1−s,1,0,1+s−s²,0)/(5−s−s²)`; unique global candidate (up to symmetry); all exact KKT residuals zero.
  * Interval certifier over rational bracket `[0.55495813208737, 3/5]` (contains [u1,3/5]; includes tiny below-u1 margin) with rigorous rational interval arithmetic and rigorous rational `ln` enclosures (atanh series with tail bound, Fractions only). Branch-A positivity and floors certified for all s: `H−17/16L∈[0.11134,3.7887]`, `H2−17/16L∈[0.070474,0.30748]`, `H−(2/3)n ln7∈[0.13356,3.7027]`, `H2−(2/3)n ln7∈[0.092693,0.22150]`; qx upper/lower interval `[0.684728,0.862352]`; all lower bounds >0. (Branch A is the global branch on the window; at s slightly below u1 the minimizer is on another face, explaining that the interval is only used for positivity of Branch-A margins.)
- **(c) Read-only peer verification** (`scripts/peers_and_definitions.py`, `outputs/peers_and_definitions.json`):
  * lead `entropy_n1.json`/`entropy_n2.json`: n1 branch values match ours (e.g. s=.56: m=779/2579, H=1.525958, c=.328812; s=.58 m=3109/10209; s=.6 m=31/101); n2 table consistent (p1² ties nonproduct at u1; nonproduct below product for s>u1); no counterexample.
  * w2 `entropy_gap_analysis.json`: exact n1 enumeration agrees; n2 KKT candidates c∈[.18,.22] positive; DNN lower bounds do not certify global n2 (gap remains); `any_c_nonpositive=false`; no counterexample.
  * w1 `03_delsarte_lp_nd.json`/`04_n2_face_opt.json`: LP/Delsarte and n2 face sampling; no counterexample (a weaker LP bound `passes_floor=false` is a failed bound, not a violating law). n2 face min H=2.846534, max norm²=.063173 below floors/norm bound.
  * w3 `phase10_entropy_attack.json`: no proof/no counterexample; new identities independently spot-checked at hyperplane H: q row/col marginals = p (max dev 6.9e-18), `H−L=H(Y|X)−nΛln(1/s)` residual 0, CE lower bound `Σ p_x h(p_x/m)−nΛln(1/s)=+.1174558617` exactly matches w3's +.11745586; positive.
  * w4 `phase10_search.json`: 25 configs, `any_violation=false`, `overall_violations=[]`; min_c_seed .3283759 etc.
- **(d) Candidate-family floor violations:** none. Checked hyperplane/linear code (H u1, H deformation s=.6), product laws (p1⊗p1⊗p1, p1⊗p2, p2⊗p2), non-product KKT candidates (S62,S65,S20,p*), uniform n3; all 11 rows pass all floors; cap-collision all pass. No violation.
- **(e) No definition/constant error found:** sign of `I_q` correct (positive KL); `m_n` and `L_n=−ln m_n` not conflated; `q_x=‖p‖²/m_n` vs `m_n^{1/16}` threshold and `H2` conversion checked; `c=(H−L)/n` required beta16 is `L/(16n)=.074953868`, actual c=.098011545.

## 1. Exact / interval methodology

`scripts/entropy_cert.py`:
- `ln_frac_interval(x,N)`: rigorous rational enclosure of ln x via `2atanh((x−1)/(x+1))` series + geometric tail bound, using `Fraction`; no floats in bounds.
- `n1_exact_at(s)`: exact rational KKT enumeration over all nonempty supports S⊆{0..6}: solve `W_S p_S−λ1=0, Σp=1` with exact Gaussian elimination; require p_S>0 and off-support `Wp≥λ`; all minimizers satisfy this KKT system. Returns all valid candidates sorted; global min is smallest λ.
- `n1_stats_exact(s)`: entropy H, L, Δ=H−L, c, qx, H2, E[a], I_q, TRMI ratio as rigorous rational intervals, plus floors.
- `interval_branch_A_window()`: rational interval arithmetic for Branch A p(s), m(s), H, L, qx, E[a], I_q, ratio and floor margins over `[U1_LO,3/5]`.
- `branch_A(s)` rational formula; `W1_frac`, exact linear solve.

## 2. Reproduction / artifacts

Run from this dir with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`:
- `scripts/entropy_cert.py` — library + self-test (ln2, n1 bracket, window interval pass flags).
- `scripts/phase10_results.py` → `outputs/phase10_results.json/.log` — constants, hyperplane exact/KKT check, candidate table check, n1 exact rational grid + interval window.
- `scripts/peers_and_definitions.py` → `outputs/peers_and_definitions.json/.log` — peer read-only summaries, hyperplane CE/KL identity checks, definition checks.

## 3. Missing lemmas / blockers

- No proof of entropy-gap `H≥(17/16)L_n`, collision `qx≤m_n^{1/16}`, or any uniform `c>0` for all global minimizers; no certified-global counterexample.
- Global optimality for n≥2 is not certified (w2 DNN gap; w1 LP insufficient); n=1 exact/interval is certified only.
- The u1 hyperplane H is a global minimizer at u1 with c=.0980115 (tightest known), but proving uniform margin remains open.
- No unconditional Theta bound or finite-level claim; corridor unchanged. All results are conditional/finite-level and exact only as stated.
