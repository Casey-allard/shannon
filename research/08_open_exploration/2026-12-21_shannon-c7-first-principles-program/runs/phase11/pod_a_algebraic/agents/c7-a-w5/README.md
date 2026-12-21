# c7-a-w5 — Phase 11: independent n=2 KKT/DNN verification and rational certificate

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-11 task:** task-102.
**Write scope:** `runs/phase11/pod_a_algebraic/agents/c7-a-w5/` only.
**Scope:** independent verification/certification of n=2 global/entropy claims.
**Status:** FINAL. Exact rational KKT values reproduced; support neighborhood has no better valid KKT; DNN numeric values reproduced but not rigorous as floats; constructed an **exact rational PSD+nonnegative certificate** giving a rigorous window-wide lower bound `m2(s) ≥ 0.0908519569864053`, still below the candidate minima (global optimality not closed).

## 0. One-screen results

- **Exact rational n=2 KKT candidates reproduced** (`scripts/n2_certify.py`, exact Fraction linear algebra on supports from Phase-10 data):
  | s | support | exact m | min off-supp slack (exact ≥0) | min p | H−17/16L interval lower | H2−17/16L interval lower | qx |
  |---|---|---:|---:|---:|---:|---:|---:|
  | 14/25=.56 | 21 | `13190812676266797/144694809804295625` = .0911629981345412 | .0003798390606101 | .00332355885 | +.2784213468 | +.1969875961 | .707030309 |
  | 29/50=.58 | 20 | `60526034141811/655999347571844` = .0922653877108960 | .0032741909018825 | .00465612399 | +.2423645499 | +.1638506160 | .731400925 |
  | 3/5=.60 | 20 | `143104/1534511` = .0932570701676300 | .0066937284907049 | .00227678394 | +.2101638405 | +.1350128542 | .753303130 |
  All match stored float m within 2.8e-17; primal weights exact rational positive sum1; on-support KKT residual exactly 0; off-support dual slack exact rational positive. Entropy intervals (rigorous rational log enclosures): s=.56 H∈[2.82322,2.82824], L∈[2.39510618643,2.39510618644], c∈[.214058,.216568]; s=.58 H∈[2.77439,2.77981], L=[2.38308620551,2.38308620552], c∈[.195654,.198361]; s=.6 H∈[2.73083,2.74042], L=[2.37239540383,2.37239540384], c∈[.179219,.184012]; all H≥(17/16)L and H2≥(17/16)L floors pass for these candidates.
- **Candidate supports for better minima:** exact single-removal, single-addition and all single-swap neighborhoods around the candidates: s=3/5 (20·29=580 swaps +20+29), s=14/25 (21·28=588 swaps +21+28). **No other valid KKT candidate and no lower m** (`n_valid_candidates=0`, `any_lower_than_base=false`); base remains best. (Single-swap neighborhood only; not an exhaustive 49-choose20 search.)
- **DNN bounds reproduced, but floating values are not rigorous certificates:** SCS reproduces Phase-10 w2 values exactly: `.56: .0908520739738`, `.58: .0908522058871`, `.6: .0908511520340`; CLARABEL gives `.56: .0908519722352`, `.58: .0908519713973`, `.6: .0908519717572`, and at rational s0=.55495813208737 `.0908519720641`. Solvers disagree by up to ~1e-6 and return floating P/m without certified primal-dual residuals; w4 labels DNN_theta_minus2 and K1 lower not certified (`K1_certified_within_1e6=false`). **Claimed DNN bounds are numerical only, not rigorous as stated.**
- **New rigorous rational lower bound (exact certificate):** at rational `s0=55495813208737/10^14 < u1`, built `P=Wint Wintᵀ/10^16` exactly PSD (24×49 integer Gram factor Wint, rank24) and `m_rat=908519569864053/10^16=0.0908519569864053`, with `N=W2(s0)−m_rat J−P` entrywise **≥0 exact** (minimum entry exactly0; verified with Fractions). Identity `W2(s0)=m_rat J+P+N` exact. Since every entry of `W2(s)` is nondecreasing in s≥0 and s0<u1, for all s∈[u1,3/5] and p∈Δ: `pᵀW2(s)p ≥ pᵀW2(s0)p ≥ m_rat` (P≽0, N≥0). Hence **`m2(s) ≥ 0.0908519569864053` rigorously for the whole window**. Only 1.53e-8 below θ⁻²=.0908519722822265. At u1 the product p1⊗p1 gives m2(u1)≤θ⁻², so m2(u1)∈[.0908519569864053, .0908519722822265] rigorous bracket. Still a gap of at least ~3.11e-4 to the .56 candidate, so **global optimality is not proved**.
- **Read-only peer verification** (`scripts/peers_readonly.py`, `outputs/peers_readonly.json`):
  * w1 `01_exact_kkt_candidates.json`: exact rational m values/supports agree with ours; README reports strict second-order local minima (tangent λmin .12427/.10974/.09626), multistart no lower; explicitly global optimality not certified.
  * w2 `n2_certificates.json`: exact rational numerators/denominators/supports/min slacks agree with our independent solve; only exact local KKT, DNN numerical.
  * w3 `phase11_obstruction.json`: CE obstruction/no proof, no counterexample claimed.
  * w4 `phase11_summary.json`: repeats DNN θ⁻², K1 lower numerical (not 1e-6 certified), no rigorous global lower bound; translation-average energies no violation.
  * lead had no Phase-11 output files at read time. No sibling provides a rigorous global n=2 lower bound above ours.
- **Entropy-gap proof status:** none of w1..w4 gives a proof or counterexample; candidate n=2 entropy floors pass exactly/interval-certified for the three rational KKT points, but global minimizer/entropy-gap for all s remains open. No finite-level/Theta claim.

## 1. Exact/interval methodology

`scripts/entropy_cert.py` (copied from Phase 10 own dir): exact rational arithmetic, rigorous rational `ln` enclosures via atanh series with tail bounds, `W1_frac`, exact Gaussian solve.
`scripts/n2_certify.py`:
- `W2_frac(s)=W1(s)⊗W1(s)` exact 49×49; `solve_kkt_support(sF,S)` solves `W_SS p−m1=0, Σp=1` over Q, requires p>0 and `(W2p)_j≥m` for j∉S; returns exact m, p, min off-support slack.
- `entropy_stats_exact`: rigorous rational intervals for H,L,Δ=H−L,c=Δ/2,H2,qx=‖p‖²/m,E[a],I_q=L−E[a]ln(1/s), ratio=Δ/I_q, floor margins.
- `support_search`: exact KKT solve for every single removal/addition/swap of support.
- `dnn_solve`: cvxpy CLARABEL/SCS; `exact_psd_certificate`: take CLARABEL P, factor `P≈Σ λ vvᵀ` rank24, round `w_k=round(√λ_k v_k·10^8)/10^8`, set `Wint=round(√λ v·10^8)` integers so `P=Wint Wintᵀ/10^16` exact PSD by Gram; `m_rat=min_ij(W2(s0)_ij−P_ij)`; then N≥0 exact by construction. `verify_certificate` rechecks N≥0 and identity exactly from saved Wint/s0/m_rat.
- Saved certificate: `outputs/n2_dnn_rational_certificate.json` (s0,m_rat,Wint,scale).
- `peers_readonly.py` reads sibling outputs read-only and summarizes.

## 2. Artifacts / reproduction

Run from this dir with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`:
- `scripts/entropy_cert.py` — exact/interval entropy library.
- `scripts/n2_certify.py` → `outputs/n2_certification.json`, `outputs/n2_dnn_rational_certificate.json`, `outputs/n2_certify.log`.
- `scripts/peers_readonly.py` → `outputs/peers_readonly.json`, `outputs/peers_readonly.log`.

## 3. Missing lemmas / blockers

- Global optimality of the three rational n=2 KKT candidates (and all s∈[u1,3/5]) is not certified. Rigorous window lower bound `m2(s)≥0.0908519569864053` leaves gap to candidate `.091163/.092265/.093257`; need a stronger exact rational PSD+nonnegative (or SOS/coprocessive hierarchy) certificate up to the candidate values, or a proof no other minimizer exists.
- No entropy-gap proof `H≥(17/16)L_n` for all global minimizers; n=2 candidate floors pass only at three rational points; n≥3 global optimality open.
- DNN/CLARABEL/SCS numeric values are not rigorous lower bounds; use our rational certificate or equivalent exact PSD/N witnesses.
