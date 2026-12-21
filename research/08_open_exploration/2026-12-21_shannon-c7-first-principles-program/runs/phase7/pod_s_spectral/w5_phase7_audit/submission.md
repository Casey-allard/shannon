# w5_phase7_audit — Phase 7 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-85** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only
`runs/phase7/pod_s_spectral/w5_phase7_audit/`; prior dirs read-only.

## Deliverables
`README.md`, `submission.md`; scripts `u1_cert.py`, `phase7_audit.py` (+ copied
helpers); outputs `u1_cert.json`, `verify_phase7_audit.json` + logs.

## 1. Exact u1 hyperplane certification (`u1_cert.json` PASS)
- Q(cos π/7) exact: `u1=1/(2cosπ/7)=0.55495813208737119142…`,
  `θ=7/(1+2u1)=3.31766720739409539273…`; u1>0, u1<3/5, `(1+2u1)θ=7`.
- **W_u1 exact eigenvalues:** top w0=7/θ=2.10991626417…; w1=w6=1.69202147163…;
  w2=w5=0.75302039628…; **w3=w4=0 exactly**.
- **p uniform on H={x0+2x1+3x2=0 mod7}, |H|=49:** exact sequential application gives
  **W_u1^⊗3 p = θ^{-3} 1 on all 343 states exactly in Q(c)** ⇒ p∈ker R3 exactly
  (`R3=W^⊗3−θ^{-3}J^⊗3`), hence m3=θ^{-3} (R3 PSD and uniform on face is global
  minimizer). Exact θ^{-3} coeffs and high-precision value recorded.
- **K=span(1,2,3) codewords:** all 6 nonzero (t,2t,3t) hit coordinate 3 or 4
  (positions recorded); all nonzero Fourier modes are zero-mode tensors.
- **Exact Λ:** pair counts N_a=[49,0,0,98], total147; exact field
  Λ=E_q[a]/3=`[6,−28,24]` in (1,c,c²) = `0.25474932103706683169…`;
  1−Λ matches q_x.
- **Stats high precision:** H=ln49; m=θ^{-3}; nΔ=`0.2940346353704522`;
  I_q=`3.1477486157344567`; **ratio=`0.09341109194701235<1/8`**. Matches
  Phase-6 reported values to ≤1e-15 and w3 hyperplane R/Iq.

## 2. Analytic hit-code rate bound / lead update
- P(m)=∏_j((m·g_j)²−9) over F7: degree ≤2n, P(0)=(−9)^n≠0, vanishes on F7^k\{0}
  iff every nonzero codeword hits {3,4}. Alon–Füredi over F7: nonzero polynomial
  vanishing on all but one point of F7^k has degree ≥k(7−1)=6k ⇒ **2n≥6k ⇒
  k/n≤1/3**. Polynomial vanishes on nonzero bad points when every hit is in
  {3,4}: squares =9=2 mod7; non-hit square avoids 9 (verified in w1).
- **Direct sum k=3,n=9 verified ourselves:** block rows (1,2,3); all **342
  nonzero messages covered**; P0≡6≠0; rate 1/3 tight. w1 `01_code_search.json`
  reports direct sums k=1..5 all covered at rate1/3, including k=3,n=9.
- **Corollary ratio:** uniform code minimizers at u1 have
  nΔ=(n−k)ln7−nlnθ, I_q/n=Λ ln u1+lnθ≤lnθ ⇒
  **R≥[(2/3)ln7−lnθ]/lnθ=0.08172655709192725>1/16**. This class cannot refute
  weak TRMI(β) for β≤1/16 and cannot drive ratio→0.
- **Discrepancy flagged:** lead update quoted ≈0.08196; correct exact
  expression is **0.08172655709192725** (diff −0.00023344). Still >1/16;
  w1 and w3 independently flag same typo.

## 3. Worker audit (`verify_phase7_audit.json` PASS)
- **w1_code_search:** direct sums match; lower_bound_R=`0.08172655709192699`
  matches ours; notes correct value not 0.08196. **README.md/submission.md
  audited:** claims match outputs; Alon–Füredi proof/application sound; k=3,n=9
  cover independently verified by us; ratio bound/direct n=3 ratio match exact
  Q(cos π/7) evaluation; no code/Theta(C7) claim; open non-uniform/s>u1 search
  stated honestly.
- **w3_global_min:** constant_from_rate_bound=`0.0817265570919272`, hyperplane
  `R=0.09341109194701235`, `Iq=3.1477486157344567` match; `01_hitting_codes`
  n3_k1 count8, best R `0.0934110919470125`; sampled face n=2 min R `0.58015`
  (60 samples), n=3 min R `0.70048` (40 samples), both >1/16 (samples only).
- **w2/w4 outputs appeared later** (after the w1/w3 audit scan: `w2_beta_proof`,
  `w4_kkt_beta`); not part of this w1 audit response; nothing else promoted.
  Phase-6 `u1_hyperplane_counterexample.json` matches (support49, all343, I_q/ratio).
- No finite-only C7 claim; TRMI(β) status unchanged (only certifies u1
  hyperplane refutation of β=1/8 and uniform-code rate bound).
