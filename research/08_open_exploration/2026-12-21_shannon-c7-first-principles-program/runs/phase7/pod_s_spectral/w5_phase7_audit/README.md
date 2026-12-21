# w5_phase7_audit — Phase 7 independent weak-TRMI certification (u1 hyperplane + hit-code bound)

**Worker:** `c7-s-w5` · **task-85** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase7/pod_s_spectral/w5_phase7_audit/`. Prior dirs and
other pods read-only. No git/installs/pycache/protected writes.

## Files
| Path | Purpose |
| :--- | :--- |
| `scripts/u1_cert.py` | Exact Q(cos π/7) verification of W_u1 eigenvalues, p uniform on H, W^⊗3p=θ^{-3}1, Λ via pair counts, nΔ/I_q/ratio high precision, codeword hits, direct-sum k=3,n=9 cover, analytic bound. |
| `scripts/phase7_audit.py` | Cross-check w1/w3 outputs, Phase-6 reference, window endpoints, discrepancies; writes `outputs/verify_phase7_audit.json`. |
| `scripts/{number_field.py,graphs.py,verify_candidate.py,verify_phase4.py,verify_phase5.py}` | Read-only helpers copied. |
| `outputs/u1_cert.json`, `outputs/verify_phase7_audit.json` + logs | Results/audit. |

## Reproduction
```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w5_phase7_audit
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/u1_cert.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase7_audit.py
```

## Certified results (`u1_cert.json` PASS)
- **Window:** c=cos(π/7); `u1=1/(2c)=0.55495813208737119142...`; `θ=7/(1+2u1)=
  3.31766720739409539273...`; exact checks u1>0, u1<3/5, `(1+2u1)θ=7`.
- **W_u1 exact eigenvalues** in Q(c): top `w0=7/θ=2.109916264174742...` (mult1),
  `w1=w6=1.69202147163...` (mult2), `w2=w5=0.75302039628...` (mult2),
  **`w3=w4=0` exact** (mult2); verified signs/equalities.
- **p uniform on H={x0+2x1+3x2=0 mod7}:** |H|=49, sum p=1; exact sequential
  application of W_u1 gives **W_u1^⊗3 p = θ^{-3} 1 for all 343 states exactly**
  in Q(c), so `p∈ker R_3`, `R_3=W^⊗3−θ^{-3}J^⊗3`, exactly. Since R3 PSD and
  λmax(W)=7/θ, `m_3=θ^{-3}=0.027384293421512...`; uniform on face is a global
  minimizer.
- **Codewords K=span(1,2,3):** all 6 nonzero codewords (t,2t,3t) for t=1..6 hit
  coordinate 3 or 4: (1,2,3) hit pos2; (2,4,6) pos1; (3,6,2) pos0; (4,1,5) pos0;
  (5,3,1) pos1; (6,5,4) pos2. Fourier support is top mode + zero-mode tensors.
- **Exact Λ:** counts N_a of ordered H-pairs with a coordinatewise adjacent/equal
  difference (a=number of nonzero-coordinate differences; 0 or ±1 allowed):
  **N_a=[49,0,0,98]**, total 147; exact field Λ=E_q[a]/3 from
  `q=u1^a/(49² m)`, coefficients `[6,-28,24]` in basis (1,c,c²);
  Λ=`0.25474932103706683169...`; `1−Λ=0.745250678962933...` matches phase-6 q_x.
- **High-precision stats:** H=ln49; m=θ^-3; `nΔ=ln49−3lnθ =
  0.2940346353704522`; `lnθ=1.199261887580...`; `ln u1=−0.588862605762...`;
  `I_q=3Λ ln u1+3 lnθ = 3.1477486157344567`; **ratio
  nΔ/I_q = 0.09341109194701235 <1/8**. Matches Phase-6 reported values to
  ≤1e-15 (abs diffs in JSON), and w3 hyperplane R/Iq agree.
- **Analytic hit-code bound:** P(m)=∏((m·g_j)²−9) over F7 has degree ≤2n,
  P(0)=(−9)^n≠0, vanishes on F7^k\{0}. Alon–Füredi (q=7) gives degree ≥k(q−1)=6k
  ⇒ **2n≥6k ⇒ k/n≤1/3**. Direct sum k=3,n=9 generator block rows (1,2,3) verified:
  all **342 nonzero messages covered**, P0≡6≠0, rate 1/3 tight.
- **Ratio corollary:** for uniform code minimizers at u1,
  `nΔ=(n−k)ln7−nlnθ`, `I_q/n=Λ ln u1+lnθ ≤ lnθ` (Λ≥0, u1<1), so
  `R≥[(1−ρ)ln7−lnθ]/lnθ ≥ [(2/3)ln7−lnθ]/lnθ =
  0.08172655709192725 > 1/16`. This class cannot refute weak TRMI(β) for
  β≤1/16 and cannot drive ratio→0 (rate≤1/3).

## Worker cross-checks (`verify_phase7_audit.json`, PASS)
- **w1_code_search:** direct sums k=1..5 all rate 1/3, all covered; k=3,n=9
  covered; `rho_star` etc; its `lower_bound_R=0.08172655709192699` matches ours;
  w1 independently notes correct value is 0.08172656, **not 0.08196**.
  **w1 README.md/submission.md audited:** claims consistent with outputs;
  Alon–Füredi proof/application sound, k=3,n=9 cover independently verified by
  us, ratio bound/direct n=3 ratio match our exact Q(cos π/7) calculation; no
  code/Theta(C7) claim; open non-uniform/s>u1 search stated honestly.
- **w3_global_min:** `02_face_search.json` constant_from_rate_bound
  `0.0817265570919272`, hyperplane R `0.09341109194701235`/Iq
  `3.1477486157344567` match; sampled face n=2 min R `0.58015` (60 samples),
  n=3 min R `0.70048` (40 samples), both >1/16; `01_hitting_codes.json` n3_k1
  count 8, best R `0.0934110919470125`.
- Phase-6 `u1_hyperplane_counterexample.json`: support49, all343 Wp eq, numeric
  I_q/ratio match; q_x=1−Λ.
- **w2/w4 Phase-7 outputs:** absent at the initial w1/w3 audit time; they
  appeared later (`w2_beta_proof`, `w4_kkt_beta`) and are outside this w1 audit
  response; nothing else promoted.

## Discrepancies / tolerances
- **Lead update quoted analytic ratio ≈0.08196; correct exact expression is
  [(2/3)ln7−lnθ]/lnθ = 0.08172655709192725** (difference −0.0002334). Still
  >1/16 and conclusion unchanged; w1/w3 independently flag the same typo.
- Phase-6 reported ratio 0.09341109194701236 vs our high-precision
  0.09341109194701235 (≤1e-17); float values H/m/Iq agree ≤1e-15.
- w1/w3 face-search n=2/n=3 minima are sampled (40–60 samples), not exhaustive
  proofs; reported as samples only. `rho_star` etc read-only.
- No finite-only C7 claim; TRMI(β) proof/open status unchanged (this only
  certifies the u1 hyperplane counterexample to β=1/8 and the uniform-code
  rate bound/corollary).
