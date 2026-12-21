# Pod S / W3 Phase 7 — certified global minimizers / weak TRMI on the window

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-85, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase7/pod_s_spectral/w3_global_min/` only |
| status | phase-7 complete; **uniform-code u1 global minimizers cannot beat β≤1/16 or drive R→0 (rate≤1/3, analytic R≥0.08173)**; non-uniform face samples/hyperplane pass; s>u1 global weak TRMI(1/16) remains open |

## 0. One-screen answer

1. **Uniform-code minimizers at u1: exact rate bound and analytic TRMI floor.**
   Let \(K\le\mathbb F_7^n\) linear with every nonzero codeword hitting \(\{3,4\}\) (=\(\{\pm3\}\)); then \(p\) uniform on \(H=K^\perp\) is a global minimizer at \(u_1\). By the lead's Alon–Füredi argument on
   \(P(m)=\prod_{j=1}^n((m\cdot g_j)^2-9)\) (degree \(2n\), vanishes on \(\mathbb F_7^k\setminus\{0\}\), \(P(0)\ne0\)):
   \(2n\ge k(7-1)=6k\), hence
   \[
   \boxed{k/n\le1/3.}
   \]
   Tight: direct sums of \(K=\operatorname{span}(1,2,3)\subset\mathbb F_7^3\) have rate \(1/3\); lead reports ILP k=3 requires n=9. Our exhaustive enumeration confirms: n=3 has exactly 8 valid 1-dim codes (all rate 1/3, all give \(R=0.093411091947\)); n=3 k=2 none; n=4 valid k=1 count128 (best R 0.25777), no k=2 or k=3.

   For such a uniform-code minimizer:
   \[
   n\Delta=(n-k)\ln7-n\ln\vartheta\ge n\Big(\tfrac23\ln7-\ln\vartheta\Big),\qquad
   I_q=E_q[a]\ln u_1+n\ln\vartheta\le n\ln\vartheta
   \]
   since \(E_q[a]\ge0\), \(\ln u_1<0\). Hence
   \[
   \boxed{R\ \ge\ \frac{\tfrac23\ln7-\ln\vartheta}{\ln\vartheta}
   =0.0817265570919\ >\ 1/16=0.0625.}
   \]
  . So **uniform linear-code minimizers cannot violate any β≤1/16 and cannot give R→0**; direct sums have constant R=0.09341109. A rate threshold for analytic floor to reach 0.0625 is \(\rho\ge1-(17/16)\ln\vartheta/\ln7\approx0.34519\), above the proven rate cap 1/3; R→0 would require \(\rho\to\rho^*=1-\ln\vartheta/\ln7\approx0.383704\), impossible for this class.

2. **Non-uniform u1 face \(p\in\ker R_n\cap\Delta\) (sampling + sufficient condition).**
   * Hyperplane \(H=\{x_0+2x_1+3x_2=0\}\): exact recomputation gives \(|H|=49,m=\vartheta^{-3}=0.02738429342\), \(E_q[a]=0.7642479631\), \(n\Delta=0.2940346354,I_q=3.1477486157,R=0.0934110919470125\), matching Pod E.
   * Random alternating-projection sampling of the real Fourier-kernel face (n=2: 60 points; n=3: 40 points) gives min R 0.58015 (n=2), 0.70048 (n=3); min H/n 1.75098 (n=2),1.83598 (n=3), all far above the entropy floor below. **No sample below 1/16 or below hyperplane 0.093411.** Non-exhaustive; n=4 non-uniform face not searched.
   * Sufficient lemma: at u1, \(I_q\le n\ln\vartheta\); therefore if \(H(p)\ge(17/16)n\ln\vartheta=1.2742158\,n\), then \(R\ge1/16\). Hyperplane: \(H/n=\ln49/3=1.2972734>1.2742158\) (margin .02306). This entropy floor is verified numerically but **not proved for all \(p\in\ker R_n\cap\Delta\)**; it is the clean missing lemma for u1 face weak TRMI(1/16).
   * Code mixtures: mixing uniform cosets of a fixed K increases entropy by the mixture entropy and stays in the same Fourier support; no lower R found/sampled. Characterizing all non-uniform face extreme points remains open.

3. **s>u1: no new global certificate; all known window candidates pass β=1/16.**
   Recorded window data: n=1 min KKT R 0.29152725; n=2 min KKT 0.16360081; n=3 min KKT 0.12729784 (S62), p* at s=.6 R 0.14528833; non-global hyperplane KKT at s=.6 R 0.11694495 (<1/8, >1/16). At s=.7-.95 outside the window, certified-global n=2 crystals drop to R 0.0607–0.0616 (<1/16), so any weak-TRMI floor **must use the window upper end 3/5** (or restrict s<~0.65); this is a sharp caution, not a window counterexample. Global optimality of p* and many s>u1 candidates is still open (Pod E Phase6: K1 n=2 lower m=.092765173; n3 incomplete; n4 open). No proof of R≥1/16 for all global minimizers on (u1,3/5] was obtained; no known global candidate dips below 1/16.

4. **Ratio→0 via coding rates (coordinate w1).** Within the uniform-linear-code class the rate cap 1/3 and analytic floor 0.08173 rule out both R→0 and any counterexample to β≤1/16. To get R→0 one needs non-uniform face points or another graph family with effective rate approaching \(\rho^*=0.383704\); direct sums only reach 1/3 and constant R=0.093411. So coding-rate route does **not** give ratio→0 in this class; whether non-uniform u1 face points can approach 0 is open (entropy floor would prohibit R<1/16 at u1, but R→0 would require H below the floor eventually).

## 1. Definitions / formulas used

\(W_s=I+sA(C_7)\), \(u_1=1/(2\cos(\pi/7))=0.5549581320873712\), \(\vartheta=7/(1+2u_1)=3.3176672073940954\). At u1, zero Fourier modes are frequencies \(\{3,4\}\); \(W_{u1}^{\otimes n}=\vartheta^{-n}J^{\otimes n}+R_n\), \(R_n\succeq0\). Constant terms: \(\ln7=1.945910\), \(\ln\vartheta=1.199262\), \(\rho^*=1-\ln\vartheta/\ln7=0.383704\), rate-floor threshold for 1/16: \(1-(17/16)\ln\vartheta/\ln7=0.345186\), entropy floor \((17/16)\ln\vartheta=1.274216\), hyperplane entropy/n \(=1.297273\).
For \(p\in\ker R_n\cap\Delta\): \(m=\vartheta^{-n}\), \(n\Delta=H(p)-n\ln\vartheta\), \(I_q=E_q[a]\ln u_1+n\ln\vartheta\le n\ln\vartheta\).

## 2. Files

* `scripts/01_hitting_codes.py` → `outputs/01_hitting_codes.json` — exhaustive RREF enumeration of linear \(K\le\mathbb F_7^n\) hitting {3,4}, n=3,4; rates, q statistics, R.
* `scripts/02_face_search.py` → `outputs/02_face_search.json` — Fourier kernel face sampling n=2,3; hyperplane verification.
* `scripts/03_u1_bounds_summary.py` → `outputs/03_phase7_summary.json` — analytic bounds, entropy floor, s>u1 candidate data/verdict.

Pinned runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 3. Verdict and missing lemma

* **Proved:** rate≤1/3 for linear hitting codes and analytic \(R\ge0.08172656>1/16\) for their uniform \(u_1\) minimizers; direct sums tight at R=0.093411091947; exhaustive n=3,4 enumeration matches.
* **Missing (u1 non-uniform):** prove entropy floor \(H(p)\ge(17/16)n\ln\vartheta\) (or directly \(R\ge1/16\)) for all \(p\in\ker R_n\cap\Delta\); or find a non-uniform face point violating it. Sampling only sees R≥0.58; hyperplane R=.0934.
* **Missing (s>u1):** rigorous global lower bounds (beyond K1 n=2) or a global minimizer with R<1/16; all known window candidates pass, outside-window crystals at s≥.7 dip slightly below 1/16 (outside [u1,3/5]).
* **No ratio→0 in uniform-code class**; w1 higher-rate code search should target rate>0.345 (if any) but Alon–Füredi rules out rate>1/3 for linear hitting codes. No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
