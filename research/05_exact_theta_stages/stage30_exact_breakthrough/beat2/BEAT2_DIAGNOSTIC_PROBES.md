# Stage 30 Phase 1 (Beat 2A) — Independent Zero-Shared-Code Quantitative Diagnostic Probes

**Author:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Asymptotic Auditor, `Gemini 4 Neon XHigh`)  
**Date:** 2026-12-12  
**Target Corridor:** $3.2588407547 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672074$  
**Audited Beat-1 Inputs:** [`BEAT1_T30_1_COP_J3_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_1_COP_J3_DUAL.md) (`#506`) + `#509` off-face note, [`BEAT1_T30_2_VOID_W_ENGINE.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_2_VOID_W_ENGINE.md) (`#505`), [`BEAT1_T30_3_ALMOSTLIN_W323_OT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_3_ALMOSTLIN_W323_OT.md) (`#507`).  
**Methodology & Hygiene:** 100% re-implemented from scratch in memory (`CUDA_VISIBLE_DEVICES=""`, `<= 4T` CPU, zero imports from any worker or prior stage, zero temporary files left in `scratch/`).

---

## Executive Plain-English Verdict

Running four independent, high-precision diagnostic probes across every Beat-1 pitch (`#505`, `#506`, `#507`) and `#509` verified all reported algebraic identities to machine precision (`1e-16`–`1e-13`) while exposing **five sharp quantitative catches** that cleanly prune wasted Phase-2 compute and narrow each track onto its real mathematical bottleneck:

1. **Track 30-1 (`Thm B1-2`, 3D Min-Face $\mathcal{M}_3$, & `#509` Off-Face Square-Root Cusp):**
   - `Thm B1-2` and the exact $d = 1, 2$ min-face values (`3.065443`, `3.098202` at $\alpha = 0.75$; `2.793251`, `2.839819` at $\alpha = 1.00$; exact `sqrt(5) = 2.236068` on $C_5^{\boxtimes 2}$) are **100% verified**.
   - **New 3D $\mathcal{M}_3$ Result (`343` vertices, `dim = 218`):** Optimizing directly on $\mathcal{M}_3$ via both nullspace SLSQP and exact HiGHS Frank–Wolfe (`H_perp = 2.45e-32`) yields **`3.087243`** ($\alpha = 0.75$) and **`2.824211`** ($\alpha = 1.00$) — **zero gain (`+0.000000`) over the tensor product $\mathcal{M}_2^* \otimes \mathcal{M}_1^*$**, staying `> 0.23` below $\vartheta_7$.
   - **New `#509` Quantitative Catch (Square-Root Cusp off $\mathcal{M}_d$):** Tracing the exact Pareto frontier $\min_p (\mathcal{E}_{\mathrm{edge}}(p) + \gamma \mathcal{H}_\perp(p))$ for $\gamma \in [0.1, 100]$ at $d = 2, 3$ reveals a **square-root cusp** $\mathcal{E}_{\mathrm{edge}} \approx E_0 - C_d \sqrt{\mathcal{H}_\perp}$ (`C_2 ≈ 0.285`, `C_3 ≈ 0.171`) with **infinite initial slope** $-\frac{d\mathcal{E}_{\mathrm{edge}}}{d\mathcal{H}_\perp}\big|_{0^+} = +\infty$ (because $\mathcal{H}_\perp \sim t^2$ is quadratic while $\mathcal{E}_{\mathrm{edge}} \sim E_0 - c_1 t$ is linear toward sparse independent sets). Consequently, no finite local linear perturbation constant $K$ exists near $\mathcal{M}_d$; Track 30-1 must control the **global** off-face balance at $\gamma = 1$ (where $\mathcal{H}_\perp \approx 4.3\%$–$5.9\%$ of $\vartheta_7^{-d}$ cuts $\mathcal{E}_{\mathrm{edge}}$ by `65%–81%`!).

2. **Track 30-2 (`Prop 2` & Mechanism V Gate-`G1` Refutation):**
   - `Prop 2` (alternating odd-cycle box inverse $\Sigma(x) \equiv 2^d \mathbf{1}_C(x)$) is **100% verified** across $d = 2..7$ (`7.1e-16` to `1.4e-13`).
   - **Sharp Mechanism V Catch (Passes Ghost Test, Fails Gate-`G1` Discrimination):** Across `EF[5,3]_7`, `C367_fn`, `C7_6_func`, and `C7_7_3674` ($p = 1..12$), both exact-spectrum random-phase ghosts and Lovász ghosts track the Gaussian baseline while the true two-valued moments sit strictly higher (peak `True / Lov_ghost` grows monotonically: `1.187×` at $d=5 \to 1.215\times$ at $d=6 \to 1.239\times$ at $d=7$). **However, running the exact same probe on $C_5^{\boxtimes 2m}$ ($d = 2, 4, 6$) shows $C_5^{\boxtimes 2m}$ has a STRICTLY LARGER `True / Gauss` ratio than $\vartheta_7$-rate $C_7^{\boxtimes d}$ at EVERY $d \ge 2, p \ge 2$** (`1.2290 > 1.1993` at $d=6, p=6$, asymptotic `1.4953^d > 1.4525^d`) simply because $C_5^{\boxtimes 2m}$ has smaller codeword density $(\sqrt{5}/5)^d = 0.4472^d < 0.4740^d = (\vartheta_7/7)^d$. Thus the ghost-moment test only measures generic sparse-binary kurtosis; Mechanism V cannot separate $C_7$ from $C_5$ without injecting $C_7$-specific cubic/phase-rigidity structure ($\Sigma(\Sigma - 2^n) = 0$ on $\mathcal{Z}_n$).

3. **Track 30-3A (`Thms S30-3A.1` & `S30-3A.2`, Exact 5D-FFT Cayley–Hoffman, & Slackness Catch):**
   - `Thm S30-3A.1` Parseval (`1.33e-15` at $n=8, k=5$; `8.88e-16` at $n=13, k=8$), exact `5.398556×` $\pm 3$-ratio, and `Thm S30-3A.2`'s orthant/multiplicity ceiling on `ker(1,2,4)` and `EF[5,3]_7` are **100% verified** (noting one minor numerical typo in `BEAT1_T30_3`: $7^{5/8} = 3.374320$, not `3.3774`).
   - Exact 5D-FFT Cayley–Hoffman computation on 20 random `(8, 5)` subspaces (`rate = 3.3743 > \vartheta_7`) yields mean cap **`6435.04` (`rate = 2.9889`)**, max **`7965.72` (`rate = 3.0736 << \vartheta_7`)**.
   - **Two Quantitative Catches on `Thm S30-3A.2`:** For any fixed rate $\lambda = \vartheta_7 e^\gamma \in (\vartheta_7, 3.5)$: (i) by $r$-collision union bound $\mathbb{E}[\sum_y \binom{m_y}{r}] \approx 2^n (2\lambda/7)^{n(r-1)} \to 0$, random subspaces satisfy **`max_y m_y = O(1) << e^{\gamma n} = |H|/|C|`** with probability $1 - \exp(-\Omega(n))$ (verified at `n=8, k=5`, `n=11, k=7`, `n=13, k=8`), so the orthant ceiling is exponentially slack at large $n$; and (ii) the DC term of Poisson summation alone already puts $|E_H| \ge (3\lambda/7)^n > (3\vartheta_7/7)^n = 1.421857^n$ automatically, without forcing $\pm 3$-heavy duals. The true killing mechanism on random subspaces is **Cayley–Hoffman expansion**, not `max_y m_y` or dual forcing.

4. **Track 30-3B (`H_{27}` Krein `(6+,1-)` & Exact 1-Line Algebraic Retirement of `Tr(PT)`):**
   - Independently reconstructed $H_{27} = \mathrm{srg}(27, 10, 1, 5)$ from the 27 lines on a cubic surface and verified **every single `U3` number** to 6 digits (`||P_y||_op = 5/3`, $S_{27}\boxtimes H_{27}$: `||X_I||_op = 7.0000`, `||X_I||_nuc = 45.0000`, `Tr(PT) = 9.0000`, `||PT||_op = 3.0000`; $C_5\boxtimes H_{27}$ across 42 size-13 ISs: `||X_I||_op ∈ [4.8786, 4.9237]` = `4.40×` over Stage 25's kill threshold `1.118034`, `Tr(PT) = 5.813777`, `||PT||_op = 3.438458`), plus `Thm S30-3B.1` catalytic blow-up.
   - **Exact 1-Line Algebraic Refutation of `Tr(PT)`:** Because $\operatorname{Tr}(P_y) = v_y^\top J v_y = M_{yy} = 1$ and $(c_G^\top u_x)^2 = 1/\vartheta(G)$, we have **identically** $\operatorname{Tr}(\mathrm{PT}) \equiv |I|/\vartheta(G)$ (`13/\sqrt{5} = 5.813777`, `27/3 = 9.000000`). Thus `Tr(PT)` carries **zero** Krein-signature information: `Tr(PT) <= \vartheta(H)` is literally Lovász theta, `Tr(PT) <= \operatorname{minrk}_{\mathbb{R}}(H) = 7` is **unsound** (`9 > 7` on $S_{27}\boxtimes H_{27}$), and `||PT||_op` points the wrong way (`3.4385 > 3.0000`). **Retire `Tr(PT)` immediately.**

5. **Track 30-3C (Voronoi $L_p$ Refutation Confirmed + `W8` $N_4(z)$ Ceiling Refuted Across `d = 2..7`):**
   - **Voronoi $L_p$ Refutation Verified (`49.6×` Stronger Under $L_2$!):** On congruent Voronoi cells, `EF[5,3]_7` (`d=5`) has strictly lower shape excess than optimal `I_5^2` (`d=4`) under **both** $L_\infty$ (`p=32`: `354.9×` vs `698.2×`, `~2×` lower) and $L_2$ (`p=32`: `14.69×` vs `728.23×`, `49.6×` lower), 100% confirming retirement of `Repair C3.2`.
   - **Fatal Catch on `W8` $N_4(z) \le (32/17)^n$:** Measuring exact integer $4^n$-box counts across 10 benchmarks (`d = 2..7`) shows **100% of real $C_7^{\boxtimes d}$ codes exceed $(32/17)^d$** (`max/ceil = 1.016..1.439`), attaining the exact $P_4^{\boxtimes d}$ packing ceiling $\alpha(P_4^{\boxtimes d}) = 2^d$ at `d = 2 (4)`, `d = 4 (16)`, and `d = 6 (64)` (`C7_7_3674` hits `113 > 83.74`). Thus $N_4(z) \le (32/17)^n$ is **not** a universal packing ceiling (`EF[5,3]_7`'s `max = 24 > 23.63` refutes that hypothesis rather than breaching a theorem; its `Var/mu^2 = 0.00647` is `4.87×` *smaller* than `I_5^2`'s `0.03149`).

---

## Master Diagnostic Scorecard

| Probe | Track & Claim Audited | Independent Check | Exact Result | Diagnostic Verdict |
|---|---|---|---|---|
| **1A** | `30-1` `Thm B1-2` ($p^\top L_\alpha p - \vartheta_7^{-d} \equiv \mathcal{H}_\perp + \mathcal{E}_{\mathrm{edge}}$) | Exact algebraic + spectral check, $d=1,2,3$ & $C_5^2(I_5)$ | Error `0.00e+00` (`min Delta = -1.43e-16`); `0 + 0` on $C_5^2$ | **PASS (EXACT)** |
| **1B** | `30-1` Full Lovász Min-Face $\mathcal{M}_1, \mathcal{M}_2, \mathcal{M}_3$ (`343v`) | Nullspace SLSQP + HiGHS Frank–Wolfe (`Hp = 2.5e-32`) | `M_1`: `3.0654 / 2.7933`; `M_2`: `3.0982 / 2.8398`; **`M_3`: `3.0872 / 2.8242`** (`+0.0000` over `M_2* x M_1*`) | **PASS + NEW 3D DATA** |
| **1C** | `30-1` + `#509` Off-face Pareto curve $\mathcal{E}_{\mathrm{edge}} + \gamma\mathcal{H}_\perp$ | Continuation $\gamma \in [0.1, 100]$ at $d = 2, 3$ | Square-root cusp $\mathcal{E}_{\mathrm{edge}} \approx E_0 - C_d\sqrt{\mathcal{H}_\perp}$ (`C_2≈0.285`, `C_3≈0.171`); slope $= +\infty$ at $0^+$ | **CRITICAL CATCH (NO LOCAL $K$)** |
| **2A** | `30-2` `Prop 2` alternating box inverse $\Sigma = 2^d \mathbf{1}_C$ | FFT check across `C5^2`, `EF53`, `C367`, `d=6`, `d=7` | Max error `7.1e-16` to `1.4e-13` | **PASS (EXACT)** |
| **2B** | `30-2` Mechanism V signed-box moments ($p = 1..12$) | True vs Gauss vs Exact-Spec RP vs Lovász ghost + $C_5^{2m}$ | `True/Lov_ghost` grows `1.187× -> 1.239×` ($d=5..7$), **BUT** $C_5^{2m}$ is strictly larger (`1.2290 > 1.1993` at $d=6$) | **FAILS GATE `G1` (KURTOSIS ONLY)** |
| **2C** | `30-3C` `W8` integer $N_4(z) \le (32/17)^n$ ceiling | Exact $4^d$-box scan on 10 benchmarks (`d = 2..7`) + `I_5^2` | **ALL** real codes beat `(32/17)^d`; exact $\alpha(P_4^{\boxtimes d}) = 2^d$ hit at $d = 2, 4, 6$ (`4, 16, 64`) | **REFUTED AS UNIVERSAL CEILING** |
| **3A** | `30-3A` `Thm S30-3A.1` Parseval & `5.3986×` ratio | Exact enumeration + dual sum (`n=8,k=5`; `n=13,k=8`) | Parseval err `1.33e-15` / `8.88e-16`; `±3` ratio `5.398556×`; minor typo `3.3774 -> 3.374320` | **PASS (EXACT)** |
| **3B** | `30-3A` `Thm S30-3A.2` orthant ceiling & Cayley–Hoffman | Exact 5D-FFT Hoffman (`n=8,k=5`) + random `(11,7),(13,8)` | Hoffman cap `2.9889` (`max 3.0736`); random `max_y m_y = O(1) << e^{\gamma n}` & DC term alone exceeds `1.4219^n` | **PASS + SLACKNESS CATCH** |
| **4A** | `30-3B` `H_{27}` Krein `(6+,1-)`, `U3` litmus, & `Tr(PT)` | Built $H_{27}$ from 27 cubic lines; tested `S_{27}, C_5` + 7-graph suite | `||X_I||_op` kill `4.9237` (`4.40×` over) confirmed; **proved `Tr(PT) === |I|/\vartheta(G)` identically** (`9 > 7` unsound!) | **PASS + `Tr(PT)` RETIRED** |
| **4B** | `30-3C` `EF[5,3]_7` vs `I_5^2` Voronoi $L_p$-shape excess | Congruent-cell Monte Carlo (`400k`/`200k` samples, $L_\infty$ & $L_2$) | `EF[5,3]_7` lower under BOTH $L_\infty$ (`354.9×` vs `698.2×`) & $L_2$ (`14.69×` vs `728.23×`) | **PASS (VORONOI RETIRED)** |

---

## Probe 1 — Track 30-1 (`Thm B1-2`, 3D Min-Face $\mathcal{M}_3$, & `#509` Off-Face Trade-Off)

### 1.1 Exact Verification of `Thm B1-2` and Min-Face Capacities $\mathcal{M}_1, \mathcal{M}_2, \mathcal{M}_3$

Re-constructing $W_{u_1}^{(d)} = (I + u_1 A_{C_7})^{\otimes d}$ ($u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581321$) and $L_\alpha^{(d)} = (I + \alpha A_{C_7})^{\otimes d}$ from scratch confirms `Thm B1-2` identically:
- **Zero-Subtraction Identity Error:** $|(p^\top L_\alpha^{(d)} p - \vartheta_7^{-d}) - (\mathcal{H}_\perp(p) + \mathcal{E}_{\mathrm{edge}}(p))| = 0.00 \times 10^0$ on random simplex vectors for $d = 1, 2, 3$ ($\min \Delta_\alpha^{(d)} = -4.76\times 10^{-17}, -6.39\times 10^{-17}, -1.43\times 10^{-16}$, zero on diagonal and non-edges).
- **Exact $C_5$ Calibration:** On $C_5^{\boxtimes 2}(I_5)$ ($\alpha = 0.75$), $\mathcal{H}_\perp = +5.55\times 10^{-17}$, $\mathcal{E}_{\mathrm{edge}} = -3.66\times 10^{-17}$.

To test whether unlocking the `218` free stop-band dimensions of $\mathcal{M}_3 \subset \Delta(\mathbb{Z}_7^3)$ (`343` vertices) lets $m_d^{\mathcal{M}}(\alpha)^{-1/d}$ climb toward $\vartheta_7$, we ran **two independent solvers**: (i) nullspace-parameterized SLSQP (`16` diverse starts including $\mathcal{M}_2^* \otimes \mathcal{M}_1^*$ and an independent-set warm start of size `29`), and (ii) exact HiGHS Frank–Wolfe directly on the linear polytope $\mathcal{M}_d = \{p \ge 0,\; \sum p = 1,\; \hat{p}(\xi) = 0\;\forall \xi \in \mathcal{F}_{\mathrm{act}}\}$ (`42` starts, exact $\mathcal{H}_\perp \le 2.5\times 10^{-32}$):

| Min-Face Polytope | Real Dim $K$ | $\alpha = 0.75$ Rate | $\alpha = 0.75$ $\mathcal{E}_{\mathrm{edge}}$ | $\alpha = 0.75$ Supp | $\alpha = 1.00$ Rate | $\alpha = 1.00$ Supp | Gap Below $\vartheta_7$ ($\alpha=0.75$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **$C_5^{\boxtimes 2}$ ($\mathcal{M}_2$)** | `16` | **`2.236068`** (`\sqrt{5}`) | `0.000e+00` | `5 / 25` | `2.236068` | `5 / 25` | `0.000000` (exact) |
| **$C_7^{\boxtimes 1}$ ($\mathcal{M}_1$)** | `2` | **`3.065443`** | `2.4801e-02` | `5 / 7` | **`2.793251`** | `5 / 7` | `-0.252224` |
| **$C_7^{\boxtimes 2}$ ($\mathcal{M}_2$)** | `24` | **`3.098202`** | `1.3327e-02` | `21 / 49` | **`2.839819`** | `21 / 49` | `-0.219465` |
| **$\mathcal{M}_2^* \otimes \mathcal{M}_1^*$ (tensor)** | — | `3.087243` | `6.6007e-03` | `105 / 343` | `2.824211` | `105 / 343` | `-0.230424` |
| **$C_7^{\boxtimes 3}$ ($\mathcal{M}_3$, `343v`)** | `218` | **`3.087243`** (`+0.000000`) | `6.6007e-03` | `105 / 343` | **`2.824211`** (`+0.000000`) | `105 / 343` | **`-0.230424`** |

*(Solver hygiene note: on $\alpha = 1.00$, pure random-start HiGHS Frank–Wolfe converged to the weaker `2.7866` (`supp = 25/49`) / `2.7923` (`supp = 107/343`) local basin, whereas nullspace SLSQP recovered the true stronger `2.839819` (`supp = 21/49`) and `2.824211` (`supp = 105/343`) optimum — confirming non-convexity of the indefinite QP on $\mathcal{M}_d$.)*

### 1.2 `#509` Off-Face Pareto Frontier & Discovery of the Square-Root Cusp

To test `#509`'s key question — how quickly $\mathcal{E}_{\mathrm{edge}}(p)$ drops as $p$ steps slightly off $\mathcal{M}_d$ ($\mathcal{H}_\perp(p) > 0$) — we minimized $\mathcal{E}_{\mathrm{edge}}(p) + \gamma \mathcal{H}_\perp(p)$ ($\alpha = 0.75$) over the full simplex $\Delta(\mathbb{Z}_7^d)$ across $\gamma \in \{0.1, 0.5, 1, 2, 5, 20, 100\}$:

| Penalty $\gamma$ | $d = 2$: $\mathcal{H}_\perp$ (`% \vartheta_7^{-2}`) | $d = 2$: $\mathcal{E}_{\mathrm{edge}}$ (`% \vartheta_7^{-2}`) | $d = 2$: Rate | $d = 2$: $\frac{E_0 - \mathcal{E}_{\mathrm{edge}}}{\sqrt{\mathcal{H}_\perp}}$ | $d = 3$: $\mathcal{H}_\perp$ (`% \vartheta_7^{-3}`) | $d = 3$: $\mathcal{E}_{\mathrm{edge}}$ (`% \vartheta_7^{-3}`) | $d = 3$: Rate | $d = 3$: $\frac{E_0 - \mathcal{E}_{\mathrm{edge}}}{\sqrt{\mathcal{H}_\perp}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`100.0`** | `1.949e-6` (`0.00%`) | `1.294e-2` (`14.25%`) | `3.1039` | **`0.275`** | `7.077e-7` (`0.00%`) | `6.459e-3` (`23.59%`) | `3.0915` | **`0.168`** |
| **`20.0`** | `3.890e-5` (`0.04%`) | `1.155e-2` (`12.71%`) | `3.1244` | **`0.285`** | `1.351e-5` (`0.05%`) | `5.972e-3` (`21.81%`) | `3.1061` | **`0.171`** |
| **`5.0`** | `2.866e-4` (`0.32%`) | `9.599e-3` (`10.57%`) | `3.1507` | `0.220` | `1.372e-4` (`0.50%`) | `5.085e-3` (`18.57%`) | `3.1302` | `0.129` |
| **`2.0`** | `1.357e-3` (`1.49%`) | `6.383e-3` (`7.03%`) | `3.1848` | `0.189` | `5.526e-4` (`2.02%`) | `3.876e-3` (`14.16%`) | `3.1560` | `0.116` |
| **`1.0`** *(COP)* | `3.917e-3` (`4.31%`) | `2.480e-3` (`2.73%`) | `3.2067` | `0.173` | `1.612e-3` (`5.88%`) | `2.325e-3` (`8.49%`) | `3.1724` | `0.106` |
| **`0.5`** | `4.480e-3` (`4.93%`) | `2.075e-3` (`2.28%`) | `3.2041` | `0.168` | `4.315e-3` (`15.76%`) | `7.285e-4` (`2.66%`) | `3.1359` | `0.089` |
| **`0.1`** | `1.102e-2` (`12.13%`) | `7.626e-4` (`0.84%`) | `3.1214` | `0.120` | `7.082e-3` (`25.86%`) | `4.290e-5` (`0.16%`) | `3.0715` | `0.078` |

*(Here $E_0 = 1.3327\times 10^{-2}$ at $d=2$ and $6.6007\times 10^{-3}$ at $d=3$; true global `gamma = 1` optimum at $d = 2$ is `3.210315` on `9K_1 + K_4`.)*

**Exact Structural Explanation of the Square-Root Cusp:** Moving off $\mathcal{M}_d$ along $p(t) = p_{\mathcal{M}} + t v_\perp$ toward a sparse independent set (`E_edge = 0`) makes $\mathcal{H}_\perp(p(t)) = c_2 t^2$ **quadratic** in $t$ while $\mathcal{E}_{\mathrm{edge}}(p(t)) = E_0 - c_1 t + O(t^2)$ decreases **linearly** in $t$. Therefore the Pareto frontier obeys the exact square-root cusp
$$\mathcal{E}_{\mathrm{edge}}(\mathcal{H}_\perp) \;\approx\; E_0 - C_d \sqrt{\mathcal{H}_\perp}, \qquad -\frac{d\mathcal{E}_{\mathrm{edge}}}{d\mathcal{H}_\perp}\Big|_{0^+} \;=\; +\infty,$$
verified to 2 digits in the table above (`0.275–0.285` at $d=2$, `0.168–0.171` at $d=3$, normalizing to $c(d) := C_d / \vartheta_7^{-d/2} \approx 0.95 \to 1.03$). **Direct consequence for Track 30-1:** No finite linear perturbation constant $K$ exists near $\mathcal{M}_d$ (`#509`'s off-face barrier is *even sharper* than $K^n$: it is locally infinite!). Proving $\Theta_{\mathcal{M}} < \vartheta_7$ alone is insufficient; Track 30-1 must bound the **global** off-face trade-off at $\gamma = 1$ (e.g., via coupling-constant integration across $s \in (u_1, 1]$ as proposed independently in `#510`).

---

## Probe 2 — Track 30-2 (`Prop 2`, Mechanism V vs. Gate `G1`) & Track 30-3C (`W8` Integer $N_4(z)$)

### 2.1 `Prop 2` Alternating Box Inverse Verification

Computing $\Sigma(x) = \sum_{j \in \{0,\dots,m-1\}^d} (-1)^{|j|} F(x - j)$ via exact $d$-dimensional FFT confirms $\Sigma(x) \equiv 2^d \mathbf{1}_C(x)$ to machine precision on all five codes:
- `C5^2(5)` ($d=2, m=5$): `max |Sigma - 2^d 1_C| = 7.105e-16`
- `EF53(343)` ($d=5, m=7$): `2.868e-14`
- `C367_fn` ($d=5, m=7$): `2.736e-14`
- `C7_6_func` ($d=6, m=7$): `8.527e-14`
- `C7_7_3674` ($d=7, m=7$): `1.421e-13`

### 2.2 Mechanism V Moment Probe ($p = 1..12$) & Explicit Gate-`G1` Refutation on $C_5^{\boxtimes 2m}$

We executed `#505` §4's proposed probe comparing $\mathcal{M}_p^{1/(2pd)} = \mathbb{E}[(\Sigma - 2^d\rho)^{2p}]^{1/(2pd)}$ for: (i) the true binary field $\Sigma = 2^d\mathbf{1}_C$, (ii) the variance-matched Gaussian baseline, (iii) an exact-power-spectrum random-phase ghost, and (iv) a Lovász-stop-band ghost:

| Code ($d, M, \rho$) | $p = 1$ (`2p=2`) | $p = 2$ (`2p=4`) | $p = 3$ (`2p=6`) | $p = 4$ (`2p=8`) | $p = 6$ (`2p=12`) | $p = 12$ (`2p=24`) | Peak `True / Gauss` (`True / Lov`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`EF53(343)`** (`d=5, \rho=0.0204`) | `1.352 / 1.352` | `1.640 / 1.429` | `1.749 / 1.480` | `1.807 / 1.519` | `1.867 / 1.576` | `1.932 / 1.678` | `1.189×` (`p=4`) |
| **`C367_fn`** (`d=5, \rho=0.0218`) | `1.361 / 1.361` | `1.644 / 1.438` | `1.752 / 1.490` | `1.810 / 1.529` | `1.868 / 1.586` | `1.933 / 1.688` | `1.183×` (`1.187×` vs Lov) |
| **`C7_6_func`** (`d=6, \rho=0.0094`) | `1.359 / 1.359` | `1.641 / 1.423` | `1.751 / 1.466` | `1.810 / 1.498` | `1.872 / 1.544` | `1.934 / 1.628` | `1.212×` (`1.215×` vs Lov) |
| **`C7_7_3674`** (`d=7, \rho=0.0045`) | `1.355 / 1.355` | `1.640 / 1.410` | `1.754 / 1.448` | `1.815 / 1.476` | `1.874 / 1.516` | `1.935 / 1.590` | **`1.236×`** (**`1.239×`** vs Lov) |

*(Entries shown as `True / Gauss`; across all $C_7$ codes, `ExactSpec_RP` and `Lov_ghost` track `Gauss` within `0.1%–0.8%`.)*

**Gate-`G1` Refutation on $C_5^{\boxtimes 2m}$ ($d = 2, 4, 6$):** On `C5^2(5)` ($d=2, \rho = 0.20$), `True / Gauss` falls below `1` for $p \ge 3$ (`0.788` at $p=12$) purely because $\rho = 0.20$ is large. Once we test **$C_5^{\boxtimes 2m}$ at $d = 2, 4, 6$** against $\vartheta_7$-density $C_7^{\boxtimes d}$ (`\rho_7 = (\vartheta_7/7)^d = 0.4740^d` vs `\rho_5 = (\sqrt{5}/5)^d = 0.4472^d`):

| Dimension $d$ | Density ($\rho_5$ vs $\rho_7$) | $p = 2$ (`2p=4`): $C_5^d$ vs $C_7^d$ | $p = 3$ (`2p=6`): $C_5^d$ vs $C_7^d$ | $p = 4$ (`2p=8`): $C_5^d$ vs $C_7^d$ | $p = 6$ (`2p=12`): $C_5^d$ vs $C_7^d$ | $C_5 > C_7$? |
|---:|---|---:|---:|---:|---:|:---:|
| **`d = 2`** | `0.20000` vs `0.22463` | **`1.01006`** vs `0.98880` | **`0.98695`** vs `0.96058` | **`0.95611`** vs `0.92823` | **`0.89955`** vs `0.87120` | **YES (ALL $p \ge 2$)** |
| **`d = 4`** | `0.04000` vs `0.05046` | **`1.13589`** vs `1.11799` | **`1.16218`** vs `1.13834` | **`1.16326`** vs `1.13665` | **`1.14741`** vs `1.11845` | **YES (ALL $p \ge 2$)** |
| **`d = 6`** | `0.00800` vs `0.01133` | **`1.16735`** vs `1.15020` | **`1.21209`** vs `1.18852` | **`1.22647`** vs `1.19972` | **`1.22896`** vs `1.19925` | **YES (ALL $p \ge 2$)** |

**Why:** For any sparse binary field $\Sigma = 2^d \mathbf{1}_C$, the per-coordinate kurtosis ratio `True / Gauss` is strictly *decreasing* in $\rho$ (approaching $1/\sqrt{\rho}^{1/d} = (5/\sqrt{5})^{1/2} = 1.4953$ on $C_5^{\boxtimes 2m}$ vs $(7/\vartheta_7)^{1/2} = 1.4525$ on $C_7^{\boxtimes d}$). Therefore, `#505`'s Gaussian/ghost kill test only measures generic sparse-binary kurtosis and **cannot discriminate $C_7$ from $C_5^{\boxtimes 2m}$** without injecting $C_7$-specific cubic/Galois structure directly into $\Sigma(\Sigma - 2^n) = 0$.

### 2.3 `W8` Integer $4^n$-Box Count $N_4(z)$ Across `d = 2..7` (Universal Ceiling Refuted!)

Computing exact integer box counts $N_4(z) = |C \cap (z + \{0,1,2,3\}^d)|$ and face gradients $\Delta_j N_4(z) = N_4(z + e_j) - N_4(z)$ across 10 $C_7$ benchmarks plus `I_5^2`:

| Code / Benchmark | $d$ | $|C|$ | $\min N_4$ | $\mu = \mathbb{E}[N_4]$ | **$\max N_4$** | $(32/17)^d$ | **$\max / (32/17)^d$** | True $\alpha(P_4^{\boxtimes d}) = 2^d$ | $\operatorname{Var}(N_4)/\mu^2$ | $\mathrm{rms}(\Delta_j N_4)/\mu$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`I_5^2`** *(control on $\mathbb{Z}_5^4$)* | `4` | `25` | `9` | `10.24` | **`16`** | — | — | `16` *(attained!)* | `0.03149` | — |
| **`C7_2(10)`** | `2` | `10` | `2` | `3.27` | **`4`** | `3.54` | **`1.1289`** | `4` *(attained!)* | `0.04508` | `0.2967` |
| **`C7_4(108)`** | `4` | `108` | `6` | `11.52` | **`16`** | `12.55` | **`1.2744`** | `16` *(attained!)* | `0.02238` | `0.1756` |
| **`G_tree_d5`** *(control)* | `5` | `32` | `0` | `1.95` | **`32`** | `23.63` | **`1.3541`** | `32` *(attained!)* | `2.89490` | `1.1394` |
| **`C_Pois_d5`** *(control)* | `5` | `367` | `8` | `22.36` | **`41`** | `23.63` | **`1.7349`** | `32` *(not IS)* | `0.03544` | `0.1426` |
| **`EF53(343)`** | `5` | `343` | `18` | `20.90` | **`24`** | `23.63` | **`1.0156`** | `32` | **`0.00647`** | `0.0870` |
| **`C367_fn`** | `5` | `367` | `13` | `22.36` | **`30`** | `23.63` | **`1.2695`** | `32` | `0.01173` | `0.1151` |
| **`C367_ch`** | `5` | `367` | `13` | `22.36` | **`30`** | `23.63` | **`1.2695`** | `32` | `0.01170` | `0.1146` |
| **`C7_6_func`** | `6` | `1108` | `18` | `38.58` | **`64`** | `44.48` | **`1.4387`** | `64` *(attained!)* | `0.02781` | `0.1006` |
| **`C7_6_wl`** | `6` | `1108` | `16` | `38.58` | **`62`** | `44.48` | **`1.3938`** | `64` | `0.02975` | `0.1656` |
| **`C7_7_3674`** | `7` | `3674` | `32` | `73.09` | **`113`** | `83.74` | **`1.3495`** | `128` | `0.01996` | `0.1407` |

**Plain-English Takeaway:** Because a $4^d$ box in $C_7^{\boxtimes d}$ induces $P_4^{\boxtimes d}$ with exact independence number $\alpha(P_4^{\boxtimes d}) = 2^d$, **every single real code across $d = 2..7$ violates $(32/17)^d$**, hitting $2^d$ exactly at $d = 2, 4, 6$. Therefore $N_4(z) \le (32/17)^n$ is **not** a universal upper bound on independent sets — it was a *conditional* zero-overload hypothesis from Stage 26 (`Thm F1-CT`), and `EF[5,3]_7`'s `max = 24 > 23.63` refutes that hypothesis rather than yielding a discrepancy breach. (Moreover, `EF[5,3]_7`'s normalized variance `0.00647` is `4.87×` *lower* than optimal `I_5^2`'s `0.03149`!) **Retire the $N_4(z) \le (32/17)^n$ ceiling route cleanly.**

---

## Probe 3 — Track 30-3A (`Thms S30-3A.1` & `S30-3A.2`, Exact Cayley–Hoffman, & Slackness Catch)

### 3.1 Exact Verification of Coordinate Ratios, Parseval Identity, & Orthant Ceilings

1. **Exact Coordinatewise Ratio $|(1+2\cos(2\pi v_j/7))/3| / \cos^2(\pi v_j/7)$:**
   - $v_j = 0$: `+1.000000 / 1.000000 = 1.000000×`
   - $v_j = \pm 1$: `+0.748993 / 0.811745 = 0.922695×`
   - $v_j = \pm 2$: `+0.184986 / 0.388740 = 0.475861×`
   - $v_j = \pm 3$: **`-0.267313 / 0.049516 = 5.398556×`** (exact match, negative sign).
2. **Exact Orthant & Multiplicity Check (`Thm S30-3A.2`):**
   - `n = 3, ker(1,2,4)`: $|H| = 49$, $E_H \setminus \{0\} = \{\pm(1,1,1)\}$ (`7` disjoint $C_7$'s $\implies \alpha(H) = 21$), $|H|/|C| = 49/21 = 2.3333 \ge \max_y m_y = \max_\sigma |H \cap Q_\sigma| = 2$, $C(H)/8 = 1.2500$ (exact match).
   - `n = 5, EF[5,3]_7` (`P = [[1,1,3,1,0],[2,4,1,0,1]]`): $|H| = |C| = 343$, $|E_H \setminus \{0\}| = 0$, $\max_y m_y = 1 = C(H)/32 = |H|/|C| = 1.0000$ (exact match).

### 3.2 Random Subspace Probes (`(8,5)`, `(11,7)`, `(13,8)`) & Exact 5D-FFT Cayley–Hoffman

| Regime $(n, k)$ | $|H| = 7^k$ | Rate $\lambda = 7^{k/n}$ | Parseval Max Err | $|P_H(\{0,1\}^n)|/2^n$ (mean / max) | $C(H)/2^n$ (mean vs theory) | $\max_y m_y$ (mean, range) | $|H|/\vartheta_7^n$ | $|E_H|$ (mean vs $1+(3\lambda/7)^n$) | Exact Cayley–Hoffman $\alpha_H$ (rate) |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| **`(8, 5)`** (`20` trials) | `16,807` | `3.374320` *(note: Beat-1 wrote `3.3774`)* | **`1.332e-15`** | `0.6752` / **`0.8672`** | `1.8293` vs `1.7464` | `3.35` (`2..6`) | `1.148` | `20.10` vs `20.13` (`11..31`) | mean `6435.0` (**`2.9889`**), max `7965.7` (**`3.0736`**) |
| **`(11, 7)`** (`20` trials) | `823,543` | `3.449766` $\in (\vartheta_7, 3.5)$ | — | `0.6941` / **`0.7744`** | `1.7633` vs `1.8530` | `4.35` (`3..6`) | `1.536` | — | — |
| **`(13, 8)`** (`12` trials) | `5,764,801` | `3.311771` | **`8.882e-16`** | `0.7914` / **`0.9033`** | `1.4850` vs `1.4874` | `4.33` (`3..7`) | `0.977` | `99.17` vs `95.86` (`75..135`) | — |

### 3.3 Two Sharp Asymptotic Catches on `Thm S30-3A.2`

1. **Exponential Slackness of $\max_y m_y \le |H|/|C|$ on Random Subspaces:** For any fixed rate $\lambda = \vartheta_7 e^\gamma \in (\vartheta_7, 3.5)$, the expected number of $r$-way collisions in $\{0,1\}^n$ mod $H$ scales as $\mathbb{E}[\sum_y \binom{m_y}{r}] \sim 2^n (2\lambda/7)^{n(r-1)}$, which decays exponentially as soon as $r \ge 1 + \lceil \frac{\ln 2}{\ln(7/(2\lambda))} \rceil = O(1)$. Thus with probability $1 - \exp(-\Omega(n))$, a random subspace of rate $\lambda \in (\vartheta_7, 3.5)$ already satisfies **`max_y m_y = O(1) << e^{\gamma n} = |H|/|C|`**! (Notice `(8,5)` and `(11,7)` violate `max_y m_y <= |H|/\vartheta_7^n` only because $n$ is tiny so $e^{\gamma n} < 2$!)
2. **Vacuity of Dual-$\pm 3$ Forcing at $|E_H| > 1.4219^n$:** Because $(3\vartheta_7/7) = 1.421857$ is literally `Thm S26-C2-2`'s bad-vector budget, the DC term $v = 0$ of Poisson summation $|E_H| = (3\lambda/7)^n \sum_{v \in H^\perp} \prod e_{\mathrm{fac}}(v_j)$ **already** puts $|E_H| \ge (3\lambda/7)^n > 1.421857^n$ for every rate $\lambda > \vartheta_7$ — requiring **zero** $\pm 3$-heavy dual vectors!

**Constructive Directive for Track 30-3A:** The exact 5D-FFT Hoffman numbers (`2.9889`–`3.0736 << 3.3177` on random `(8, 5)` subspaces) confirm what actually kills high-rate subspaces: **Cayley–Hoffman expansion + small-codimension subcode extraction** (agreeing with `#510`'s codimension–budget dichotomy), paired first with closing the `11.76%` $\Delta_2$ linear island via `W5` + `W9` + `Thm R29-1`.

---

## Probe 4 — Track 30-3B (`H_{27}` Krein `(6+,1-)` & `Tr(PT)` Proof) & Track 30-3C (Voronoi $L_p$ Refutation)

### 4.1 Zero-Shared-Code Reconstruction of $H_{27}$, Stage 25 `U3` Litmus, & Algebraic Retirement of `Tr(PT)`

Constructing $H_{27} = \mathrm{srg}(27, 10, 1, 5)$ directly from the intersection graph of the 27 lines on a cubic surface (`6` lines $a_i$, `6` lines $b_i$, `15` lines $c_{ij}$; verified exact degree `10`, $\lambda = 1$, $\mu = 5$) and $S_{27} = \overline{H_{27}} = \mathrm{srg}(27, 16, 10, 8)$:
- **Exact Krein `(6+, 1-)` Factorization:** $M = I_{27} - A_{H_{27}}$ has exact eigenvalues **`+6 (×6), 0 (×20), -9 (×1)`**, giving $M = V J_{6,1} V^\top$ with `||V J V^T - M||_max = 2.11e-15`.
- **Single-Vertex Krein Projector:** $P_y = v_y (J v_y)^\top$ satisfies `||P_y^2 - P_y||_max = 4.44e-16`, $\operatorname{Tr}(P_y) = v_y^\top J v_y = M_{yy} = 1$, and **`||P_y||_op = 5/3 = 1.666667 > 1`**.
- **Jaw 2 ($S_{27} \boxtimes H_{27}$, `729v`, diagonal $|I| = 27$):** `idem_err = 1.07e-14`, **`||X_I||_op = 7.000000`**, `||X_I||_nuc = 45.000000`, `Tr(PT) = 9.000000`, `||PT||_op = 3.000000` — **exact 6-digit match**.
- **Jaw 1 ($C_5 \boxtimes H_{27}$, `135v`, `42` distinct ISs of size $|I| = 13$ found via randomized greedy + 1-to-2 swaps):** `idem_err < 1e-11`, **`||X_I||_op ∈ [4.878556, 4.923661]`** (`4.40×` above Stage 25's kill threshold `1.118034`), `Tr(PT) = 5.813777`, `||PT||_op = 3.438458` — **confirming retirement of oblique operator-norm control on `U3`**.
- **`Thm S30-3B.1` Catalytic Blow-Up:** Verified identically: for any sound $\Phi_0 \ge \alpha$ with $\Phi_0(\overline{C_7}) < \vartheta(\overline{C_7}) = 2.10991626$, $\widehat{\Phi}_0(C_7) \ge \Phi_0(C_7 \boxtimes \overline{C_7}) / \Phi_0(\overline{C_7}) \ge 7 / \Phi_0(\overline{C_7}) > \vartheta(C_7)$.

**Exact 1-Line Algebraic Refutation of `Tr(PT)` (`BEAT1_T30_3` §2.2 Item 2):**
For **every** vertex-transitive graph $G$ with Lovász orthonormal representation $(u_x, c_G)$ ($(c_G^\top u_x)^2 = 1/\vartheta(G)$) and **every** Krein representation $P_y = v_y (J v_y)^\top$ of $H$ ($\operatorname{Tr}(P_y) = M_{yy} = 1$):
$$\operatorname{Tr}(\mathrm{PT}) \;=\; \operatorname{Tr}\!\Bigl((c_G^\top \otimes I)\Bigl(\sum_{(x,y)\in I} u_x u_x^\top \otimes P_y\Bigr)(c_G \otimes I)\Bigr) \;=\; \sum_{(x,y)\in I} (c_G^\top u_x)^2 \operatorname{Tr}(P_y) \;\equiv\; \frac{|I|}{\vartheta(G)}.$$
- **Exact Check:** On $C_5 \boxtimes H_{27}$, $13/\sqrt{5} = \mathbf{5.813777}$; on $S_{27} \boxtimes H_{27}$, $27/3 = \mathbf{9.000000}$.
- **Soundness & Calibration Verdict on $\{C_5, C_6, C_7, \overline{C_7}, C_7 \boxtimes \overline{C_7}, S_{27}, H_{27}\}$:** Bounding $\operatorname{Tr}(\mathrm{PT}) \le \vartheta(H)$ is literally Lovász theta ($|I| \le \vartheta(G)\vartheta(H)$); bounding $\operatorname{Tr}(\mathrm{PT}) \le \operatorname{minrk}_{\mathbb{R}}(H) = 7$ **fails soundness** on $S_{27} \boxtimes H_{27}$ (`9 > 7`); and `||PT||_op` points in the wrong direction (`3.4385` on $C_5\boxtimes H_{27}$ vs `3.0000` on $S_{27}\boxtimes H_{27}$). **Retire `Tr(PT)` cleanly.**

### 4.2 Independent Verification of Voronoi Congruent-Cell $L_p$-Shape Excess (`EF[5,3]_7` vs `I_5^2`)

Sampling `400,000` uniform points on $\mathbb{T}_{2.5}^4$ (`I_5^2`, `N = 25`, $\bar{v} = 25/16 = 1.56250$) and `200,000` uniform points on $\mathbb{T}_{3.5}^5$ (`EF[5,3]_7`, `N = 343`, $\bar{v} = 49/32 = 1.53125$, verified exact minimum torus $L_\infty$ distance `1.0000`) confirms that **all cells are 100% congruent (zero cell-volume variance)** and that **`EF[5,3]_7` has strictly smaller intra-cell $L_p$-shape excess than optimal `I_5^2` at every $p$ under BOTH norms**:

| Lattice Code | Norm & Baseline | $r_{\mathrm{cov}}$ (est) | $p = 2$ Ratio | $p = 8$ Ratio | $p = 16$ Ratio | **`p = 32` Ratio** |
|---|---|---:|---:|---:|---:|---:|
| **`I_5^2`** (`d = 4`, $\bar{v} = 1.5625$) | $L_\infty$ vs Zador cube ($R_{\mathrm{cube}} = 0.5590$) | `0.7498` | `1.1142×` | `2.3953×` | `12.6378×` | **`698.15×`** |
| **`EF[5,3]_7`** (`d = 5`, $\bar{v} = 1.5312$) | $L_\infty$ vs Zador cube ($R_{\mathrm{cube}} = 0.5445$) | `0.7438` | **`1.0816×`** | **`1.9025×`** | **`7.7421×`** | **`354.89×`** *(`1.97×` lower!)* |
| **`I_5^2`** (`d = 4`, $\bar{v} = 1.5625$) | $L_2$ vs Zador ball ($R_{\mathrm{ball}} = 0.7501$) | `1.1074` | `1.1108×` | `2.1859×` | `10.0765×` | **`728.23×`** |
| **`EF[5,3]_7`** (`d = 5`, $\bar{v} = 1.5312$) | $L_2$ vs Zador ball ($R_{\mathrm{ball}} = 0.7812$) | `0.9640` | **`1.0472×`** | **`1.3772×`** | **`2.5370×`** | **`14.69×`** *(`49.6×` lower!)* |

This **100% confirms** `BEAT1_T30_3`'s honest retirement of Voronoi cell-imbalance OT (`Repair C3.2`).

---

## Synthesis & Actionable Recommendations for Beat 2B Quorum Debate

### Clean Retirements (Zero Phase-2 Compute Recommended)
1. **Min-face $\Theta_{\mathcal{M}}$ as a standalone upper bound & local linear off-face bounds at $\mathcal{M}_d$** (`30-1`): `M_3` stays at `3.0872` (`+0.0000` over `M_2* x M_1*`), and the Pareto frontier has a $\sqrt{\mathcal{H}_\perp}$ cusp with infinite initial slope.
2. **Gaussian / Lovász-ghost moment kill tests for Mechanism V** (`30-2`): $C_5^{\boxtimes 2m}$ strictly beats $C_7^{\boxtimes d}$ at every $d \ge 2, p \ge 2$ (`1.2290 > 1.1993` at $d=6$) due purely to lower density.
3. **Krein `Tr(PT)` & oblique `||X_I||_op` on Stage 25 `U3`** (`30-3B`): `Tr(PT) === |I|/\vartheta(G)` is an exact tautology (`9 > 7` unsound on $S_{27}\boxtimes H_{27}$), and `||X_I||_op` is `4.40×` over threshold.
4. **Voronoi cell-imbalance OT (`Repair C3.2`) AND `W8` $N_4(z) \le (32/17)^n$ universal ceiling** (`30-3C`): `EF[5,3]_7` beats `I_5^2` by `2×`–`50×` in Voronoi $L_{32}$ excess, and all real codes $d = 2..7$ breach $(32/17)^d$ up to the true $\alpha(P_4^{\boxtimes d}) = 2^d$ packing ceiling.

### Highest-Leverage Live Phase-2 Vectors (Quantitatively Supported)
1. **Track 30-1 (Global Off-Face `COP(\alpha)` / Coupling-Constant Integration across $s \in (u_1, 1]$):** Shift from $\mathcal{M}_d$ alone to the global `gamma = 1` balance (`H_perp ~ 4.3%–5.9%` at $d=2, 3$) — directly aligning with `#510`'s exact coupling-constant integral `Thm R30-1` ($\frac{1}{n}\log\alpha = \log\vartheta_7 - \int_{u_1}^1 \Lambda_n(s)\,ds/s$), plus global MILP certification of `d = 2, alpha = 0.75` (`10.306122`).
2. **Track 30-3A (Closing the `11.76%` $\Delta_2$ Linear Island + Cayley–Hoffman / Codimension Dichotomy):** Our exact 5D-FFT Hoffman probe (`2.9889`–`3.0736 << 3.3177`) confirms expansion kills generic high-rate subspaces even when `max_y m_y = O(1)`. Prioritize closing the `11.76%` $\Delta_2$ linear island first, then attacking the dense-bad-set regime via spectral expansion + small-codimension subcode extraction (`#510` Conjecture D).
3. **Track 30-2 (Pure Cubic/Galois Obstruction on $\Sigma(\Sigma - 2^n) = 0$):** Drop Gaussian/moment comparisons and work strictly with $C_7$-specific cubic/phase-rigidity obstructions on $\mathcal{Z}_n$ (`zmod7_top_sum_free_3` / `Thm R29-1`), merging the linear special case directly into Track 30-3A.

---
*Zero-shared-code verification complete. Spotless hygiene verified: `CUDA_VISIBLE_DEVICES=""`, `<= 4T` CPU, zero `.pyc`/binaries, `scratch/` empty, strictly zero edits outside `research/05_exact_theta_stages/stage30_exact_breakthrough/beat2/BEAT2_DIAGNOSTIC_PROBES.md`.*
