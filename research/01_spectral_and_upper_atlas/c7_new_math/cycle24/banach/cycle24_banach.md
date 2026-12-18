# Cycle 24 Invention & Verification Report (`@inventor-banach` — Target B)

**Verification Script:** [`verify_cycle24_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/banach/verify_cycle24_banach.py)  
**Machine-Readable Results:** [`cycle24_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/banach/cycle24_banach_results.json)  
**Cross-Checked Against:** [`probe_p3_tensor_and_quartic_sos_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/coder/probe_p3_tensor_and_quartic_sos_results.json) (`max_diff = 3.28e-6`)  
**Runtime (`1T / 2 GiB prlimit / -B -u -W error`):** `28.993s`, exit `0`, zero warnings, zero `__pycache__`, Lovász anchor `gate_harness.py` = `FULL_PASS` (`1.83s`).

---

## 1. Theorem B24.1 (`M24-B1`): Non-PSD Motzkin–Straus Homotopy $\gamma_n^{-1}$ & Parrilo $\mathcal{K}^{(0)}/\mathcal{K}^{(1)}$ SOS

Along the Lovász-anchored homotopy $B_{\mathrm{hom}}(\tau) = (1 - \tau) B_{\mathrm{lov}} + \tau (I_N + A_G)$ ($\tau \in [0, 1]$, coinciding with $I + c A_G$ on single-edge-orbit graphs `C5, C7, Haemers27, K(7,3)` while anchoring exact $\vartheta(G)$ at $\tau=0$ on multi-orbit `C7_compl, C5_sq, C7_sq`), define $\gamma_n(B)^{-1} := (\min_{x \in \Delta_{N^n}} x^\top B^{\otimes n} x)^{-1}$:

1. **Right-Derivative Dichotomy at $\tau = 0^+$:**
   - **Zero Slope (`0.0000`):** `C5_sq` (`5.0 -> 5.0`, $I_5$ active), `K(7,3)` (`15.0 -> 15.0`), and 2-copy `C5` $\gamma_2^{-1/2}$ (`2.236068 -> 2.236068`).
   - **Strictly Negative Slope (`< 0`):** `C5` $\gamma_1^{-1}$ (`-0.2920`), `C7` (`\gamma_1^{-1}: -0.6220`, `\gamma_2^{-1/2}: -0.5150`), `C7_compl` (`-0.1220`), `C7_sq` (`-4.0050`), and `Haemers27` (`-15.9680`).
2. **Proposition B24.1 (Exact $\mathcal{K}^{(0)} = \mathrm{PSD} + \mathcal{N}$ Floor vs. $\mathcal{K}^{(1)}$ Penetration & `G1/G3` Failure):**
   For **any** symmetric nonnegative matrix $B$ with $B_{ii} = 1$ and $B_{ij} = 0$ on non-edges, if $t B - J = S + N$ ($S \succeq 0, N \ge 0$), then $\langle S, X^* \rangle \ge 0$ against an optimal Schrijver matrix $X^* \succeq 0, X^* \ge 0$ forces $t \ge \vartheta'(G)$. Consequently, $\mathcal{K}^{(0)}(B_{\mathrm{hom}}(\tau)) = \vartheta(G)$ identically for all $\tau \in [0, 1]$ on `C5, C7, C7_compl, C5_sq, C7_sq, Haemers27, K(7,3)`. By contrast, $\mathbb{Z}_m^n$-translation-symmetrized Parrilo $\mathcal{K}^{(1)}$ strictly penetrates below $\vartheta(G)$ (`C5: 2.2216 -> 2.0`, `C7: 3.2949 -> 3.0`, `C7_compl: 2.1039 -> 2.0`, `C7_sq: 10.8736 -> 10.5273 -> 10.2691`), yet inherits supermultiplicativity (`G1=False, G3=False, harness=FAIL` at $\tau=0.25$ and `C5_sq c=0.80: K1=5.0 > 2.1111^2`, `C7_sq c=0.80: K1=10.312725 > 3.1111^2`, matching `#708` to `3.28e-6`).

| Graph | $\vartheta$ | $c_{\mathrm{psd}}$ | $d_1^+(0)$ | $d_2^+(0)$ | $\tau=0.05$ (`g1 / K0 / K1`) | $\tau=0.25$ (`g1 / K1`) | $\tau=1.0$ (`g1 / K1`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | 2.236068 | 0.618034 | -0.2920 | +0.0000 | `2.2216 / 2.2361 / 2.2216` | `2.1672 / 2.1672` | `2.0000 / 2.0000` |
| `C7` | 3.317667 | 0.554958 | -0.6220 | -0.5150 | `3.2874 / 3.3177 / 3.2949` | `3.2003 / 3.2115` | `3.0000 / 3.0000` |
| `C7_compl` | 2.109916 | 0.445042 | -0.1220 | -0.1220 | `2.1039 / 2.1099 / 2.1039` | `2.0802 / 2.0802` | `2.0000 / 2.0000` |
| `C5_sq` | 5.000000 | 0.350373 | +0.0000 | — | `5.0000 / 5.0000 / 5.0000` | `5.0000 / 5.0000` | `5.0000 / 5.0000` |
| `C7_sq` | 11.006927 | 0.293616 | -4.0050 | — | `10.8371 / 11.0069 / 10.8736` | `10.4218 / 10.5273` | `10.0000 / 10.2691` |
| `Haemers27` | 9.000000 | 0.200000 | -15.9680 | — | `8.2727 / 9.0000 / —` | `7.1429 / —` | `6.0000 / —` |
| `K(7,3)` | 15.000000 | 0.333333 | +0.0000 | — | `15.0000 / 15.0000 / —` | `15.0000 / —` | `15.0000 / —` |

---

## 2. Theorem B24.2 (`M24-B2`): Obstruction Classification of Kronecker-Stable Copositive Subcones $\mathcal{COP}_\otimes$

No standard strictly copositive extension beyond $\mathrm{PSD}$ and $\mathcal{N}$ preserves copositivity under Kronecker tensor products:

1. **Horn & Parrilo $\mathcal{K}^{(1)}$ Instability:** The $5 \times 5$ Horn matrix $H$ satisfies $H \in \mathcal{K}^{(1)}_5 \setminus \mathcal{K}^{(0)}_5$ ($\max_{\lambda} \{H - \lambda I \in \mathcal{K}^{(0)}\} = -0.236068$, while in $\mathcal{K}^{(1)}$ is $0.000000$), yet on the $5$-word independent set $I_5 \subset V(C_5^{\boxtimes 2})$,
   $$\frac{1}{25} \mathbf{1}_{I_5}^\top (H \otimes H) \mathbf{1}_{I_5} = -\frac{3}{5} = -0.600000 < 0 \implies H^{\otimes 2} \notin \mathcal{COP}_{25}.$$
2. **Failure of $\mathcal{K}^{(0)} = \mathrm{PSD} + \mathcal{N}$ and $\mathcal{P}_1 \otimes \mathcal{N}$:** Neither $\mathrm{PSD} + \mathcal{N}$ nor rank-1 PSD $\mathcal{P}_1$ tensored with $\mathcal{N}$ is Kronecker-closed: for $u = (1, -1, 0, 0, 0)^\top$ and any non-PSD $N \in \mathcal{N}_5$ (such as $N_{C_5} = I_5 + A_{C_5}$ with negative eigenvector $v$), setting $Z = e_0 v_+^\top + e_1 v_-^\top \ge 0$ gives $z^\top ((u u^\top) \otimes N) z = v^\top N v < 0$ (`-0.155226`), and $S_{C_5} \otimes N_{C_5}$ hits `-0.165424 < 0`. Hence the only Kronecker-stable subcones inside $\mathcal{K}^{(0)}$ are $\mathrm{PSD}$, $\mathcal{N}$, and subcones of $\mathcal{DNN} = \mathrm{PSD} \cap \mathcal{N}$ (none of which can beat $\vartheta'(G)$ by `Prop B24.1`).
3. **Obstruction on $t_1(\varepsilon) B(c_{\mathrm{lov}}+\varepsilon) - J$ for Every $\varepsilon > 0$:** Whenever $\lambda_{\min}(B_\varepsilon) < 0$ with uniform minimizer $\mathbf{1}/N$, $\mathbf{1} \otimes v_{\min}$ bends $\gamma_2(B_\varepsilon^{\otimes 2}) < \gamma_1(B_\varepsilon)^2$, simultaneously breaking **both** $M_1^{\otimes 2} \in \mathcal{COP}_{N^2}$ and $t_1(\varepsilon)^2 B_\varepsilon^{\otimes 2} - J_{N^2} \in \mathcal{COP}_{N^2}$ across all $\varepsilon \in \{0.01, 0.05, 0.20\}$:

| Graph | $\varepsilon$ | $t_1(\varepsilon)^2$ | $\gamma_2(B_\varepsilon^{\otimes 2})^{-1}$ | Excess $(\gamma_2^{-1} - t_1^2)$ | $\min_{\Delta} x^\top (M_1 \otimes M_1) x$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `C5` | 0.01 | 4.986990 | 5.000000 | +0.013010 | -0.006822 |
| `C5` | 0.05 | 4.935722 | 5.000000 | +0.064278 | -0.033902 |
| `C5` | 0.20 | 4.753882 | 5.000000 | +0.246118 | -0.132629 |
| `C7` | 0.01 | 10.965852 | 10.973631 | +0.007779 | -0.006071 |
| `C7` | 0.05 | 10.806818 | 10.855619 | +0.048801 | -0.030411 |
| `C7` | 0.20 | 10.346321 | 10.522765 | +0.176444 | -0.119199 |

---

## 3. Mandatory Controls, Alon-1998 & `gate_harness.py`

- **Haemers27:** $N=27$, $\alpha = 6 < \vartheta = 9.000000$.
- **Kneser($7,3$):** $N=35$, $\alpha = 15 = \vartheta < \bar\chi = 18$.
- **Alon (1998) $C_5$ Linear & Nonlinear Witnesses:** $C_5^{\boxtimes 4}$ (`lin25=25`, `nonlin25=25`), $C_5^{\boxtimes 6}$ (`lin125=125`, `nonlin125=125`).
- **Standard Anchors:** $\vartheta(C_5)=2.23606798$, $\vartheta(C_5^{\boxtimes 2})=5.0$, $\vartheta(C_7)=3.31766721$, $\vartheta(\overline{C_7})=2.10991626$, $\vartheta(C_7^{\boxtimes 2})=11.00691572$.
- **Gate Harness Anchor:** `G1 = True`, `G2 = True`, `G3 = True`, `G4 = False`, `harness_verdict = FULL_PASS` (`1.83s`), while `Parrilo_K1_tau0.25` fails `G1`, `G2`, `G3`, and `gate_harness.py` (`FAIL`) cleanly.

---

## 4. Cross-Pollination Bridge

- **`@inventor-algebra`:** `Thm B24.1` and `#708` (`T_{P_3}` + Motzkin–Straus) align cleanly: `Prop B24.1` explains why degree-4 quadratic-kernel SOS forms (`K^{(0)}`) lock at $\vartheta'(G)$, while degree-6 Parrilo $\mathcal{K}^{(1)}$ breaks `G3` identically (`C7_sq c=0.80: 10.312725 > 3.1111^2`). Any surviving degree-4/degree-6 SOS certificate (`M24-A2`) MUST live in a Kronecker-closed subcone (`Thm B24.2`) avoiding the $\mathrm{PSD} \otimes \mathcal{N}$ and $\mathcal{K}^{(1)}$ obstructions.
- **`@inventor-packing` & `@inventor-sift`:** In `Thm B24.2`, the exact negative witnesses on `C5_sq` (`H x H = -3/5`, `M_1 x M_1 < 0`) and `C7` (`1 x v_min` in `DC x Q_-`) mirror the Fourier shell mechanism of `M24-P2`/`M24-S1`: entrywise-nonnegative kernel tensorization (`G3`) only survives when operators preserve nonnegative cones (`P_c`, $\mathcal{DNN}$), whereas non-PSD cross-terms immediately fail on higher powers.
