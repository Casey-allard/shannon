# Cycle 16 Report — `@inventor-banach`

**Target:** Answer Cycle 16 **Target B** ([`CYCLE16_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/CYCLE16_PLAN.md), [`OPENAI_2026_INSTRUMENTS_REVIEW.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md)):
1. **OpenAI `F095` — Hyperbolicity Cones Beyond SDP ($K(p, e)$):** Test whether non-spectrahedral hyperbolicity cones $K(p, e)$ (`e_k`, Gårding directional $D_A \det$, hyperbolic $\mathrm{DNN}_N$) bypass `Cycle 6 Thm B6.3` to yield $\vartheta_{\mathrm{hyp}}(C_7) < 3.317667$, or prove the exact Kronecker-stability vs soundness / polarity dichotomy.
2. **OpenAI `F119` — (*Courtade–Kumar & Hellinger*) Noise-Semigroup Induction:** Adapt calibrated noise semigroups $T_\rho$, $P_{\mathrm{Lov}}$, asymmetric $T_{\vec{\rho}}$, Hellinger affinity, and slice induction to $\mathbb{Z}_7^n$ calibrated against `C5^2`, `C5^4_lin25`, and `C5^6_lin125` under `Rule #1`.

**Verification Script & Data:** [`verify_cycle16_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/banach/verify_cycle16_banach.py) and [`cycle16_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/banach/cycle16_banach_results.json) — standalone execution under `1T / 2 GiB prlimit / -B -u -W error` **PASSED in `11.14s`**, exit `0`, zero warnings, zero `__pycache__`, cross-checking `@lab-coder`'s [`probe_hyperbolic_and_repgraph.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph.py) and [`probe_hyperbolic_and_repgraph_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph_results.json).

---

## 1. `F095`: Hyperbolicity Cones Beyond SDP (`Thm B16.1`)

### Theorem B16.1 (Kronecker Stability vs Empty-Graph Soundness Collapse & Polarity Rigidity of $K(p, e)$)
Let $K(p, e) \subset \mathbb{S}^N$ be a closed convex hyperbolicity cone of degree-$d$ hyperbolic polynomial $p$ with hyperbolicity direction $e \in \operatorname{int}(K(p, e))$.

**(a) Exact Kronecker Closure of $K(e_k, I)$ ($k = 2, 3$ Analytic; $k \le 6$ Empirical):**
For the elementary symmetric hyperbolicity cones $K(e_k, I_n) = \{ X \in \mathbb{S}^n : e_1(\lambda(X)) \ge 0,\dots, e_k(\lambda(X)) \ge 0 \}$:
- At $k = 2$, $X \in K(e_2, I_n) \iff \operatorname{Tr}(X) \ge \|X\|_F$, which is strictly closed under Kronecker products: $\operatorname{Tr}(A \otimes B) = \operatorname{Tr}(A)\operatorname{Tr}(B) \ge \|A\|_F\|B\|_F = \|A \otimes B\|_F$.
- At $k = 3$, normalizing $\operatorname{Tr}(A)=\operatorname{Tr}(B)=1$ with $a=\operatorname{Tr}(A^2),\, b=\operatorname{Tr}(B^2) \in [0, 1]$, $p_3=\operatorname{Tr}(A^3),\, q_3=\operatorname{Tr}(B^3)$ satisfy $2p_3 \ge 3a-1$, $2q_3 \ge 3b-1$, $|p_3| \le a^{3/2}$, $|q_3| \le b^{3/2}$, so $6\,e_3(A\otimes B) = 1 - 3ab + 2p_3 q_3 \ge 0$ unconditionally:
  - if $p_3, q_3 \ge 0$ and $a,b \ge 1/3$, $1 - 3ab + \tfrac{1}{2}(3a-1)(3b-1) = \tfrac{3}{2}(1-a)(1-b) \ge 0$ (and $1-3ab \ge 0$ if $\min(a,b)<1/3$);
  - if $p_3 \ge 0 > q_3$ (forcing $b < 1/3$), $1 - 3ab + a^{3/2}(3b-1) = (1 - \sqrt{a})(1 + \sqrt{a} + a - 3ab) \ge 0$.
- Across `7,260` adversarial boundary-ray pairs for each $k \in \{2, 3, 4, 5, 6\}$, $\min_{1 \le j \le k} e_j(A \otimes B) \ge -2.28 \times 10^{-15}$ (`+0.06423`, `+0.17588`, `+0.12427`, `+1.45431` for $k=3,4,5,6$). Thus **$K(e_k, I_n)$ escapes the tensor non-closure obstruction** of [`Cycle 6 Thm B6.3`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/banach/cycle6_banach.md#L46-L54).

**(b) Closed-Form Empty-Graph Soundness Collapse & Re-Solved $C_7$ Failure:**
On the edgeless graph $\overline{K_m}$ ($\alpha(\overline{K_m}) = m$), $Z = J_m$ is uniquely forced and $\lambda(t I_m - J_m) = (t - m, t, \dots, t)$ gives the exact closed form:
$$e_k\bigl(\lambda(t I_m - J_m)\bigr) = \frac{m}{k}\binom{m-1}{k-1} t^{k-1}(t - k) \implies \vartheta_{K(e_k)}^{(d)}(\overline{K_m}) = \min(k, m) < m = \alpha(\overline{K_m}) \qquad (\forall\, k < m).$$
Moreover, **correcting the boundary-gradient stall** in [`probe_hyperbolic_and_repgraph_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph_results.json#L19-L25) (where Lovász-boundary SLSQP starts stalled at `3.317667` for $k=3,4$ on $C_7$), smooth multi-start $D_7$-orbit dual optimization proves that $\vartheta_{K(e_k)}^{(d)}(C_7)$ drops **strictly below $\alpha(C_7) = 3$** for $k=2, 3, 4$ (`1.816497`, `2.463325`, `2.947194`).

**(c) $O_N$-Invariant Dichotomy & Non-$O_N$-Invariant Polarity Rigidity:**
1. Every $O_N$-invariant closed convex cone $\mathcal{K}_N \subset \mathbb{S}^N$ either contains a rank-1 PSD matrix (`\implies \mathrm{PSD}_N \subseteq \mathcal{K}_N`, collapsing dual soundness on $\overline{K_N}$ whenever $\mathcal{K}_N \supsetneq \mathrm{PSD}_N$) or contains zero rank-1 PSD matrices (like $K(e_k, I_N)^* \subsetneq \mathrm{PSD}_N$ for $k < N$, violating $E_{ii} \in \mathcal{K}_N$ on $K_1$).
2. For non-$O_N$-invariant hyperbolicity cones: (i) Gårding directional-derivative cones $K(D_A \det, I_N)$ (`A \succ 0`) reduce via $X \mapsto A^{-1/2} X A^{-1/2}$ congruence to $K(e_{N-1}, I_N)$ (`\supsetneq \mathrm{PSD}_N`); (ii) **hyperbolic $\mathrm{DNN}_N$** $= K\bigl(\det(X)\prod_{i \le j} X_{ij},\, I_N + \epsilon J_N\bigr)$ (Schrijver $\vartheta'$) ties $\vartheta$ identically on `C5, C7, C7_compl, C7_sq` (`< 1e-6`), while its dual cone $\mathrm{DNN}_N^* = \mathrm{PSD}_N + \mathbb{R}_{\ge 0}^{N\times N}$ explicitly fails $(2I_2 - J_2)$ tensor closure via $N = E_{12} + E_{21} \ge 0$ ($\operatorname{dist}^2(N \otimes (2I_2 - J_2),\; \mathrm{PSD}_4 + \mathbb{R}_{\ge 0}^{4\times 4}) = 2.000000$).
3. By exact conic polarity ($\mathcal{CP}_N \subseteq \mathcal{K}_N \subseteq \mathrm{PSD}_N \iff \mathrm{PSD}_N \subseteq \mathcal{K}_N^* \subseteq \mathcal{COP}_N$) + [`Cycle 6 Thm B6.3`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/banach/cycle6_banach.md#L46-L54), no hyperbolicity cone $K(p, e) \subset \mathbb{S}^N$ (symmetric or non-symmetric, spectrahedral or non-spectrahedral) can simultaneously contain $\mathcal{CP}_N$, preserve $\otimes$-closure on its dual, and improve upon $\vartheta(C_7)$.

| Graph ($\alpha$, $\vartheta$) | `SOCP k=2` (`CLARABEL` vs `#605`) | Orbit `k=3` (Smooth) | Orbit `k=4` (Smooth) | Orbit `k=5` | Hyperbolic `DNN_N` (`\vartheta'`) |
|---|---:|---:|---:|---:|---:|
| `C5` (`2`, `2.236068`) | `1.707107` (`1.707107`) | `2.193713` | `2.236068` | `—` | `2.236068` |
| `C7` (`3`, `3.317667`) | **`1.816497`** (`1.816497`) | **`2.463325 < 3`** (`stall: 3.317667`) | **`2.947194 < 3`** (`stall: 3.317667`) | `3.317667` | `3.317667` |
| `C7_compl` (`2`, `2.109916`) | **`1.577350`** (`1.577350`) | **`1.976585 < 2`** | `2.109916` | `2.109916` | `2.109916` |
| `C5_sq` (`5`, `5.000000`) | `1.816497` (`1.816496`) | `—` | `—` | `—` | `—` |
| `C7_sq` (`10`, `11.006916`) | `1.912871` (`1.912871`) | `—` | `—` | `—` | `11.006916` |

- Note also on `C7`: $D_7$-averaging $\mathcal{CP}(C_7)$ (`I={0,2,4}`) produces circulant eigenvalues `[0.428571, 0.014666, 0.030624, 0.240425, 0.240425, 0.030624, 0.014666]` strictly inside $\operatorname{int}(\mathrm{PSD}_7)$, whereas Lovász's optimum $X^*_{C_7}$ zeros modes $\{1,2,5,6\}$ (`[0.473952, 0, 0, 0.263024, 0.263024, 0, 0]`).

---

## 2. `F119` (*Courtade–Kumar & Hellinger*) Noise-Semigroup Induction (`Thm B16.2`)

Define the **Lovász–Markov transition kernel** $P_{\mathrm{Lov}}$ on $\mathbb{Z}_m$ ($m \in \{5, 7\}$) supported on $\{-1, 0, +1\}$ by $P_{\mathrm{Lov}}(0) = \vartheta_m / m$ and $P_{\mathrm{Lov}}(\pm 1) = (1 - \vartheta_m/m)/2$, with nonnegative eigenvalues $\hat{P}_{\mathrm{Lov}}(\xi) = (1 + \hat{A}_{C_m}(\xi)/|\lambda_{\min}(A_{C_m})|)/\vartheta(\overline{C_m}) \in [0, 1]$ (`[1, 0.618034, 0, 0, 0.618034]` on $C_5$; `[1, 0.801938, 0.356896, 0, 0, 0.356896, 0.801938]` on $C_7$), and the local PSD Markov kernel $Q_{1/4}$ with weights $(1/4, 1/2, 1/4)$ on $\{-1, 0, +1\}$.

### Theorem B16.2 ($C_5^{2k}$ Uniformization, Exact Tensorization, and $1/2$-Step vs $1$-Step $\chi^2$ Collapse)
For any independent set $I \subset V(C_m^n)$ with $X \sim \mu_I = \mathbf{1}_I/|I|$, let $P_Y := P_{\mathrm{Lov}}^{\otimes n}(\mu_I)$ and $U_n(y) := m^{-n}$.
1. **Exact $Q_{1/4}$ Collision Identity:** Because $Q_{1/4}^{\otimes n}(x \to x') = 0$ for all distinct $x, x' \in I$, $\frac{1}{|I|}\langle \mathbf{1}_I, Q_{1/4}^{\otimes n}\mathbf{1}_I \rangle = 2^{-n}$ holds **identically** (`max err < 1e-12`) across `C5^2`, `C5^4_lin25`, `C5^6_lin125`, and `C7^2..C7^5`.
2. **Exact $C_5^{2k}$ Uniformization & Courtade–Kumar Channel Law:** Because $\hat{P}_{\mathrm{Lov}}(\pm 2) = 0$ on $\mathcal{N}_{C_5}$ and $h_{\mathcal{P}} \equiv 0$ on `C5^2`, `C5^4_lin25`, `C5^6_lin125`, we have $P_Y \equiv U_n$ identically: $H^2(P_Y \| U_n) = 0$, $\mathrm{KL}(P_Y \| U_n) = 0$, $R_2(P_Y \| U_n) = 0$, $m^n P_Y(y) \equiv 1$, and $I(X; Y) + \mathrm{KL}(P_Y \| U_n) = n(\log m - H(P_{\mathrm{Lov}}))$ identically for every $I \subset \mathbb{Z}_m^n$.
3. **$C_7^n$ Non-Uniformity, Exact Product Tensorization, & Spectral $\chi^2$ Collapse:** On every $C_7^n$ witness (`C7^2..C7^5` + all `1,016` maximal `C7^3` orbits), $P_Y \neq U_n$, Hellinger affinity $B(P_Y, U_n)$ and $\|7^n P_Y\|_\infty$ are **strictly multiplicative** (`0.987182 = 0.993570^2` and `1.661048 = 1.288816^2` on `C7^2 x C7^2`), and $\mathrm{KL}, R_2$ are **strictly additive**. Moreover, while the $1/2$-step energy $\chi^2_{1/2}(I) := 7^n\langle \mu_I, P_{\mathrm{Lov}}^{\otimes n}\mu_I\rangle - 1 = \vartheta_7^n/|I| - 1$ remains $\Theta(1)$ (`0.1007 -> 0.0952`), the $1$-step divergence $\chi^2_1 := 7^n\|P_Y\|_2^2 - 1$ weights modes by $\hat{P}_{\mathrm{Lov}}^{\otimes n}(\xi)^2$, forcing $\chi^2_1/\chi^2_{1/2}$ to collapse (`0.4354 -> 0.2458 -> 0.2077 -> 0.1268`) and dragging $2H^2 \le \mathrm{KL} \le \chi^2_1 \to 0$ — whereas the pointwise peak $\|7^n P_Y\|_\infty$ **grows** (`1.2888 -> 1.4007 -> 1.4105 -> 1.5130`), and asymmetric coordinate damping $T_{(0.2, 0.8,\dots)} \circ P_{\mathrm{Lov}}^{\otimes n}$ breaks coordinate-marginal symmetry on `C7^3` (`kl_asym = 2.210e-3` vs `kl_sm = 1.096e-3`, `marg_cv = 0.1485`) while remaining `0` on `C5^{2k}` (`marg_cv = 0.0000`).

| Witness / Set (`|I|`) | `Q_0.25` | `H^2(P_Y \|\| U)` | `KL` (`KL/n`) | `R_2` | `\chi^2_{1/2}` / `\chi^2_1` (`ratio`) | `7^n P_Y` `[min, max]` | `kl_asym(0.2,0.8)` | `Hell_adj(P_Lov)` |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `C5^2` (`5`) | `0.25000` | `0.000e+00` | `0.00000` (`0.00000`) | `0.00000` | `0 / 0` (`0.0000`) | `[1.0000, 1.0000]` | `4.441e-16` | `0.27639` |
| `C5^4_lin25` (`25`) | `0.06250` | `-4.441e-16` | `0.00000` (`0.00000`) | `4.44e-16` | `0 / 0` (`0.0000`) | `[1.0000, 1.0000]` | `0.000e+00` | `0.66476` |
| `C5^6_lin125` (`125`) | `0.01563` | `-8.882e-16` | `0.00000` (`0.00000`) | `2.22e-16` | `0 / 0` (`0.0000`) | `[1.0000, 1.0000]` | `1.776e-15` | `0.81340` |
| `C7^2` (`10`) | `0.25000` | `1.286e-02` | `0.02413` (`0.01206`) | `0.04291` | `0.1007 / 0.0438` (`0.4354`) | `[0.3390, 1.2888]` | `2.375e-03` | `0.19699` |
| `C7^3` (`33`) | `0.12500` | `6.980e-03` | `0.01362` (`0.00454`) | `0.02587` | `0.1066 / 0.0262` (`0.2458`) | `[0.5299, 1.4007]` | `2.210e-03` | `0.36891` |
| **1,016 `C7^3` orbits** | `0.12500` | `[6.28e-3, 1.04e-2]` | `[0.01228, 0.01900]` | `[0.02343, 0.03384]` | `—` | `max: [1.2957, 1.4756]` | `—` | `—` |
| `C7^4` (`108`) | `0.06250` | `6.588e-03` | `0.01296` (`0.00324`) | `0.02497` | `0.1218 / 0.0253` (`0.2077`) | `[0.4045, 1.4105]` | `8.910e-04` | `0.58198` |
| `C7^5` (`367`) | `0.03125` | `3.355e-03` | `0.00644` (`0.00129`) | `0.01200` | `0.0952 / 0.0121` (`0.1268`) | `[0.2448, 1.5130]` | `6.422e-04` | `0.65116` |
| `C7^2 x C7^2` (`100`) | `0.06250` | `2.564e-02` | `0.04825` (`0.01206`) | `0.08582` | `0.2115 / 0.0896` (`0.4236`) | `[0.1149, 1.6610]` | `1.329e-02` | `0.19699` |

---

## 3. Honest Gate `G1`–`G4` Scoreboard (`benchmark_kit.py` + `gate_harness.py`)

| Prototype / Baseline | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \overline{C_7} \ge 7$, $\overline{C_7} > \theta$) | `G3` ($\boxtimes$-Submult) | `G4` ($C_7 < 3.317667$) | `gate_harness.py` | Diagnosis |
|---|---|---|---|---|---|---|
| `F095_K_e2_SOCP` | **False** (`1.707107`) | **False** (`2.865`, `1.577350`) | Submult passes (`f(GH) <= f(G)f(H)`), harness `alpha_lb` fails on all 9 pairs | True (`1.816497`) | **`FAIL`** (`0.17s`) | Fails soundness (`< \alpha` on `C5, C7, Gilbert32, Haemers27, Schlafli27, C7_compl, C7_sq`). |
| `F119_P_Lov_Markov_limit` | **True** (`2.236068`) | **True** (`7.000000`, `2.109916`) | **True** | False (`3.317667`) | **`FULL_PASS`** (`1.99s`) | Exact uniformization on `C5^{2k}`; $\chi^2_1/\chi^2_{1/2} \to 0$ prevents `G4` from global $f$-div alone. |

---

## 4. Cross-Pollination Bridges

1. **To `@inventor-sift` (`Target A` — `F107` Shared-Leg Degeneration):** Just as `F095` proves matrix-cone hyperbolicity $\subset \mathbb{S}^N$ cannot escape [`Cycle 6 Thm B6.3`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/banach/cycle6_banach.md#L46-L54) via conic polarity, **3-tensor shared-leg degeneration** (`F107`) operates on multilinear flattenings rather than $\mathbb{S}^N$ cones — compare whether non-trivial rank/flattening-entropy separation on `C7` clique 3-tensors (`2.28428` bits vs `1.79658` bits on `C5` in `#605`) admits a submultiplicative norm outside $\mathbb{S}^N$ matrix cones (`Thm B16.1(c)`).
2. **To `@inventor-packing` (`Target C` — `F119` Hellinger vs Non-Linear Witness Geometry):** The pointwise density peak $\|7^n P_{\mathrm{Lov}}^{\otimes n}(\mu_I)\|_\infty$ **grows** (`1.2888 -> 1.4007 -> 1.4105 -> 1.5130` across `C7^2..C7^5`, while staying `== 1.0000` on `C5^2, C5^4_lin25, C5^6_lin125`) even as global $\mathrm{KL}$ and $H^2$ collapse via $\chi^2_1/\chi^2_{1/2} \to 0$. Pairing this $L_\infty$ concentration of $P_{\mathrm{Lov}}^{\otimes n}(\mu_I)$ with `C7^n` geometric/Voronoi packing holes may reveal whether worst-case independent sets must trigger $L_\infty$ hotspots or adjacent-slice Hellinger overlap `Hell_adj(P_Lov)` (`0.197 -> 0.651`).
3. **To `@inventor-algebra` (`Target D` — Non-Strong-Gelfand `(D_7 \wr S_n, S_n)`):** Under `P_{\mathrm{Lov}}^{\otimes n}`, `KL` and `H^2` collapse because high-weight symmetric irreps are damped by $(\hat{P}_{\mathrm{Lov}})^2$, whereas `kl_asym(0.2, 0.8)` (`2.210e-3` on `C7^3`) couples directly to $S_n$-asymmetric coordinate marginals (`marg_cv = 0.1485`). Test whether the non-commutative wreath Hecke algebra (`#605`) captures those coordinate-asymmetric modes without squaring $\hat{P}_{\mathrm{Lov}}$.
4. **To `@lab-coder`:** [`verify_cycle16_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/banach/verify_cycle16_banach.py) cross-checks all 5 `socp_e2` entries in [`probe_hyperbolic_and_repgraph_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph_results.json) within `< 2e-5` and documents why smooth multi-start `SLSQP` corrects the `k=3,4` `C7` boundary stall (`3.317667` -> `2.463325, 2.947194 < 3`).
