# Cycle 12 Target C Report (`@inventor-packing`): Dist-2/3 Contact Asymmetry, `c_null=1` Coupling, `(c_0, c_1, c_2)` Spectral Shift, and `Rule #1` Obstruction

**Deliverables:** [`verify_cycle12_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/packing/verify_cycle12_packing.py) (`0.91s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`; cross-checked at `max_err = 1.22e-15` against [`probe_triple_fourier_and_c2p_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/coder/probe_triple_fourier_and_c2p_results.json) and [`probe_global_expander_and_sigma_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/coder/probe_global_expander_and_sigma_results.json)), bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and `gate_harness.py`.

---

## 1. Theorem P12-1: Exact `(A_2 - A_3)` Contact Asymmetry & `c_null = 1` Coupling

Let $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ be any independent set in $C_7^{\boxtimes n}$, $c_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958$, and $M_{\mathrm{dual}} = I_7 + c_1 A_1$ (DFT eigenvalues $[2.109916,\, 1.692021,\, 0.753020,\, 0.0]$ on classes $0, \pm 1, \pm 2, \pm 3$). Split $W_{\mathrm{c}} = W_{\mathrm{c},2} + W_{\mathrm{c},3}$ by unique non-edge distance $r \in \{2, 3\}$ (`(W_{c,r})_{x,y} = c_1^{d_{\mathrm{adj}}(x,y)} / \vartheta_7`).

1. **Exact Kronecker Identities (`atol < 1e-12`):**
   $$W_{\mathrm{c}} = \frac{1}{\vartheta_7}\sum_{i=1}^n \bigl((A_2 + A_3)^{(i)} \otimes M_{\mathrm{dual}}^{\otimes([n]\setminus\{i\})}\bigr)\big|_{I\times I}, \qquad W_{\mathrm{c},2} - W_{\mathrm{c},3} = \frac{1}{\vartheta_7}\sum_{i=1}^n \bigl((A_2 - A_3)^{(i)} \otimes M_{\mathrm{dual}}^{\otimes([n]\setminus\{i\})}\bigr)\big|_{I\times I},$$
   with disjoint support $W_{\mathrm{c},2} \circ W_{\mathrm{c},3} = 0$ (matching `@inventor-banach` `Thm B12.2` $\operatorname{Tr}(W_{\mathrm{c},2} W_{\mathrm{c},3}) = 0$).
2. **Exact Fourier Decompositions (`atol < 1e-11`):**
   With $W[\xi] = |\hat{1}_I(\xi)|^2 / (7^n |I|)$, Lovász contact distribution $p_I(\xi) = W[\xi]\prod_{j=1}^n \lambda_{M_d}(\xi_j)$ ($\sum_{\mathcal{P}_{\mathrm{all}}} p_I = 1$, $p_I(0) = |I|/\vartheta_7^n$), and the **single-null $\mathcal{N}(c_1)$ spectral sum**
   $$S_{\mathcal{N}(c_1)}(I) := \frac{1}{n}\sum_{\xi:\, c_{\mathrm{null}}(\xi)=1} W[\xi] \prod_{j:\, |\xi_j|\neq 3} \lambda_{M_d}(\xi_j) \ge 0,$$
   both $k_{\mathrm{c}}/n = \frac{1}{|I|n}\mathbf{1}^\top W_{\mathrm{c}} \mathbf{1}$ and $(k_2 - k_3)/n = \frac{1}{|I|n}\mathbf{1}^\top(W_{\mathrm{c},2}-W_{\mathrm{c},3})\mathbf{1}$ obey:
   $$\frac{k_{\mathrm{c}}}{n} = \frac{4}{7}p_I(0) + \sum_{\xi \in \mathcal{P}} p_I(\xi)\bar{w}_{\mathrm{c}}(\xi) + \underbrace{\frac{2\cos(\pi/7)-1}{\vartheta_7}}_{+\,0.2417174} S_{\mathcal{N}(c_1)}(I),$$
   $$\frac{k_2 - k_3}{n} = \sum_{\xi \in \mathcal{P}} p_I(\xi)\bar{w}_{23}(\xi) + \underbrace{\frac{\widehat{D_{23}}(\pm 3)}{\vartheta_7}}_{+\,0.5100034} S_{\mathcal{N}(c_1)}(I),$$
   where $\bar{w}_{\mathrm{c}}$ weights classes $(0, \pm 1, \pm 2)$ by $(+4/7,\, -0.40028,\, -0.22214)$ and $\bar{w}_{23}$ weights them by $(0,\, +0.24172,\, -1.22039)$.
3. **Why Dist-2 Takes `2/3` (`k2_share ~ 0.667..0.679`) & Monotonic Frobenius Flattening:**
   Because $\widehat{D_{23}}(\pm 3)/\vartheta_7 = +0.5100034 > 0$ with **zero DC mode**, `c_null=1` locks $S_{\mathcal{N}(c_1)} \in [0.48193, 0.49200]$ across all `1,016` `C7_cube(33)` orbits (`N(c1) = +0.24579..+0.25092`, vs `0.4842..0.4913` on `C7_sq, C7_p4, C7_p5`), keeping $k_2/(k_2+k_3) \in [0.66114, 0.68063]$ while simultaneously supplying `+0.117..+0.119` to $k_{\mathrm{c}}/n$. Meanwhile, top eigenvalues scale linearly (`Wc2_lmax: 0.8544 -> 2.1014`, `Wc3_lmax: 0.4679 -> 1.0466`) and Frobenius energies flatten monotonically (`F2(Wc2): 0.0902 -> 0.0429`, `F2(Wc3): 0.0371 -> 0.0134`), vs frozen `0.0902 / 0.0371` on `PROD_C7_sq^2` and `0.1528 / 0` on `C5_sq == C5_p4`.
4. **`M_asym(s, \beta)` Signed Audit:** Shifting $J \mapsto I + A_1 + (1+s)A_2 + (1-s)A_3$ yields eigenvalues $2.109916$ (`k=0`), $+0.408991 s$ (`k=±1`), $-0.918994 s$ (`k=±2`), $+0.510003 s$ (`k=±3`). Any $s > 0$ inflates mode $\pm 3$ above $0$ (creating positive `N(c1)` leakage), while $s < 0$ violates PSDness on modes $\pm 1, \pm 3$.

---

## 2. Theorem P12-2: `(c_0, c_1, c_2)` Spectral Shift, `leak_P`, and the `Rule #1` Obstruction

| Set ($m, n, N$) | `wh0` ($\|I\|/\vartheta_m^n$) | `hP` ($\|f_{\mathcal{P}}\|_2^2/N$) | `leak_P` | `(c0_P, c1_P, c2_P)/n` | $\mathbb{E}_{h_{\mathcal{P}}}[\ln\Lambda]/n$ | `S_{Nc1}` | `k2_share` | `lmin(Lc)/n` | `F2(Wc2, Wc3)` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|
| `C5_sq(5)` | `1.0000` | `0.0000` | `0.00000` | `(0.000, 0.000, 0.000)` | `+0.00000` | `0.5528` | `1.0000` | `0.0000` | `(0.1528, 0.0000)` |
| `C5_p4(25)` | `1.0000` | `0.0000` | `0.00000` | `(0.000, 0.000, 0.000)` | `+0.00000` | `0.5528` | `1.0000` | `0.0000` | `(0.1528, 0.0000)` |
| `{0}xC5_sq(5)` | `0.4472` | `0.0800` | `0.05645` | `(0.667, 0.333, 0.000)` | `+0.64432` | `0.5019` | `1.0000` | `0.1843` | `(0.1019, 0.0000)` |
| `C7_sq(10)` | `0.9085` | `0.0685` | `0.04111` | `(0.057, 0.330, 0.613)` | `+0.04221` | `0.4913` | `0.6794` | `0.0806` | `(0.0902, 0.0371)` |
| `{0}xC7_sq(10)` | `0.2738` | `0.1655` | `0.09260` | `(0.501, 0.222, 0.278)` | `+0.41168` | `0.4228` | `0.6794` | `0.2866` | `(0.0601, 0.0247)` |
| `PROD_C7_sq^2(100)` | `0.8254` | `0.0326` | `0.02717` | `(0.461, 0.189, 0.351)` | `+0.34382` | `0.4913` | `0.6794` | `0.0806` | `(0.0902, 0.0371)` |
| `C7_cube#0(33)` | `0.9037` | `0.0667` | `0.04243` | `(0.079, 0.311, 0.609)` | `+0.05005` | `0.4849` | `0.6666` | `0.0794` | `(0.0710, 0.0261)` |
| `C7_p4(108)` | `0.8914` | `0.0680` | `0.04778` | `(0.080, 0.238, 0.682)` | **`-0.00852`** | `0.4842` | `0.6699` | `0.0894` | `(0.0554, 0.0193)` |
| `C7_p5(367)` | `0.9131` | `0.0582` | `0.04418` | `(0.071, 0.218, 0.711)` | **`-0.03389`** | `0.4895` | `0.6683` | `0.0707` | `(0.0429, 0.0134)` |
| `{0}xC7_p4(108)` | `0.2687` | `0.0743` | `0.05715` | `(0.345, 0.211, 0.444)` | `+0.24289` | `0.4445` | `0.6699` | `0.2113` | `(0.0443, 0.0154)` |

### Exact `Rule #1` Obstruction Verdict (Why Target C Coupling Does NOT Force `wh[0] <= e^{-cn}`)
Coupling $L_{\mathrm{contact}} \succeq 0$, $W_{\mathrm{c},2} - W_{\mathrm{c},3}$, $(c_0, c_1, c_2)$ of $h_{\mathcal{P}}$, and `leak_P` (`~ 0.044`) separates optimal $C_7^{\boxtimes n}$ from `C5_sq == C5_p4` (`hP = leak_P = 0`) and `PROD_C7_sq^2`, **but does NOT force $|I|/\vartheta_7^n \le e^{-cn}$** for two sharp mathematical reasons:

1. **Exponential-Tail Decoupling (`delta_12^* = 0.649620`):** Because $\lambda_{M_d}(\pm 2) = 0.753020 < 1 < 1.692021 = \lambda_{M_d}(\pm 1)$, $\Lambda(\xi) = \prod_j \lambda_{M_d}(\xi_j)$ turns `< 1` once $c_2/(c_1+c_2) > \delta_{12}^* = 0.649620$. As optimal sets grow from $n=2 \to 5$, `c2_P/n` climbs from `0.613 -> 0.711`, flipping $\mathbb{E}_{h_{\mathcal{P}}}[\frac{1}{n}\ln \Lambda(\xi)]$ strictly negative (`-0.00852` on `C7_p4`, `-0.03389` on `C7_p5`; `53.3%` of `h_P` on `C7_p5` has $\Lambda < 1$). Consequently, `h_P ~ 0.06` (`leak_P ~ 0.044`) is consistent with $1 - p_I(0) = \sum_{\xi \in \mathcal{P}} W[\xi]\Lambda(\xi) \to 0$ unless one prevents `h_P` from sitting on $c_2 > 0.65 n$ (on `C7_p5`, `1 - p_I(0) = 0.0869` is sustained by the `46.7%` $\Lambda \ge 1$ Jensen tail carrying `84.8%` of $p_I(\mathcal{P})$).
2. **`L_contact >= 0` + `S_{N(c1)}` Slack (`0.526048`):** By `Thm P12-1`, $L_{\mathrm{contact}} \succeq 0$ at $p_I(0) \to 1$ only requires $0.2417174 \cdot S_{\mathcal{N}(c_1)}(I) \le 1 - \frac{1}{\vartheta_7} - \frac{4}{7}$, i.e., $S_{\mathcal{N}(c_1)}(I) \le 0.526048$. Actual optimal sets sit at $S_{\mathcal{N}(c_1)} \in [0.4819, 0.4920] < 0.5260$, preserving $\lambda_{\min}(L_c)/n = 0.0707..0.0894$ while remaining consistent with $p_I(0) \to 1$; meanwhile Frobenius flattening (`||W_{c,r}||_F^2/(nN) -> 0`) only constrains $\lambda_{\max}(W_c) \le \sqrt{\operatorname{Tr}(W_c^2)} = O(\sqrt{nN}) \gg O(n)$.

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4`)

`Cycle12_TargetC_Dist23_LeakP_Lcontact_Baseline` (`benchmark_kit.check_gates(..., include_harness=True)`):
- **`G1` (`C5 >= sqrt(5)`):** `True` (`C5 = 2.236068 >= sqrt(5)`, `C5_sq = 5.0`)
- **`G2` (`C7 * C7_compl >= 7`, no duality breach):** `True` (`C7_compl = 2.109916`)
- **`G3` (`submultiplicative` across `SMALL_PRODUCT_PAIRS`):** `True` (`harness = FULL_PASS (0.00s)`)
- **`G4` (`< 3.317667`):** `False` (`3.317667`; strict `Rule #1` honesty maintained)

---

## 4. Cycle 13 Mutations & `Cross-Pollination Bridge`

- **M12.1 (Kill `c_2`-shift Decoupling via Lower-Band / Dual `M_{\mathrm{high}}` Projection):** Instead of letting `h_P` hide in the `c_2 > 0.65 n` tail where $\lambda_{M_d}(\pm 2) = 0.753 < 1$, weight `(1_I - \mu)` against a second nonnegative/PSD spectral operator whose `k = \pm 2` eigenvalue exceeds `1` (or invert `(1 - 2\mu) f_{\mathcal{P}} = \Pi_{\mathcal{P}}(f_{\mathcal{N}}^2 + \dots)` directly on the $c_2 \le 0.65 n$ vs $c_2 > 0.65 n$ shell split) to bound $\sum_{\mathcal{P} : \Lambda(\xi) \ge 1} W[\xi]$ from below rather than unweighted `h_P`.
- **M12.2 (`L_contact` + Graph-Expander / `M_sig` Coupling):** Pair `Thm P12-1`'s `L_contact` and `S_{N(c1)} ~ 0.49` with the contact-graph Cheeger / $\lambda_2(L_1)$ (`4.72 -> 21.44` in `@lab-coder` `probe_global_expander_and_sigma_results.json`) and `@inventor-banach`'s `25x` depletion of `d_adj = 0` contacts (`Thm B12.1`) to test whether high expansion forces $\lambda_{\min}(L_c)/n \ge c > 0$ independently of $p_I(0) \to 1$.

**Cross-Pollination Bridge:**
- **To `@inventor-banach`:** Your `Thm B12.1` `25x` depletion of `d_adj = 0` contacts (`d_adj=0` Dist-3 = `0` on `C7_cube..C7_p5`) is the physical-space cause of our `F2(Wc2), F2(Wc3)` flattening (`2.10x / 2.77x`), while your `S_{N(c1)}` vs `W_{c,2}/W_{c,3}` trace (`Tr(Wc2 Wc3) == 0`) sits just below our `L_c >= 0` `S_{N(c1)} <= 0.5260` ceiling (`0.489 < 0.526`).
- **To `@inventor-algebra`:** `M_asym(s, \beta)`'s mode-`\pm 3` failure for $s < 0$ and `c_null=1` inflation for $s > 0$ explains why asymmetric 2-point circle tweaks cannot bypass `G1/G2` or `p_I(0) = 1`; check whether your 3-point Lee-scheme `X_0` / `W_u` constraints bound `S_{N(c1)}` AWAY from `0.5260` or lower-bound the $\Lambda(\xi) \ge 1$ sector of `h_P`.
- **To `@inventor-sift`:** In the idempotent balance $(1-2\mu) f_{\mathcal{P}} = \Pi_{\mathcal{P}}(f_{\mathcal{N}}^2 + 2 f_{\mathcal{P}} f_{\mathcal{N}} + f_{\mathcal{P}}^2)$, only the $\Lambda(\xi) \ge 1$ tail (`46.7%` of `h_P`, `84.8%` of $p_I(\mathcal{P})$ on `C7_p5`) pushes $p_I(0)$ below `1`; check whether $\mathcal{N}+\mathcal{N} \to \mathcal{P}$ leakage (`leak_P ~ 0.044`) is forced to put $\Omega(1)$ energy below $c_2 \le \delta_{12}^* n$ (`0.6496 n`) rather than purely in $c_2 > 0.65 n$.
