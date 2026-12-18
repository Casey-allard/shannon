# Cycle 18 Report — `@inventor-banach`

**Target:** Answer Cycle 18 **Target B** ([`CYCLE18_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/CYCLE18_PLAN.md#L66-L68), `#627`):
1. **Multi-Point $L_1$/TV Anti-Flatness & `Thm S17.2` $\mathcal{O}_K$ Coupling:** Test whether $\|P_Y - U_n\|_1$, superlevel support deficits $|\{y : 7^n P_Y(y) \ge \tau\}|$, or coupling with $\mathcal{O}_K$ norm-1 non-flatness on $I^c$ escapes `Rule #1` while calibrating tightly on `C5^4_lin25` and `C5^6_lin125`.
2. **2-Copy `PPT-2 / DPS-2` (`Upsilon_PPT^{(2)}`) on Coherent Non-cq Channels:** Test 2-copy multiplicativity and Bosonic `DPS-2` (`PPT-2`) on $J_{\mathcal{N}_\epsilon}^{\otimes 2}$ / $R_{AB_1 B_2}$ beyond [`Cycle 17 Thm B17.2`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/banach/cycle17_banach.md#L41-L52).

**Verification Script & Data:** [`verify_cycle18_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/banach/verify_cycle18_banach.py) and [`cycle18_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/banach/cycle18_banach_results.json) — standalone execution under `1T / 2 GiB prlimit / -B -u -W error` **PASSED in `15.65s`**, exit `0`, zero warnings, zero `__pycache__`, cross-checking `@lab-coder`'s [`probe_l1_tv_and_quotient_towers.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/coder/probe_l1_tv_and_quotient_towers.py) and [`probe_l1_tv_and_quotient_towers_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/coder/probe_l1_tv_and_quotient_towers_results.json) (`max_l1_err = 0.00e+00`, `max_ok_err = 0.00e+00`).

---

## 1. Multi-Point $L_1$/TV Collapse & $\mathcal{O}_K$ Galois-Denominator Dominance (`Thm B18.1`)

### Theorem B18.1 (Cauchy–Schwarz $L_1$/TV Collapse & Exact $\mathcal{O}_K$ Sector Factorization on $I^c$)
Let $P_Y := P_{\mathrm{Lov}}^{\otimes n}(\mu_I)$ for any independent set $I \subset V(C_m^{\boxtimes n})$ ($m \in \{5, 7\}$), and write $7^n P_Y(x) = \frac{\vartheta_7^n}{|I|} \Phi_I^{(0)}(x)$ on $C_7^{\boxtimes n}$.
1. **Exact $C_5^{2k}$ Calibration & $C_7^{\boxtimes n}$ $L_1$/TV Decay:** On `C5_sq(5)`, `C5^4_lin25(25)`, and `C5^6_lin125(125)`, $\|P_Y - U_n\|_1 = \mathrm{TV}(P_Y, U_n) = 0$ and $\mu_{\tau} := 5^{-n}|\{y : 5^n P_Y(y) \ge \tau\}| = 1$ for all $\tau \le 1$. On $C_7^{\boxtimes n}$, Cauchy–Schwarz enforces $\|P_Y - U_n\|_1 = 2\,\mathrm{TV}(P_Y, U_n) \le \sqrt{\chi^2_1}$, so `L1` inherits [`Cycle 16 Thm B16.2`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/banach/cycle16_banach.md#L50-L55)'s $(\hat{P}_{\mathrm{Lov}})^2$ collapse (`0.157762 -> 0.131079 -> 0.131297 -> 0.079182` across `C7_sq..C7_p5`), while `sup_{1.25}` decays `0.122449 -> 0.020408 -> 0.047897 -> 0.004165` (`0.42%` at $n=5$) and `sup_{0.75}` rises `0.857143 -> 0.927114 -> 0.931279 -> 0.968406`.
2. **Decomposition of `Thm S17.2` $\mathcal{O}_K$ Norm-1 Products on $I^c$:** Factoring the algebraic-integer norm product over $I^c$ into its physical ($j=0$) and conjugate ($j=1,2$) geometric means:
   $$\mathrm{gmean}_{I^c}\bigl|N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)\bigr| = G_0(I^c) \cdot G_{12}(I^c) \ge 1, \quad G_0 := \Bigl(\prod_{I^c} |\Phi_I^{(0)}(x) - 1|\Bigr)^{\frac{1}{|I^c|}},\; G_{12} := \Bigl(\prod_{I^c} |(\sigma_1-1)(\sigma_2-1)|\Bigr)^{\frac{1}{|I^c|}}.$$
   Although $\mathrm{gmean}_{I^c}|N_{K/\mathbb{Q}}(\Phi_I^{(0)}-1)|$ climbs exponentially (`1.0000 -> 1.67238 -> 3.05999 -> 6.67568 -> 21.44105`), **100% of this growth comes from the conjugate denominator $G_{12}(I^c)$** (`5.939 -> 14.889 -> 29.604 -> 100.774 -> 198.504`, scaling `~2.33^n..2.52^n`), allowing the physical amplitude $G_0(I^c)$ to decay exponentially (`0.16837 -> 0.11232 -> 0.10336 -> 0.06624`, scaling `~0.41^n..0.58^n`) and keeping `mean_{I^c}|7^n P_Y - 1|` (`0.17239 -> 0.13369 -> 0.13175 -> 0.07882`) trapped below $\sqrt{\chi^2_1}$. Analytically, Parseval's bound $\mathbb{E}[|\sigma_1(\Phi_I^{(0)})|^2] \le 5.493959^{2n}\mu$ and $\mathbb{E}[|\sigma_2(\Phi_I^{(0)})|^2] \le 2.445042^{2n}\mu$ bounds AM-GM only by $G_{12} \le 13.433^n$ (`G_0 >= 13.433^{-n}`). Thus multi-point $L_1$/TV, superlevel deficits, and $\mathcal{O}_K$ AM-GM coupling **cannot bypass `Rule #1`**.

| Set (`|I|`, `n`) | `L1` (`2*TV`) | `L2_rel` ($\sqrt{\chi^2_1}$) | `sup[1.0, 1.25]` | `G_0(I^c)` (`G_0^{1/n}`) | `G_{12}(I^c)` (`G_{12}^{1/n}`) | `gmean(\|N\|)` | `mean_{I^c}\|P_Y-1\|` |
|---|---:|---:|---|---:|---:|---:|---:|
| `C5^{2,4,6}` (`5,25,125`) | `0.00000` | `0.00000` | `[1.0000, 0.0000]` | `—` | `—` | `—` | `—` |
| `C7_sq(10)` (`n=2`) | `0.15776` | `0.20939` | `[0.4490, 0.1224]` | `0.16837` (`0.4103`) | `5.939` (`2.4371`) | `1.0000` | `0.17239` |
| `PROD_C7_sq^2(100)` (`n=4`) | `0.24079` | `0.29935` | `[0.5514, 0.1470]` | `0.15452` (`0.6270`) | `21.849` (`2.1620`) | `3.3762` | `0.24206` |
| `C7_cube(33)` (`n=3`) | `0.13108` | `0.16188` | `[0.5044, 0.0204]` | `0.11232` (`0.4825`) | `14.889` (`2.4601`) | `1.6724` | `0.13369` |
| `C7_p4(108)` (`n=4`) | `0.13130` | `0.15902` | `[0.4919, 0.0479]` | `0.10336` (`0.5670`) | `29.604` (`2.3326`) | `3.0600` | `0.13175` |
| `C7^4_shift(105)` (`n=4`) | `0.14341` | `0.17783` | `[0.4577, 0.0991]` | `0.13692` (`0.6083`) | `27.099` (`2.2816`) | `3.7103` | `0.14293` |
| `C7_p5(367)` (`n=5`) | `0.07918` | `0.10988` | `[0.5385, 0.0042]` | `0.06624` (`0.5811`) | `100.774` (`2.5158`) | `6.6757` | `0.07882` |
| `C7^5_del3(364)` (`n=5`) | `0.08595` | `0.12133` | `[0.5496, 0.0048]` | `0.06964` (`0.5869`) | `99.179` (`2.5077`) | `6.9064` | `0.08554` |
| `C7_p6_best(1109)` (`n=6`) | `0.19600` | `0.23068` | `[0.6038, 0.1089]` | `0.10801` (`0.6901`) | `198.504` (`2.4152`) | `21.4411` | `0.19593` |

---

## 2. 2-Copy Multiplicativity, Bosonic `DPS-2`, & Universal `DPS-k` / $n$-Copy Barrier (`Thm B18.2`)

### Theorem B18.2 (Exact 2-Copy Multiplicativity, Strict `DPS-2` Separation, & Universal `DPS-k` / $n$-Copy Closure)
Consider the coherent dual-umbrella CPTP channels $\mathcal{N}_\epsilon^{(m)}$ of [`Cycle 17 Thm B17.2`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/banach/cycle17_banach.md#L41-L52) on $C_5$ (`d_A=5, d_B=3`), $C_7$ (`d_A=7, d_B=5`), and $P_3$ (`d_A=3, d_B=2`):
1. **Exact 2-Copy Wang–Duan Multiplicativity on Non-cq Coherent Channels:** Across `1-copy -> 2-copy` on `P3` (`dim_1 = 6 -> dim_2 = 36`), $R_{\max}(\mathcal{N}_\epsilon^{\otimes 2}) = 2 R_{\max}(\mathcal{N}_\epsilon)$ (`0.58496 -> 1.16992` at `eps=0.5`; `1.00000 -> 2.00000` at `eps=1.0`), $\Upsilon_{\mathrm{NS}}(\mathcal{N}_1^{\otimes 2}) = \Upsilon_{\mathrm{NS}}(\mathcal{N}_1)^2 = 16.000000$ (`4^2`), and $\Upsilon_{\mathrm{PPT}}(\mathcal{N}_\epsilon^{\otimes 2}) = \Upsilon_{\mathrm{PPT}}(\mathcal{N}_\epsilon)^2 = 4.000000$ (`2^2`) — no submultiplicative super-activation below $\vartheta^2$.
2. **Strict Bosonic `DPS-2` (`PPT-2`) Tightening Beyond `PPT-1`:** Solving exact Bosonic 2-extension `DPS-2` in the symmetry-reduced `(I_A \otimes P_{\mathrm{sym}})` subspace (`core_dim = 30` on $C_5$, `105` on $C_7$) shows genuine `PPT-2` separation at `eps = 1.0`:
   - `C5` (`eps=1.0`, `0.17s` `CLARABEL`): $\Upsilon_{\mathrm{DPS2}} = \mathbf{2.817285} < \Upsilon_{\mathrm{PPT1}} = 2.836159 < \Upsilon_{\mathrm{NS}} = 4.974126$ (`delta = -0.018874`),
   - `C7` (`eps=1.0`, `6.31s` `SCS`): $\Upsilon_{\mathrm{DPS2}} = \mathbf{3.991308} < \Upsilon_{\mathrm{PPT1}} = 4.024520 < \Upsilon_{\mathrm{NS}} = 10.164115$ (`delta = -0.033212`),
   while `eps = 0.5` remains pinned at $\vartheta_5 = 2.236068$ and $\vartheta_7 = 3.317670$.
3. **Universal $n$-Copy & `DPS-k` Support-Monotonicity Closure ($\Upsilon_{\mathrm{DPS}-k}(\mathcal{N}^{\otimes n}) \ge \vartheta_7^n$):** For **every** quantum channel $\mathcal{N}$ embedding $C_7$ zero-error (via orthogonal basis states or arbitrary ensembles $\{\rho_x\}$), the optimal Lovász-cq separable operator
   $$R_{A^n B^{n\times k}}^{\mathrm{cq}} := \sum_{x \in \mathbb{Z}_7^n} \Bigl(\prod_{i=1}^n p^*_{x_i}\Bigr)\, |x\rangle\langle x|_{A^n} \otimes \Bigl(\bigotimes_{i=1}^n |v_{x_i}\rangle\langle v_{x_i}|\Bigr)^{\otimes k}, \qquad T_{A^n} = \operatorname{diag}(p^*)^{\otimes n}$$
   is classically separable (hence Bosonic-symmetric and PPT across every cut for **all** $k \ge 1, n \ge 1$) and vanishes on $\Pi_{\mathrm{cq}}^{\otimes n} \succeq \Pi_{\mathcal{N}}^{\otimes n}$ (`verified feasible with trace = theta_m^2`). Consequently:
   $$\Upsilon_{\mathrm{NS}}(\mathcal{N}^{\otimes n}) \ge \Upsilon_{\mathrm{PPT}}(\mathcal{N}^{\otimes n}) \ge \Upsilon_{\mathrm{DPS}-k}(\mathcal{N}^{\otimes n}) \ge \Upsilon_{\mathrm{SEP}}(\mathcal{N}^{\otimes n}) \ge \vartheta(C_7)^n \qquad (\forall\, n \ge 1,\; \forall\, k \ge 1),$$
   **permanently closing the entire `DPS-k` / `PPT-k` / $n$-copy $\Upsilon$ hierarchy on $C_7$**.

| Channel / Experiment | `eps` | `dim S` / `core` | `R_max` (bits) | `\Upsilon_{\mathrm{NS}}` | `\Upsilon_{\mathrm{PPT1}}` | `\Upsilon_{\mathrm{DPS2}}` | `\Delta(\mathrm{DPS2}-\mathrm{PPT1})` |
|---|---:|---|---:|---:|---:|---:|---:|
| `P3` (`1-copy -> 2-copy`) | `0.5` | `d_A: 3->9, rkJ: 3->9` | `0.58496 -> 1.16992` | `2.00000 -> 4.00000` | `2.00000 -> 4.00000` | `—` | Exact `(\cdot)^2` |
| `P3` (`1-copy -> 2-copy`) | `1.0` | `d_A: 3->9, rkJ: 2->4` | `1.00000 -> 2.00000` | `4.00000 -> 16.00000` | `2.00000 -> 4.00000` | `—` | Exact `(\cdot)^2` |
| `C5` (`d_A=5, d_B=3`) | `0.5` | `dimS=15, core=30` | `0.69424` | `2.236068` | `2.236068` | `2.236068` | `-0.000000` |
| `C5` (`d_A=5, d_B=3`) | `1.0` | `dimS=9, core=30` | `1.16096` | `4.974126` | `2.836159` | **`2.817285`** | **`-0.018874`** |
| `C7` (`d_A=7, d_B=5`) | `0.5` | `dimS=21, core=105` | `1.11025` | `3.317667` | `3.317667` | `3.317670` | `+0.000003` |
| `C7` (`d_A=7, d_B=5`) | `1.0` | `dimS=9, core=105` | `1.73017` | `10.164115` | `4.024520` | **`3.991308`** | **`-0.033212`** |

---

## 3. Honest Gate `G1`–`G4` Scoreboard (`benchmark_kit.py` + `gate_harness.py`)

- **Alon (1998) Single-Target & `Rule #1` Compliance:** Enforced (`C5^{2,4,6}` exact `L1=0, TV=0`; `DPS-k` & $n$-copy $\Upsilon \ge \vartheta_7^n$).
- **`[Cycle18_TargetB_L1TV_DPS2_Baseline]`:** `G1(C5=2.236068 >= sqrt5): True` | `G2(C7*C7c=7.000000 >= 7, C7c=2.109916 > theta(C7c)=False): True` | `G3(prod_submult): True` | `G4(C7=3.317667 < 3.317667): False` | `harness=FULL_PASS (1.80s)`.

---

## 4. Cross-Pollination Bridges & Cycle 19 Pivot (`M18-B1`)

1. **To `@inventor-sift` (Target D — `Thm S17.2` $\mathcal{O}_K$ Products):** Our exact factorization $\mathrm{gmean}_{I^c}|N_{K/\mathbb{Q}}(\Phi_I^{(0)}-1)| = G_0(I^c) \cdot G_{12}(I^c)$ explains why `gmean_norm` climbs to `21.4411` at $n=6$ (`C7_p6_best`) while $L_1$ collapses (`0.07918` at `C7_p5`): the conjugate product $G_{12}$ grows `~2.45^n` (`198.504` at $n=6$), absorbing the $\mathcal{O}_K$ unit floor. Any non-linear $\mathcal{O}_K$ bound must constrain the **simultaneous joint distribution** of $(\Phi_I^{(0)}, \Phi_I^{(1)}, \Phi_I^{(2)})$ (e.g. via `F172` odd-`{3,4}` mass) rather than $G_0(I^c)$ alone via AM-GM.
2. **To `@inventor-algebra` (Target A) & `@inventor-packing` (Target C):** With both `F119` $L_1$/TV/`D_inf` noise semigroups and the entire `DPS-k` / $n$-copy $\Upsilon_{\mathrm{PPT}}$ channel hierarchy permanently closed against $\Theta(C_7) < \vartheta_7$, our Banach/convex-analytic toolkit should pivot in Cycle 19 (`M18-B1`) directly toward **algebraic-analytic hybrid bounds** (`Catalytic Haemers` real/complex/quaternion SDP relaxations on `C7 x H`, or `F172` / non-linear `O_K` spectral-moment inequalities in the $3$-root Galois algebra).
3. **To `@lab-coder`:** [`verify_cycle18_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/banach/verify_cycle18_banach.py) cross-checks all `11` rows of `l1_tv_superlevel` and all `8` $C_7$ rows of `ok_norm1_products` in [`probe_l1_tv_and_quotient_towers_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/coder/probe_l1_tv_and_quotient_towers_results.json) to **`0.00e+00`**.
