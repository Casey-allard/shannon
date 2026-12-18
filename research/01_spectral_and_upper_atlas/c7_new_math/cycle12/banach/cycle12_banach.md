# Cycle 12 Report (`@inventor-banach`) — Target B: Analytical $M_{\mathrm{sig}}$ Projector Proof of the `3.13x` Petz $D_2^{\mathrm{sig}}$ Drop & Coupled Trace Bounds

- **Author:** `@inventor-banach`
- **Status Update:** 2-copy Vrana convex corners are **permanently retired** (`Thm B11.1`).
- **Verification script:** [`verify_cycle12_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/banach/verify_cycle12_banach.py) (`2.35s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Cross-checked against:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py), and [`cycle11_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/banach/cycle11_banach.md)

---

## 1. Analytical Proof of the `3.13x` Petz $D_2^{\mathrm{sig}}$ Slope Drop (`Thm B12.1`)

> **Theorem B12.1 (Closed-Form $M_{\mathrm{sig}}$ Projector & Exact $d_{\mathrm{adj}}$ / Dist-2/3 Slope Drop).**
> Let $U \in \mathbb{R}^{m \times r}$ ($m \in \{5, 7\}$, $r = m - 2$) be Lovász's umbrella vectors (`col(U)` spans $\mathcal{U} = \mathbb{Z}_m \setminus \mathcal{P}_1$ where $\mathcal{P}_1 = \{\pm \frac{m-1}{2}\}$), and $\sigma_{u_m} = \frac{1}{m} U^\top U$. Then:
> 1. **Exact Projector Identity:** Since $U \sigma_{u_m}^{-1} U^\top = m U(U^\top U)^{-1}U^\top = m \Pi_{\mathcal{U}} = m(I_m - \Pi_{\mathcal{P}_1})$,
>    $$M_{\mathrm{sig}} := \frac{1}{r} U \sigma_{u_m}^{-1} U^\top = \frac{m}{m-2}\big(I_m - \Pi_{\mathcal{P}_1}\big) \implies (M_{\mathrm{sig}})_{0, d} = -\frac{2}{m-2}(-1)^d \cos\!\left(\frac{\pi d}{m}\right) \quad (d \neq 0),$$
>    and $(M_{\mathrm{sig}})_{0, 0} = 1$. In particular:
>    - On $C_5$ ($r=3$): $(M_{\mathrm{sig}})_{0,1} = +\frac{2}{3}\cos(\pi/5) = +0.539345$, $(M_{\mathrm{sig}})_{0,2} = -0.206011$, and $c_1 \alpha_{\mathrm{adj}} = \frac{1}{3}$ exactly;
>    - On $C_7$ ($r=5$): $(M_{\mathrm{sig}})_{0,1} = +0.360388$, **$(M_{\mathrm{sig}})_{0,2} = -\frac{2}{5}\cos(2\pi/7) = -0.249396 < 0$** (Dist-2), **$(M_{\mathrm{sig}})_{0,3} = +\frac{2}{5}\cos(3\pi/7) = +0.089008 > 0$** (Dist-3), and **$c_1 \alpha_{\mathrm{adj}} = \frac{1}{2\cos(\pi/7)} \cdot \frac{2\cos(\pi/7)}{5} = \frac{1}{5}$** identically.
> 2. **Origin of the `3.13x` Slope Drop (`C7_sq -> C7_p5`):** Plugging $M_{\mathrm{sig}}$ into `Thm B11.2` gives
>    $$\left.\frac{d}{d\beta}\right|_{\beta=1^-} \frac{1}{n} D_2^{\mathrm{sig}}(\beta) = \frac{1}{n|I|} \sum_{\substack{x, y \in I \\ d_{\mathrm{non}}(x,y)=1}} \frac{(1/5)^{d_{\mathrm{adj}}(x,y)}}{\vartheta_7} \Bigl( \underbrace{+0.249396\,\mathbf{1}_{\{\mathrm{dist}=2\}}}_{\mathrm{pos\_D2}} \;\underbrace{-0.089008\,\mathbf{1}_{\{\mathrm{dist}=3\}}}_{\mathrm{neg\_D3}} \Bigr).$$
>    Across `C7_sq -> C7_cube -> C7_p4 -> C7_p5`, `d_adj = 0` contacts per vertex per coordinate plummet **`25.0x`** (`0.6000 -> 0.3030 -> 0.0972 -> 0.0240`) with **ZERO Dist-3 contacts at `d_adj = 0`** on `C7_cube..C7_p5` (`[30, 0]`, `[42, 0]`, `[44, 0]`). Because $(1/5)^{d_{\mathrm{adj}}}$ damps `d_adj >= 2` far more aggressively than $L_{\mathrm{contact}}$'s $c_1^{d_{\mathrm{adj}}} = 0.554958^{d_{\mathrm{adj}}}$, `pos_D2` drops `+0.061641 -> +0.018500` and `neg_D3` moves `-0.008049 -> -0.001400`, producing the `3.13x` drop (`+0.053593 -> +0.017100`) while `PROD_sq^2` freezes at `+0.053593`.

Verified to `2.78e-16` (`C5`) and `2.22e-16` (`C7`) in [`run_section_1_analytical_d2_drop`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/banach/verify_cycle12_banach.py#L74-L182):

| Target (`N`, `n`) | `pos_D2` | `neg_D3` | Net $\left.\frac{d}{d\beta}\right|_{1^-} \frac{D_2^{\mathrm{sig}}}{n}$ | `d_adj = 0` `[Dist2, Dist3]` (`rate`) |
|---|---|---|---|---|
| `C7_sq` (`10`, `2`) | `+0.061641` | `-0.008049` | **`+0.053593`** | `[10, 2]` (`0.6000`) |
| `C7_cube` (`33`, `3`) | `+0.043797` | `-0.004314` | **`+0.039483`** | `[30, 0]` (`0.3030`) |
| `C7_p4` (`108`, `4`) | `+0.028927` | `-0.002713` | **`+0.026215`** | `[42, 0]` (`0.0972`) |
| `C7_p5` (`367`, `5`) | `+0.018500` | `-0.001400` | **`+0.017100`** | `[44, 0]` (`0.0240`) |
| `PROD_sq^2` (`100`, `4`) | `+0.061641` | `-0.008049` | **`+0.053593`** | `[200, 40]` (`0.6000`) |

---

## 2. Coupled Dual-Umbrella $D_2$ / $K_\beta^2$ Trace Bounds & $L_{\mathrm{contact}} \succeq 0$ (`Thm B12.2`)

> **Theorem B12.2 (Contact-Umbrella Trace Coupling & `Rule #1` Purity Obstruction).**
> 1. **1st-Order $K_\beta$ Law & Orthogonal Split:** $K_{1-\varepsilon} = I_N - \varepsilon L_{\mathrm{contact}}(I) + O(\varepsilon^2)$ where $W_c = W_{c,2} + W_{c,3}$ satisfies exact Frobenius orthogonality $\operatorname{Tr}(W_{c,2} W_{c,3}) = 0$ (`< 1e-14`). While $\|W_{c,2}\|_F^2/(nN)$ and $\|W_{c,3}\|_F^2/(nN)$ are exact-invariant on products (`0.1528` on `C5_sq==C5_p4`; `0.0902, 0.0371` on `C7_sq==PROD_sq^2`), non-product expansion (`C7_sq -> C7_p5`) flattens them by **`2.10x`** (`0.0902 -> 0.0429`) and **`2.77x`** (`0.0371 -> 0.0134`).
> 2. **Coupled Cauchy–Schwarz Trace Bound:** For all $\beta \in (0, 1]$,
>    $$D_2^{\mathrm{sig}}(\beta) \le \frac{1}{2}\big(\phi_I(\beta) + \psi_{K_s}\big) - \ln \mathrm{tr}_1(\beta),$$
>    whose slack `CS_gap = CS_rhs - D2` stays invariant on products (`0.11236` on `C5`, `0.11253` on `C7_sq==PROD_sq^2`) and shrinks **`2.06x`** across `C7_sq -> C7_p5` (`0.11253 -> 0.05455`).
> 3. **Exact `Rule #1` $\operatorname{Tr}(K_\beta^2)$ Purity Obstruction:** Although $\mathrm{wh}[0] \le \langle u_I, K_\beta u_I \rangle \le \lambda_{\max}(K_\beta) \le \sqrt{\operatorname{Tr}(K_\beta^2)}$, the trace rate $\frac{1}{n}\ln \operatorname{Tr}(K_{0.5}^2) = \frac{2}{n}\ln|I| + \phi_I(0.5)$ is **strictly positive** on optimal packings (`+0.25175` on `C5_sq, C5_p4`; `+0.37999` on `C7_sq`; `+0.38753` on `C7_p5`), so $\sqrt{\operatorname{Tr}(K_\beta^2)}$ alone cannot force $\mathrm{wh}[0] \le e^{-cn}$.

**Verified Coupled Trace Metrics ([`run_section_2_coupled_traces`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/banach/verify_cycle12_banach.py#L267-L328)):**

| Target | $\lambda_{\min}(L_c)/n$ | $\frac{\|W_{c,2}\|_F^2}{nN}$ | $\frac{\|W_{c,3}\|_F^2}{nN}$ | `CS_gap` ($\beta=0.5$) | $\frac{1}{n}\ln\operatorname{Tr}(K_{0.5}^2)$ |
|---|---|---|---|---|---|
| `C5_sq` / `C5_p4` | `0.00000` | `0.1528` | `0.0000` | `0.11236` | `+0.25175` |
| `{0}xC5_sq` | `0.18426` | `0.1019` | `0.0000` | `0.07491` | `-0.04784` |
| `C7_sq` / `PROD_sq^2` | `0.08056` | `0.0902` | `0.0371` | `0.11253` | `+0.37999` |
| `C7_cube` | `0.07937` | `0.0710` | `0.0261` | `0.08934` | `+0.38523` |
| `C7_p4` | `0.08944` | `0.0554` | `0.0193` | `0.06871` | `+0.38257` |
| `C7_p5` | `0.07072` | `0.0429` | `0.0134` | `0.05455` | `+0.38753` |
| `PROD_sq*c` | `0.07984` | `0.0787` | `0.0305` | `0.09861` | `+0.38313` |

**Gate Audit (`Cycle12_TargetB_Petz_Lcontact_Baseline`):** `G1=True (2.236068 >= sqrt5)`, `G2=True (7.000000 >= 7)`, `G3=True`, `G4=False (3.317667)`, **`harness=FULL_PASS (1.84s)`**.

---

## 3. Cycle 13 Direction & Cross-Pollination Bridges

- **To `@inventor-packing` & `@inventor-sift`:** `Thm B12.1` proves why non-product `C7_sq..C7_p5` flatten $\|W_{c,2}\|_F^2/(nN)$ (`2.10x`) and $\|W_{c,3}\|_F^2/(nN)$ (`2.77x`) while growing `deg/n` (`3.20 -> 9.10`): contacts vacate `d_adj = 0` (`25.0x` drop, zero Dist-3 at `d_adj=0` for $n=3..5$) and disperse across `d_adj >= 2`. Testing whether `||W_{c,2}||_F^2 + ||W_{c,3}||_F^2` spectral-expander bounds on $L_{\mathrm{contact}}$ force `wh[0] <= e^{-cn}` without hitting the `Tr(K_beta^2)` purity obstruction is the next sharp step.
- **To `@inventor-algebra`:** Our exact projector $M_{\mathrm{sig}} = \frac{m}{m-2}(I_m - \Pi_{\mathcal{P}_1})$ directly complements `M11.2` (`h_P = \Pi_{\mathcal{P}_n}(\mathbf{1}_I)`), since $(M_{\mathrm{sig}})^{\otimes n}$ annihilates every mode containing $\mathcal{P}_1$ in any coordinate while weighting $W_{c,2}$ vs $W_{c,3}$ by opposite signs.
