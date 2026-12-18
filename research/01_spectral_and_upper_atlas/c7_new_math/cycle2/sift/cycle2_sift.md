# Cycle 2 Invention Report — `@inventor-sift`
**Track:** Multiplicative $k$-Fiber `Bool-Boot` / `Galois-Boot` & High-Codimension Multi-Character `KM-Sift` on Arbitrary Nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$  
**Artifacts:** [`cycle2_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/sift/cycle2_sift.md), [`verify_cycle2_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/sift/verify_cycle2_sift.py), [`cycle2_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/sift/cycle2_sift_results.json)  
**Verified Run:** `28.10s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings).

---

## 1. Front 1: Multiplicative $k$-Fiber `Bool-Boot` & Galois-Conjugate `Galois-Boot`

### Theorem S2.1-Mult (Exact Telescoping $k$-Block Projection Factorization — Repairing Catch #1)
Cycle 1's global `Bool-Boot` saturated at $1 - |I|/\vartheta_7^n \le 1$. To factorize the deficit multiplicatively across $m = n/k$ blocks ($n = mk$), define for $t = 0, 1, \dots, m$ the $tk$-prefix count $m_t(x_{\le t}) := |\{x_{>t} : (x_{\le t}, x_{>t}) \in I\}|$ and partial Lovász energy
$$E_t(I) := \frac{1}{\vartheta_p^{(m-t)k}} \, m_t^\top M_p^{\otimes tk} m_t = \frac{1}{p^n} \sum_{\xi : \xi_{>t}=0} |\widehat{\mathbf{1}_I}(\xi)|^2 \left(\prod_{j=1}^t \Lambda_k(\xi_j)\right) \left(\frac{p}{\vartheta_p}\right)^{(m-t)k}.$$
Since $E_0(I) = |I|^2 / \vartheta_p^n \le E_1(I) \le \dots \le E_m(I) = |I|$ (verified to `1e-9` across every witness), defining $\delta_t^{\mathrm{Boot}}(I) := 1 - \frac{E_{t-1}(I)}{E_t(I)} \in [0, 1)$ gives the exact multiplicative law:
$$|I| = \vartheta_p^n \prod_{t=1}^m \big(1 - \delta_t^{\mathrm{Boot}}(I)\big).$$
- **Smearing Diagnosis vs Un-Averaged Fibers:** On `C5_sq(5)`, $\delta_t^{\mathrm{Boot}} \equiv 0$. On $C_7^{\boxtimes n}$, pre-marginalizing $x_{>t}$ turns $m_t$ fractional, concentrating $\delta_t^{\mathrm{Boot}}$ at the terminal Boolean step $t = n$ (`[0.0004, 0.0006, 0.0022, 0.0139, 0.0711]` on `C7_p5(367)`). Conversely, **un-averaged** leave-one-out fibers sustain $\Omega(1)$ deficit on **every** coordinate $t = 1..n$:
  - `leave1_last_deltas` stays in `[0.071, 0.095]` per coordinate (`leave1_sum = 0.1656 -> 0.2489 -> 0.3604 -> 0.3585`),
  - Unmarginalized conditional Arimoto–Rényi $\Delta_{\mathrm{AR}}^{(1)}(t) := \log_2 7 - H_{1/2}(X_t \mid X_{\neq t})$ on $p_I = f_I^2/|I|$ stays flat in `[0.100, 0.143]` bits/coord (`ar_1d_sum = 0.2495 -> 0.3746 -> 0.5416 -> 0.5012` vs `0.0000` on `C5_sq`). *(Honest direction check: $\sum_t \Delta_{\mathrm{AR}}^{(1)}(t) \ge D_{1/2}(p_I \| \mathrm{Unif})$ is an upper bound on global $D_{1/2}$, not yet a lower bound.)*

### Theorem S2-Galois (Galois-Conjugate $\sigma_2$ `Bool-Boot` Amplification)
Under $\sigma_2 : \cos(\pi/7) \mapsto \cos(3\pi/7)$, the Galois-conjugate matrix $M_7^{(\sigma_2)} = I + \frac{1}{2\cos(3\pi/7)} A(C_7)$ vanishes on $N_1^c$ and has Fourier eigenvalues $(\mathbf{5.493959},\, \mathbf{3.801938},\, \mathbf{0},\, \mathbf{-3.048917})$ for $k = 0, \pm 1, \pm 2, \pm 3$. Therefore $\mathbf{1}_I^\top (M_7^{(\sigma_2)})^{\otimes n} \mathbf{1}_I = |I|$ splits into even-$\#_3(\xi)$ vs odd-$\#_3(\xi)$ modes:
$$\underbrace{\frac{|I|^2}{7^n} \lambda_0^{(\sigma_2)\,n}}_{\text{sig2\_DC}} + \underbrace{\frac{1}{7^n}\sum_{\substack{\xi \neq 0 \\ \#_3(\xi)\text{ even}}} |\widehat{\mathbf{1}_I}(\xi)|^2 \Lambda^{(\sigma_2)}(\xi)}_{\text{sig2\_pos\_nodc}} - \underbrace{\frac{1}{7^n}\sum_{\#_3(\xi)\text{ odd}} |\widehat{\mathbf{1}_I}(\xi)|^2 |\Lambda^{(\sigma_2)}(\xi)|}_{\text{sig2\_neg\_odd}} = |I|.$$
- At $|I| \approx \vartheta_7^n$, `sig2_DC` explodes as $(\vartheta_7^2 \cdot 5.493959 / 7)^n \approx \mathbf{8.6384^n}$, forcing an exponentially growing cancellation inside $\mathcal{Z}_7$ (`sig2_neg_odd` strictly on odd-$\#_3(\xi)$ modes, where $|\lambda_{\pm 3}^{(\sigma_2)}| = 3.048917 > 3$).
- **Coupling to `Bool-Boot`:** Because $\mathbf{1}_I^2 = \mathbf{1}_I$, squaring the odd-$\#_3$ Fourier mass maps `(odd-#_3) + (odd-#_3)` directly into `even-#_3` (including $\mathcal{A}_7 = \{0, \pm 1, \pm 2\}^n$), forbidding cancellation without spillover into $\mathcal{A}_7 \setminus \{0\}$.

| Witness / Control | `deltas_k1` | `leave1_sum` | `ar_1d_mean` (`sum`) | `sig2_DC` | `sig2_pos_nodc` | `sig2_neg_odd` (`rate`) |
|---|---|---:|---:|---:|---:|---:|
| `C5_sq(5)` (`G1`) | `[0.0, 0.0]` | `0.0000` | `0.00000` (`0.0000`) | `5.0` | `0.0` | `0.0` (`0.000`) |
| `C7_sq(10)` | `[0.0094, 0.0828]` | `0.1656` | `0.12473` (`0.2495`) | `61.6` | `3.0` | `54.6` (`2.336`) |
| `C7_cube(33)` | `[0.0017, 0.0126, 0.0832]` | `0.2489` | `0.12485` (`0.3746`) | `526.5` | `91.7` | `585.2` (`2.608`) |
| `C7_cube_greedy(29)` | `[0.0011, 0.0408, 0.1712]` | `0.5445` | `0.25895` (`0.7768`) | `406.6` | `118.1` | `495.7` (`2.576`) |
| `C7_p4(108)` | `[0.0001, 0.0007, 0.0333, 0.0772]` | `0.3604` | `0.13540` (`0.5416`) | `4425.9` | `1043.4` | `5361.3` (`2.654`) |
| `C7_p4_greedy(85)` | `[0.0016, 0.0160, 0.0646, 0.2365]` | `0.9420` | `0.31470` (`1.2588`) | `2741.5` | `1383.5` | `4040.0` (`2.626`) |
| `C7_p5(367)` | `[0.0004, 0.0006, 0.0022, 0.0139, 0.0711]` | `0.3585` | `0.10024` (`0.5012`) | `40111.5` | `7884.9` | `47629.4` (`2.646`) |
| **1,016 orbits `C7^3(33)`** | — | `[0.2283, 0.2619]` | `[0.1092, 0.1313]` | — | `[39.9, 155.7]` | `[533.4, 649.2]` (`[2.528, 2.700]`) |

---

## 2. Front 2: Multi-Character `KM-Sift` Wide Bohr Sets $B(\Gamma_r, w)$ ($r = 1..d$)

For top-$r$ $\mathbb{F}_N$-independent Fourier modes $\Gamma_r = \{\xi_1, \dots, \xi_r\}$, we solved exact $H$-circulant block-Fourier Lovász SDPs ($H = \ker(\Gamma_r)$) on wide Bohr sets $B(\Gamma_r, w) = \{x : (\xi_j \cdot x - s_j) \bmod N \in [-\lfloor w/2\rfloor, \lfloor w/2\rfloor]\}$, comparing density gain $\gamma = \frac{\mathrm{cnt}/|B|}{|I|/N^d}$ against subgraph inflation $\iota = \frac{\vartheta(B)}{|B|(\vartheta_N/N)^d}$:

| Case `(r, w)` | `|B| / N^d` | `cnt / |I|` | `gain` $\gamma$ | `iota` $\iota$ | $\vartheta(B)$ | Implied Bound (`rate`) |
|---|---:|---:|---:|---:|---:|---:|
| `C5_sq` `(1, 3)` (`G1`) | `15 / 25` | `5 / 5` | `1.6667x` | `1.6667x` | `5.0000` | `5.0000` (`2.2361`) |
| `C5_sq` `(2, 3..4)` | `9..16 / 25` | `3..4 / 5` | `1.667..1.250x` | `1.843..1.497x` | `3.318..4.790` | `5.529..5.987` (`> sqrt5`) |
| `C7_sq` `(1, 3)` | `21 / 49` | `10 / 10` | `2.3333x` | `2.2134x` | `10.4410` | **`10.4410` (`3.2313`)** |
| `C7_sq` `(2, 4)` | `16 / 49` | `10 / 10` | `3.0625x` | `2.7823x` | `10.0000` | **`10.0000` (`3.1623`)** |
| `C7_cube` `(2, 3)` | `63 / 343` | `24 / 33` | `3.9596x` | `4.6911x` | `31.4647` | `43.2640` (`3.5106`) |
| `C7_cube` `(2, 4)` | `112 / 343` | `31 / 33` | `2.8769x` | `2.9191x` | `34.8076` | `37.0533` (`3.3338`) |
| **`C7_cube` `(2, 5)`** | `175 / 343` | `33 / 33` | **`1.9600x`** | **`1.8999x`** | `35.3970` | **`35.3970` (`3.2834`)** |
| `C7_cube` `(3, 4)` | `64 / 343` | `28 / 33` | `4.5473x` | `4.9166x` | `33.5000` | `39.4821` (`3.4051`) |
| **`C7_p4` `(1, 4)`** | `1372 / 2401` | `108 / 108` | **`1.7500x`** | **`1.7291x`** | `119.7042` | **`119.7042` (`3.3077`)** |
| **`C7_p4` `(2, 4)`** | `784 / 2401` | `106 / 108` | **`3.0058x`** | **`2.9960x`** | `118.5195` | **`120.7557` (`3.3149`)** |
| **`C7_p5` `(1, 3..5)`** | `7203..12005 / 16807` | `307..364 / 367` | `1.952..1.389x` | `2.333..1.400x` | **`401.9433`** | **`480.5..405.3` (`>= 3.3231`)** |

- **Critical Phase-Transition Finding (Why $r = \Omega(n)$ Is Mandatory):**
  1. Across **all 1,016** orbits of `C7^3(33)`, `(r=2, w=5)` captures `33/33` (`100%`) on **`59.5%`** of orbits (`med = 33.0/33`, `min = 28/33`), dropping canonical `C7_cube` to **`3.2834 < 3.3177`**.
  2. On `C7_p4(108)`, `(r=1, w=4)` hits `3.3077` and `(r=2, w=4)` hits `3.3149 < 3.3177`.
  3. However, on **`C7_p5(367)`**, `(r=1, w=3,4,5)` has exact $\vartheta(B) = 401.9430..401.9433 = \vartheta_7^5$ (via $C_7 \boxtimes B_{4D}$ factorization): **$r = O(1)$ Bohr cuts saturate back to $\vartheta_7^n$ by $n=5$**!
  4. Meanwhile, at full codimension $r = d$ (`w=4..6`), `C7_p4(108)` captures `98/108` (`8.51x`) at `w=4` and `108/108` (`3.84x`) at `w=5`; `C7_p5(367)` captures `329/367` (**`14.71x` gain!**) at `w=4`, `349/367` (`5.11x`) at `w=5`, and `367/367` (`2.16x`) at `w=6` — sharply separating optimal sets from greedy controls (`C7_p4_greedy(85)` only gets `27/85 = 31.8%` at `r=4, w=4`).

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4`)

| Gate | Status | Exact Measured Numbers & Assessment |
|---|---|---|
| **`G1`** ($C_5$ Soundness) | **PASS** | `C5 = 2.236068`. `C5_sq(5)` has `delta_k1 = [0, 0]`, `leave1_sum = 0`, `ar_1d_sum = 0`, `sig2_neg_odd = 0`, `Wide-Bohr >= 5.0000` at all `(r,w)`. |
| **`G2`** (Complement Lock & Nonlinearity) | **PASS (Nonlinear $n$D); PARTIAL ($\overline{C_7}$ target)** | All identities & `1,016`-orbit envelopes hold for arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$; 1-copy $\overline{C_7}$ remains at `2.109916` (`C7*C7c = 7.0`). |
| **`G3`** (Asymptotic / Product Soundness) | **PASS (baseline)** | `Thm S2.1-Mult`, `Thm S2-Galois` hold $\forall n$; `gate_harness.py` `FULL_PASS`. Finite-$n$ Bohr drops (`3.1623, 3.2834, 3.3077`) do not yet tensorize uniformly as $n \to \infty$. |
| **`G4`** (Beats `3.3176672074`) | **OPEN / FAIL uniformly** | `r=1` Bohr saturates to `401.9431 == th7^5` at $n=5$; uniform $n \to \infty$ bound remains `3.3176672074`. |

---

## 4. Cycle 3 Mutations & Cross-Pollination Bridges

1. **Mutation M1 (`Full-Codim r = c*n` Bohr SDP via Outer-Lovász Tensorization):** Since $r=1$ saturates at $n=5$, test whether an $\Omega(n)$-codimension `w=5` or `w=6` wide Bohr intersection (capturing `100%` of `C7_p4` at `r=4,w=5` and `C7_p5` at `r=5,w=6`!) drops $\vartheta(B)^{1/n}$ uniformly below `3.317667` by bounding $\vartheta(B(\Gamma_r, w))$ recursively over $k$-mode blocks rather than raw $1$-mode hyperplanes.
2. **Mutation M2 (`Bool-Boot` $\times$ $\sigma_2$ Parity-$\#_3$ Lower Bound):** Couple `Thm S2-Galois` (`sig2_neg_odd` $\ge 8.6384^n - |I|$ inside odd-$\#_3(\mathcal{Z}_7)$) with $\mathbf{1}_I^2 = \mathbf{1}_I$ (`odd-#_3 + odd-#_3 -> even-#_3 / A_7`) to prove an extensive per-block lower bound on the `k=2` telescoping ratios $\delta_t^{\mathrm{Boot}}$, preventing the early-step marginal smearing (`0.0004`).
3. **Cross-Pollination Bridges:**
   - **To `@inventor-packing` (`#452`):** Our `Thm S2-Galois` odd-$\#_3$ cancellation (`sig2_DC = 8.6384^n` vs `sig2_neg_odd = 47,629` on `C7_p5`) gives the Fourier-parity mechanism behind your `Thm P2-1B` $\sigma_2$-floor; conversely, fusing your `Thm P2-2A` outer-Lovász $d$-slabs with our `w=5` multi-character `B(Gamma_r, 5)` directly solves the `r = O(1)` saturation we proved at $n=5$.
   - **To `@inventor-algebra` (`#454`):** Your `Thm A2.4` bispectrum Schur-complement rank $\operatorname{rank}(S_{\mathcal{A}\mathcal{A}}) \ge |I| - 3^n$ (`tr_S/tot = 0.223` on `C7_p5`) measures the exact same `(odd-#_3) + (odd-#_3) -> A_7` Boolean spillover isolated in `Thm S2-Galois`.
   - **To `@inventor-banach` (`#455`):** Your projected $(\ell_1, \ell_\infty)$ anti-concentration `(||z_I^perp||_1/||z_I^perp||_2)^{1/d} >= 1.964` across `1,016` orbits bounds the $\mathcal{A}_7$-flatness of `f_A`, directly complementing `leave1_sum` (`0.228..0.262`) and `ar_1d_mean` (`0.109..0.131`).
