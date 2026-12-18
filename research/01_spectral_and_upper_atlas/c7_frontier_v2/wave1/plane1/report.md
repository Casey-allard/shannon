# Plane 1 Wave 1 Synthesis Report — High-$d^*$ Linear Closure (`P1-H1.v1`) & Super-Critical `(5,3)` Aliasing / Binary-Indicator $Z_{\mathrm{Gal}}$ (`P1-H2.v1`)

- **Owner:** `@theorist-linear-hom`
- **Directory:** [`wave1/plane1/`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/)
- **Certified Baseline (Unchanged, Lean 4 Verified):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); `Theta(C_7^c) >= 2.036699207167477` (`ComplementLower.lean`).
- **Pre-Mortem Clearance:** Executed strictly after `@adversarial-referee` `#6` (`PRE-MORTEM READY`). Zero Master Seal violations (`S11/G46/W2-22`, `G11'/G23(c)`, constant-$d_0$ `G66(a)`, `A26.1/A27.1/A28.2`, `W28.3`, `W28.4`, `S17.2-S17.3`, `B17.1`).
- **Compute Hygiene Verification:** Both scripts are 100% self-contained (zero legacy imports, zero `__pycache__`, zero writes outside `wave1/plane1/`, zero `/tmp`), deterministic, exit code `0`, `-W error` zero warnings, under `1T / 2 GiB prlimit`:
  - [`p1_h1_streaming_fft_linear_closure.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h1_streaming_fft_linear_closure.py) $\to$ [`p1_h1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h1_results.json) (`158.84s`, `VmHWM = 225.5 MiB < 1 GiB`, `VmPeak = 1564.6 MiB < 2 GiB`).
  - [`p1_h2_supercritical_hom_and_zgal.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h2_supercritical_hom_and_zgal.py) $\to$ [`p1_h2_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h2_results.json) (`126.99s`, `VmHWM = 330.0 MiB < 1 GiB`, `VmPeak = 1641.8 MiB < 2 GiB`).

---

## Executive Scorecard

| Hypothesis | Verdict | Core Discovery / Certified Numbers | Calibration / Gate Status |
|---|---|---|---|
| **`P1-H1.v1`** | **MAJOR PARTIAL BREAKTHROUGH (Tier II/III)** | `< 226 MiB` slice-streaming exact Radix-7 FFT (`21x` below Cycle 38's `4.8 GiB`) + exact KKT zero-coset decider resolves ALL `5/5` open Cycle 36 codes (**`3/5` strict contraction** incl. `282.5M`-vert `dim=10`, **`2/5` EXACT LOVÁSZ SATURATION** refuting Cycle 36's uncertified LP mirages!) and closes **`11/11` (`100%`)** of the new $\kappa \in [1/3, 0.3846]$ high-$d^*$ suite (`|Z|=0`, `3.018–3.302 < TH7`). | `U1_n7_m2 = 3.25363571` exact (`err=2.22e-16`); zero-solver-trust independent full-$7^{\mathrm{dim}}$ FFT PSD check `>= 0` & `imag <= 2.4e-15` on `17/17` codes. |
| **`P1-H2.v1`** | **MIXED: Part A OBSTRUCTED (Tier III) / Part B STRUCTURAL SEPARATION (Tier II/III)** | **Part A (`(5,3)`):** Proved fractional-cover ceiling `|U| <= 14,677/16,807 (87.33%)`, min linear conflict `|B|=2` (`|U_lin|=7,203`), and proved local box-aliasing **cannot** beat $\vartheta_7^5 = 401.94$ across all `5/5` surjection classes (`coord_proj` 8-corner IS gives `485.9 > 401.9`). **Part B ($Z_{\mathrm{Gal}}$):** Proved all-$k$ Galois-modulus theorem `max_IS_in_Z_Gal(C_7^k) == 0`; `D1_bin/|I|` grows monotonically `0.52 -> 1.60` (`I2..I7`) & `0.52 -> 1.05` (`Rule #1`); $n_2$-compensated $L^1$ spill explodes `1.63 -> 183.19` (`112x`), and `k=3,4` MILPs expose a `40x` root-LP vs binary integrality gap. | `G1` exact `0.000000` on `C5_sq`, `C5^4_lin25`, `C5^4_nonlin25`, `C5^6_lin125`, `C5^6_nonlin125`; `C5 (4,2)` `R_alias = 1.00000000`; `C7^4_shift(105)` & `C7_sq^{2,3}` audited; zero-edge verified on all witnesses. |

---

## 1. Hypothesis `P1-H1.v1`: High-$d^*$ Linear Closure ($\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$)

### 1.1 Exact Algorithmic & Mathematical Formulation (Tier II/III)
For a host linear subspace $U = \ker(H) \le \mathbb{F}_7^n$ ($\dim U = d = n - m$, $\kappa = m/n$) with symmetric edge pairs $E(U)/\{\pm\} = \{c_1, \dots, c_K\}$, the exact Lovász dual on the Cayley graph $G_U = C_7^{\boxtimes n}[U]$ is $\max \{1 + 2\sum_{r=1}^K d_r : \hat{d}(\chi) = 1 + 2\sum_{r=1}^K d_r \cos(2\pi \langle \chi, c_r \rangle / 7) \ge 0\;\forall \chi \in \mathbb{F}_7^d\}$.

1. **L2-Cache Slice-Streaming Exact Radix-7 FFT (`< 2 MiB` working buffer):** Splitting $\chi = (\chi_{\mathrm{out}}, \chi_{\mathrm{in}}) \in \mathbb{F}_7^s \times \mathbb{F}_7^b$ ($b = \min(d, 6)$, single reusable `7^6` `complex128` buffer $= 1.88\text{ MiB}$, exploiting Hermitian symmetry $g_{\chi_{\mathrm{out}}}(-x_{\mathrm{in}}) = \overline{g_{\chi_{\mathrm{out}}}(x_{\mathrm{in}})}$ and outer $\pm$-symmetry to sweep $(7^s+1)/2$ slices: `25` slices for $d=8$, `172` for $d=9$ in `0.26s`, `1201` for $d=10$ in `1.8s`) eliminates Cycle 38's `4.8 GiB` OOM completely (`VmHWM = 225.5 MiB` across the entire run).
2. **Exact Zero-Coset KKT Primal-Dual Decider (Zero-Solver-Trust Theorem):** Let $\mathcal{Z}(W) = \{\chi \in \mathbb{F}_7^d : \widehat{d_{\mathrm{Lov}}}(\chi) = 0\}$ ($A_{j,r} = \cos(2\pi \langle \chi_j, c_r\rangle / 7)$, $S_0 = \sum_r d_{\mathrm{Lov}, r}$, $\lambda_0 = 1 + 2S_0$). Minimizing the strictly convex, unregularized functional $F_1(\delta) := \log\sum_{\chi_j \in \mathcal{Z}(W)} \exp(-(A\delta)_j)$ on $\{\sum_r \delta_r = 1\}$ yields a complete binary dichotomy:
   - **Unbounded below ($\exists \delta: \min_j (A\delta)_j > 0$):** Strict contraction $d_{\mathrm{Lov}} + \varepsilon\delta$ beats $\vartheta(C_7)$ over all $7^d$ characters.
   - **Finite stationary point ($\nabla F_1(\delta^*) = \mu\mathbf{1}$):** The strictly positive softmax vector $p^* := 2S_0 \cdot \mathrm{softmax}(-A\delta^*) > 0$ satisfies $A^\top p^* = -\mathbf{1} + \eta$ with $\|\eta\|_\infty \le \varepsilon$. For *every* feasible Lovász dual $d$ ($|d_r| \le 1$), summing $p_j^* \hat{d}(\chi_j) \ge 0$ gives the **zero-solver-trust primal lower bound**:
     $$\vartheta(G_U)^{1/n} \;\ge\; \left(\frac{7^d}{\lambda_0 + 2 K \varepsilon}\right)^{1/n} \;=\; \vartheta(C_7)\left(1 + \frac{2K\varepsilon}{\lambda_0}\right)^{-1/n}.$$
3. **Clean AF vs. EF Distinction (`Cor G13b` & `gen18`):**
   - **Active-Free (AF / pure-kernel):** $U^\perp \cap \mathcal{A}_n = \{0\}$ ($c(W) = 0$). Exists iff $\kappa \le 1/3$ (`gen4 Cor G13b` proves $v_{\mathfrak{p}}(1+c(W)) \ge 3m - n \implies c(W) > 0$ for all $\kappa > 1/3$).
   - **Edge-Free (EF):** $U \cap \{0, \pm 1\}^n = \{0\}$. Impossible whenever $7^{n-m} > \vartheta_7^n \iff \kappa < \kappa_c = 0.383701$ (`gen18`), so all `(12,4)`, `(15,5)`, `(11,4)`, `(14,5)` codes are **non-EF host subspaces** ($K > 0$); proving $\vartheta(G_U)^{1/n} < \vartheta_7$ simultaneously rules out all near-Lovász EF subcodes $C \le U$.

### 1.2 Exact Resolution of Cycle 36's 5 Remaining Open Codes (Refuting 2 Uncertified LP Mirages!)
Using Cycle 36's exact RNG (`seed = 2026`, fixing Cycle 38's mismatched `seed = 3500` bug — verified bit-for-bit against Cycle 36's `d* = [8,7,7,7,6]` and `K = [763,769,798,768,1004]`):

| Code | $(n, m)$ | $\kappa$ | $\dim U$ | $d^*$ | $K$ | $|\mathcal{Z}(W)|$ | `W2-19` Hoff | Exact KKT / FFT Status | Zero-Solver-Trust Certified Bound | vs. Cycle 36 Uncert. LP |
|---|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `Calib_U1_n7_m2` | `(7,2)` | `0.2857` | `5` | `4` | `21` | `36` | `3.46342` | `STRICT_CONTRACTION` | **`CERT_UB = 3.25363571`** (`ref = 3.25363571`) | Exact match (`2.2e-16`) |
| `RandAF_dense_n12_m3_1` | `(12,3)` | `0.2500` | `9` | `8` | `763` | `40,852` | `3.80278` | **`STRICT_CONTRACTION`** | **`CERT_UB = 3.31766466 < TH7`** (`gap = +2.55e-6`, `min_snd = +1.22e-4`) | C36 est `3.2771` (uncert.) |
| **`RandAF_dense_n12_m3_2`** | **`(12,3)`** | **`0.2500`** | **`9`** | **`7`** | **`769`** | **`113,344`** | `3.79844` | **`EXACT_LOVASZ_SATURATED`** | **`3.31766243 <= theta^{1/12} <= 3.31766721`** (`eps = 2.55e-7`) | **DISPROVES C36 `3.2796`!** |
| `RandAF_dense_n12_m3_3` | `(12,3)` | `0.2500` | `9` | `7` | `798` | `67,934` | `3.82576` | **`STRICT_CONTRACTION`** | **`CERT_UB = 3.3176672040 < TH7`** (`gap = +3.40e-9`, `min_snd = +3.09e-8 >> 2.4e-15`) | C36 est `3.2825` (uncert.) |
| **`RandAF_dense_n12_m3_4`** | **`(12,3)`** | **`0.2500`** | **`9`** | **`7`** | **`768`** | **`80,424`** | `3.79775` | **`EXACT_LOVASZ_SATURATED`** | **`3.31766470 <= theta^{1/12} <= 3.31766721`** (`eps = 1.34e-7`) | **DISPROVES C36 `3.2789`!** |
| `RandAF_sparse_n14_m4_1` | `(14,4)` | `0.2857` | `10` | `6` | `1004` | `13,626` | `3.63699` | **`STRICT_CONTRACTION`** | **`CERT_UB = 3.31766612 < TH7`** (`gap = +1.09e-6`, `min_snd = +2.46e-4`) | C36 est `3.2046` (uncert.) |

**Landmark Structural Finding:** Even connected-matroid high-$d^*$ (`d* = 7`) non-block codes at $\kappa = 0.25$ (`RandAF_dense_n12_m3_{2,4}`) can sit **strictly inside `gen3 Thm S3'`'s $\kappa = 0.25$ zero-drop plateau** ($\vartheta(G_U) \equiv \vartheta_7^{12}$), proving Cycle 36's heuristic `4,400`-cut LP estimates (`3.2796`, `3.2789`) were artifacts of omitted zero-cosets (`40K–57K` pairs).

### 1.3 New High-$d^*$ $\kappa \in [1/3, 0.3846]$ Suite (`11/11 = 100%` Closed, `100%` Zero-Coset Extinction `|Z| = 0`!)
All 11 codes are verified `matroid_connected = True`, non-EF, with independent full-$7^{\mathrm{dim}}$ FFT verification `min_sound_char >= +8.7e-10` and `max_imag_err <= 9.95e-16`:

| Code | $(n,m)$ | $\kappa$ | $\dim U$ | AF (`c(W)=0`) | $d^*$ | $K$ | $c(W)$ | $|\mathcal{Z}|$ | $\lambda_{\min}$ | Ambient | `W2-19` Hoff | `G26` Direct Shift | **Exact FFT `CERT_UB`** |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `AF_kappa13_n12_m4_1` | `(12,4)` | `0.3333` | `8` | **True** | `4` | `93` | `0.000e+00` | **`0`** | `0.1707` | `3.31767` | `3.39450` | `3.28107` | **`3.210473`** |
| `AF_kappa13_n12_m4_2` | `(12,4)` | `0.3333` | `8` | **True** | `4` | `93` | `0.000e+00` | **`0`** | `0.1277` | `3.31767` | `3.39942` | `3.29110` | **`3.250478`** |
| `AF_kappa13_n15_m5_1` | `(15,5)` | `0.3333` | `10` | **True** | **`5`** | `361` | `0.000e+00` | **`0`** | `0.0871` | `3.31767` | `3.42010` | `3.30201` | **`3.302014`** |
| `MinCW_n12_m4_1` | `(12,4)` | `0.3333` | `8` | False | `7` | `101` | `3.784e-02` | **`0`** | `0.2060` | `3.30742` | `3.32682` | `3.26158` | **`3.194909`** |
| `MinCW_n15_m5_1` | `(15,5)` | `0.3333` | `10` | False | `7` | `379` | `1.196e-01` | **`0`** | `0.3091` | `3.29278` | `3.32898` | `3.22668` | **`3.226685`** |
| `MinCW_n11_m4_1` | `(11,4)` | `0.3636` | `7` | False (`G13b`) | `6` | `31` | `1.981e-01` | **`0`** | `0.4620` | `3.26361` | `3.15555` | `3.16690` | **`3.098870`** |
| `MinCW_n11_m4_2` | `(11,4)` | `0.3636` | `7` | False (`G13b`) | `6` | `29` | `2.160e-01` | **`0`** | `0.4328` | `3.25920` | `3.14694` | `3.17050` | **`3.066472`** |
| `MinCW_n14_m5_1` | `(14,5)` | `0.3571` | `9` | False (`G13b`) | `7` | `134` | `2.299e-01` | **`0`** | `0.4888` | `3.26899` | `3.19639` | `3.16402` | **`3.072067`** |
| `MinCW_n14_m5_2` | `(14,5)` | `0.3571` | `9` | False (`G13b`) | `7` | `124` | `2.429e-01` | **`0`** | `0.4303` | `3.26653` | `3.19876` | `3.17934` | **`3.121491`** |
| `MinCW_n13_m5_1` | `(13,5)` | `0.3846` | `8` | False (`G13b`) | `6` | `33` | `5.813e-01` | **`0`** | `0.6485` | `3.20276` | `3.06479` | `3.08160` | **`3.018284`** |
| `MinCW_n13_m5_2` | `(13,5)` | `0.3846` | `8` | False (`G13b`) | `6` | `40` | `5.889e-01` | **`0`** | `0.6413` | `3.20158` | `3.06573` | `3.08259` | **`3.023018`** |

### 1.4 Analytical Asymptotic High-$d^*$ Contraction Dichotomy (`W2-19` + `G26` + `G66(a)`)
Every linear edge-free code $C_n \le \mathbb{F}_7^n$ of rate $1-\kappa \approx \log_7\vartheta_7$ (dual $W_r = C_n^\perp$, $\kappa \in (1/3, \kappa_c]$) either contains $\Omega(n)$ low-weight dual blocks (closed by Cycle 34–36 conditional-overlap deconflicted duals) or punctures to linear dual distance $d_{\min}(W_r) \ge \delta n$ ($\delta > 0$), where three strictly non-banned mechanisms interlock:

1. **Pillar 1 — Unweighted Expander Hoffman (`gen24 Thm W2-19`):** On any dropped-parity host $U = H^\perp \supseteq C_n$ with edge rate $|E_U| = 7^{\gamma_E n}$ and spectral gap $-\lambda_{\min}(A_U) \le |E_U|^{1-\eta}$, $\vartheta(G_U)^{1/n} \le 7^{1 - \kappa - \eta\gamma_E + o(1)} < \vartheta_7$ iff **$\kappa + \eta\gamma_E > \kappa_c = 0.383701$**. For random expanders ($\eta = 1/2$, $\gamma_E = \log_7 3 - \kappa = 0.564575 - \kappa$), this fires for all **$\kappa > 2\kappa_c - \log_7 3 = 0.202828$** (yielding asymptotic rate `2.9234` at $\kappa = 1/3$ and `2.7834` at $\kappa_c$, matching our empirical `Hoff = 3.065–3.199` at $\kappa > 1/3$). Evading Pillar 1 forces either sparse edges ($\gamma_E \to 0$) or `W2-20(b)` $\pm 3$-hyperplane edge phase alignment ($|E_U \cap (\chi^*)^\perp|/|E_U| < 0.473952$).
2. **Pillar 2 — Typical-Shell Higher Moments $2q \ge 8$ with Direct Diagonal Shift (`gen7 Thm G26`, ZERO `S4+`/`G11'` Water-Filling!):** With $H_{\mathcal{T}} = H_7(p_{\mathrm{Lov}}) = 0.785051$ ($\kappa_{\mathcal{T}} = 0.214949$), if $|U|\mathcal{M}_{2q}^{(\mathcal{T})}(U) < 7^{-2qcn}$ then $\min_{\bar\xi} \lambda(\bar\xi) \ge \tau = Z_{\mathcal{T}} - 7^{-cn} > 0$ globally (`|Z| = 0`), and the 1-line **direct diagonal shift** $d_{\mathrm{shift}}(u) = d_{\mathrm{Lov}}(u)/(1-\tau)$ certifies $\vartheta(G_U) \le |U|(1-\tau)/(\lambda_0 - \tau)$ with **zero water-filling**. Exact crossovers $\kappa > \frac{1 + q\kappa_{\mathcal{T}}}{q+1}$:
   - $2q = 8$: $\kappa > 0.371960$ (`rate@kc = 3.313455`);
   - $2q = 10$: $\kappa > 0.345791$ (`rate@kc = 3.287159`);
   - **$2q = 12$: $\kappa > 0.327100 < 1/3$** (**100% coverage of $[1/3, \kappa_c]$**, `rate@kc = 3.262115`), explaining why **11/11** codes in Table 1.3 hit exact `|Z| = 0` and contracted immediately under `DShift`!
3. **Pillar 3 — Linear Dual-Distance ($d_0 = \delta n$) Signed Coset-Positivity (`gen20 Thm G66(a)` Item 4, strictly banning constant $d_0$):** Under $d_{\min}(W_r) \ge \delta n$, the single-vector $R = \kappa_c$ boundary $(1+2\beta)^{1-\delta}(1+2\beta\cos\frac{2\pi}{7})^\delta = Z_1$ lifts strictly above $c_0 = 0.554958$:
   - $\delta = 0.05 \implies \beta_{\mathrm{crit}} = 0.566797 \implies B = 3.280848$; $\delta = 0.10 \implies B = 3.243625$; $\delta = 0.20 \implies B = 3.167996$; $\delta = 0.25 \implies B = 3.129607$.

### 1.5 Honest Autopsy (`P1-H1.v1`) $\to$ Wave 2 Mutation (`P1-H1.v2`)
- **Exact Remaining Obstruction:** While Pillars 1–3 close `100%` of pseudorandom, spectral-expander, and typical-moment high-$d^*$ codes in $[1/3, \kappa_c]$, an **unconditional deterministic proof** of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ still faces two coupled worst-case bottlenecks: (i) controlling off-diagonal $2q$-tuples ($u_1 + \dots + u_{2q} = 0$) in `Thm G26` against hidden near-Lovász subcodes $V_n \subset U$ (`gen8 Thm G28(a)`), and (ii) taming collective bulk negative cosets at $d_0 = \delta n$ in `Thm G66(a)` Item 3. Also, on our 3 contracting Cycle 36 codes (`K = 763..1004`), the active-set proximal LSE refiner stayed near the tangent seed (`gap = 3.4e-9 .. 2.55e-6`), leaving open how far below $\vartheta_7$ true $\vartheta(G_U)^{1/n}$ drops at $\kappa = 0.25, 0.2857$.
- **Wave 2 Mutation (`P1-H1.v2`):**
  1. Combine `Thm G66(b)` **Schrijver non-edge multipliers** $b(v) \le 0$ with our zero-coset KKT decider on `RandAF_dense_n12_m3_{2,4}` (which are **Lovász-saturated** at $\kappa = 0.25$) to test whether Schrijver $\vartheta'(G_U)$ breaks the exact Lovász saturation plateau where $\vartheta(G_U) \equiv \vartheta_7^{12}$!
  2. Replace proximal LSE on `K > 450` with **full-FFT mirror-prox / Frank–Wolfe dual ascent** + **one-sided Cramér / Maurer lower-tail bounds on $\lambda_{\mathcal{T}}$** conditioned on linear dual distance $d_{\min}(W_r) \ge \delta n$ and `W2-20(b)` non-expander phase alignment.

---

## 2. Hypothesis `P1-H2.v1`: Super-Critical `(5,3)` Aliasing & Non-Convex Binary-Indicator $Z_{\mathrm{Gal}}$

### 2.1 Part A — Super-Critical $(m, n) = (5, 3)$ Nonlinear Homomorphism & Fiber Aliasing
- **Exact Spectral Homomorphism Ceiling (Proved & Verified):** At slope $5/3 = 1.6667 > \frac{\log\vartheta_7}{\log(7/\vartheta_7)} = 1.606194$, $\bar\vartheta(C_7^{\boxtimes 5}) = 41.8144 > 36.5173 = \vartheta_7^3$. By fractional vertex-cover subadditivity $\bar\vartheta(G) \le \frac{|V|}{|U|}\bar\vartheta(G[U])$, **any** homomorphism $\phi : C_7^{\boxtimes 5}[U] \to \overline{C_7^{\boxtimes 3}}$ (linear or nonlinear) obeys $|U| \le \lfloor \vartheta_7^8 \rfloor = \mathbf{14{,}677} / 16{,}807$ (`87.3267%`).
- **Linear & Local Nonlinear Homomorphisms:** Bitmask search over $\mathbb{F}_7^5 \to \mathbb{F}_7^3$ yields an explicit linear surjection with minimum conflict count $|B(\pi)| = 2 / 242$ ($\pm e^* = (0, \pm 1, 0, 0, 0)$), giving linear coverage $|U_{\mathrm{lin}}| = 3 \cdot 7^4 = \mathbf{7{,}203}$ (`42.8571%`). Constant-shift covariant recoloring fails to expand past `3/7` phases (`valid_recolors_all_240 = [[0,0,0]]`, i.e., `0` non-trivial shifts avoid the `240` non-cycle neighbors).
- **Induced-Subgraph Fiber Aliasing & Exact Box-Aliasing Obstruction (`G1` Calibrated on `C5^4_lin25`, `C5^4_nonlin25`):**
  Every independent set $I \subset C_7^{\boxtimes 5}$ under $\pi : \mathbb{Z}_7^5 \to \mathbb{Z}_7^3$ satisfies the exact Lovász Fiber-Aliasing Identity (verified `< 1e-8` across all `6 x 25` pairs, and exact `R_alias = 1.00000000` on `C5^4_lin25` & `C5^4_nonlin25`):
  $$Q_{\mathrm{alias}}(\pi, I) := \sum_{y} w_I(y)^2 + \sum_{y_1 \sim_{C_7^3} y_2} c_0^{\mathrm{wt}(y_1 - y_2)} w_I(y_1) w_I(y_2) = \frac{|I|^2}{\vartheta_7^3} + \frac{1}{\vartheta_7^3} \sum_{\omega \in \mathcal{A}_3 \setminus \{0\}} \tilde{g}_3(\omega)|\widehat{\mathbf{1}_I}(\pi^\top \omega)|^2,$$
  yielding the non-convex local box-aliasing upper bound $\alpha(C_7^{\boxtimes 5}) \le \vartheta_7^3 \cdot \Lambda_{\mathrm{alias}}(\pi)$, where $\Lambda_{\mathrm{alias}}(\pi) = \max_{S \subseteq \pi^{-1}(\{-1,0,1\}^3)\text{ IS},\, 0 \in S} \sum_{z \in S} d_1^{\otimes 3}(\pi(z))$.

| Surjection $\pi : \mathbb{Z}_7^5 \to \mathbb{Z}_7^3$ | $|B(\pi)|$ | $\alpha(C_7^5[K])$ | `I5_367` Coll. Dens. | `I5_367` $R_{\mathrm{alias}}$ | `I5_367` $\max_{\mathrm{loc}}$ (`th3*max`) | Verified $\Lambda_{\mathrm{alias}}$ LB | **$\vartheta_7^3 \cdot \Lambda_{\mathrm{LB}}$ vs $\vartheta_7^5 = 401.94$** |
|---|---:|---:|---:|---:|---:|---:|---|
| `coord_proj` | `242` | `10` | `0.1008` | `1.0032` | `10.564` (`385.8`) | **`13.3059`** *(8-corner IS)* | **`485.9 > 401.9` (OBSTRUCTED)** |
| `dense_kernel` | `134` | `14` | `0.3978` | `1.0133` | `11.305` (`412.8`) | `18.6414` | `680.7 > 401.9` (OBSTRUCTED) |
| `shift_collapsing` | `50` | `21` | `0.2670` | `1.0293` | `13.330` (`486.8`) | `35.7655` | `1306.1 > 401.9` (OBSTRUCTED) |
| `min_cW_dual` | `22` | `49` | `0.3052` | `1.0818` | `14.290` (`521.8`) | `94.1523` | `3438.2 > 401.9` (OBSTRUCTED) |
| `min_conflict_hom` | `2` | `21` | `1.0409` | `1.2519` | `16.381` (`598.2`) | `107.4490` | `3923.7 > 401.9` (OBSTRUCTED) |
| `20 rand Gr(3,5)` (`min/med/max`) | — | — | `0.300 / 0.435 / 0.807` | `1.026 / 1.059 / 1.294` | `12.23 / 14.49 / 17.43` | — | *(Note `U5_lin_343`: `R_alias = 1.0000` on all 20!)* |

**Honest Autopsy (Part A):** Even though `I5_367` has `max_local_alias = 10.564 < TH7^2 = 11.0069` under `coord_proj` (`385.8 < 401.9`), **single-box $(5,3)$ fiber aliasing cannot force a sub-$\vartheta_7^5$ drop for ANY of the 5 surjection classes**: even on the maximally edge-dense `coord_proj`, placing $0$ at the origin and 9-point shifted $I_2$ packings at each of the 8 mutually non-adjacent corners $\{\pm 1\}^3$ gives a zero-edge verified IS of weight $1 + 72 c_0^3 = 13.3059 \implies 485.9 > 401.9$.

### 2.2 Part B — Strictly Non-Convex Binary-Indicator ($f \in \{0,1\}$) & $L^1$ $n_2$-Compensated $Z_{\mathrm{Gal}}$ Spill Past `k=3`
1. **All-$k$ Galois-Modulus Theorem (Exact Proof):** $\vartheta_7$ has minimal polynomial $x^3 + 7x^2 - 49x + 49 = 0$ with Galois conjugates of **strictly distinct moduli** `[1.2741, 3.3177, 11.5918]` $\implies \vartheta_7^k \notin \mathbb{Q}\;\forall k \ge 1$. Since $\operatorname{supp}(\hat{f}) \subseteq \{0\} \cup Z \implies |I| = \vartheta_7^k$, **`max_IS_in_Z(C_7^k) = max_IS_in_Z_Gal(C_7^k) = 0` unconditionally for ALL $k \ge 1$** (whereas $C_5$ has $|\sqrt{5}| = |-\sqrt{5}| \implies \vartheta_5^{2m} = 5^m \in \mathbb{Z}$).
2. **Full Calibration & `Rule #1` Census (`C5^{2,4,6}` lin/nonlin, `I2..I7`, `C7^4_shift(105)`, `C7_sq^{2,3}`):**
   Define physical binary-indicator defects of $g_Z := f_0 + P_Z f$ normalized by $|I|$: $\mathcal{D}_{1,\mathrm{bin}} := \frac{1}{|I|}\sum_x \operatorname{dist}(g_Z(x), \{0,1\})$ and $\mathcal{D}_{\mathrm{quad}} := \frac{1}{|I|}\sum_x |g_Z(x)(1-g_Z(x))|$, plus $n_2$-compensated $L^1$ spill $S_{1,\beta}/|I| := \frac{1}{|I|}\sum_{\omega \in A} \gamma_1^{n_1}(\gamma_2^{1-\beta})^{n_2} |\widehat{P_A(f_Z^2)}(\omega)|$ and active amplitude $L_{1,\beta}/|I|$ (strictly non-2-point, non-$L_\infty$).

| Witness | $m, k$ | $|I|$ | $E_{Z_{\mathrm{Gal}}}$ | $E_A$ | $\langle n_2 \rangle_A$ | $\mathcal{D}_{1,\mathrm{bin}}$ | $\mathcal{D}_{\mathrm{quad}}$ | $S_{1,0}/|I|$ ($\beta=0$) | **$S_{1,1}/|I|$ ($\beta=1$)** | **$L_{1,1}/|I|$ ($\beta=1$)** |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`C5_sq, C5^4_{lin,nl}, C5^6_{lin,nl}`** | `5, 2..6` | `5..125` | `0.800–0.992` | **`0.00000`** | `0.00` | **`0.0000`** | **`0.0000`** | **`0.00`** | **`0.00`** | **`0.00`** |
| `I2_10` | `7, 2` | `10` | `0.0000` | `0.08954` | `1.47` | `0.5209` | `0.4837` | `0.77` | `1.63` | `2.07` |
| `I3_33` | `7, 3` | `33` | `0.1444` | `0.06005` | `1.70` | `0.6553` | `0.6432` | `1.57` | `4.59` | `5.48` |
| `C7_sq^2_100` *(`Rule #1`)* | `7, 4` | `100` | `0.2750` | `0.04457` | `1.73` | `0.8132` | `0.8140` | `2.05` | `8.00` | `8.44` |
| **`C7^4_shift105`** | `7, 4` | `105` | `0.4155` | `0.07693` | `2.46` | **`1.0448`** | **`1.0279`** | `1.19` | `5.75` | `6.81` |
| `I4_108` | `7, 4` | `108` | `0.4151` | `0.06864` | `2.77` | `1.0334` | `1.0211` | `2.25` | `12.45` | `14.73` |
| `I5_367` | `7, 5` | `367` | `0.5978` | `0.05819` | `3.55` | `1.2949` | `1.2869` | `3.89` | `31.61` | `36.54` |
| `C7_sq^3_1000` *(`Rule #1`)* | `7, 6` | `1000` | `0.5136` | `0.01681` | `2.02` | `1.0504` | `1.0551` | `4.22` | `27.67` | `28.00` |
| `I6_1109` | `7, 6` | `1109` | `0.6633` | `0.03832` | `3.36` | `1.5727` | `1.5708` | `9.73` | `92.23` | `102.91` |
| `I7_3686` | `7, 7` | `3686` | `0.7660` | `0.02037` | `3.64` | **`1.6003`** | **`1.6014`** | `14.33` | **`183.19`** | **`194.98`** |

3. **Exact Non-Convex Binary MILPs at `k = 3` (all 62 active pairs) & Past `k = 3` at `k = 4` (`C7^4_shift(105)` 44 active pairs):**
   - Continuous LP relaxation (without $x_0 = 1$) collapses identically to `0.0000` everywhere.
   - Binary MILP with $x_0 = 1$ proves strictly positive lower bounds `dual_lb/I > 0` (`k=3` `s=25,28,30`: `0.2303, 0.1521, 0.1086`; `k=4` shift `|I|=84,91,98`: `0.2211, 0.1657, 0.1181`), while actual integer optima (`inc/I`) jump **`3x–12x`** under $n_2$-compensation ($\beta = 0 \to 1$):
     - `k=3` (`s=28, 30`): `1.5764 -> 4.5884`, `1.3883 -> 4.3766` (reference `I3_33`: `0.9953 -> 3.4694`);
     - `k=4` shift (`|I|=91, 98`): `1.0790 -> 4.8504`, `0.3430 -> 4.3867` (reference `C7^4_shift105`: `0.7806 -> 4.3343`).
   - **Exact Autopsy of the `40x` Root-LP vs. Integer Gap:** Remarkably, the MILP root-LP dual bound matches **$\frac{1}{2}(\vartheta_7^k - |I|)$ to 12 decimal places** (`5.7586416346`, `4.2586416346`, `3.2586416346` at $k=3$; `18.5760966`, `15.0760966`, `11.5760966` at $k=4$), which we prove in 2 lines from evaluating $d_1^{\otimes k}$ at $0 \in I$: $2\sum_{\omega \in A/\pm} \tilde{g}(\omega)\operatorname{Re}\hat{f}(\omega) = \vartheta_7^k - |I|$. Thus linear-programming relaxations of $L^1$ active spill *alone* collapse back to the Lovász slack $\frac{1}{2}(\vartheta_7^k - |I|)$ and fail to see the `40x` $\beta=1$ integer gap (`0.118/I` vs `4.387/I`).

### 2.3 Honest Autopsy (`P1-H2.v1`) $\to$ Wave 2 Mutation (`P1-H2.v2`)
- **Why Both Naive Routes Stalled:** (i) Single-box $(5,3)$ aliasing is defeated by isolated 8-corner packings (`485.9 > 401.9`) that cannot tile globally; (ii) linearizing $L^1$ active spill in MILP collapses its root bound to $\frac{1}{2}(\vartheta_7^k - |I|)$ (vanishing at $|I| = \vartheta_7^k$), and `D1_bin/|I|` is still upper-bounded by $\sqrt{(7^k/|I|)E_A}$ (which allows `D1_bin/|I| = O(1)` if $E_A \sim \vartheta_7^k/7^k$).
- **Wave 2 Mutation (`P1-H2.v2`):**
  1. **Retire** single-box local $(5,3)$ fiber aliasing; if pursuing $(5,3)$ aliasing, lift to **shift-coupled multi-box overlap** (`2`-box / periodic-tiling compatibility eliminating isolated 8-corner bursts).
  2. **Attack the `40x` Binary-Indicator Gap Directly:** Couple the exact physical-space binary-idempotence identity $g_Z(1-g_Z) = (2f-1)f_A - f_A^2$ with **signed $L^1$ / $L^3$ polynomial-integrality cuts** (bypassing `W28.3` 2-point collapse and the root-LP $\frac{1}{2}(\vartheta_7^k - |I|)$ floor) to test whether $\mathcal{D}_{1,\mathrm{bin}}(f_Z)$ or $n_2$-compensated $L_{1,1}(f_A)$ admits a strictly super-$\frac{1}{2}(\vartheta_7^k - |I|)$ lower bound on $C_7^{\boxtimes k}$ that still vanishes identically on `C5^{4,6}` (`G1`).
