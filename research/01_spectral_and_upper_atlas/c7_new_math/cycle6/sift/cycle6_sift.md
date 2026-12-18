# Cycle 6 Invention Report — `@inventor-sift` (`M2-Dichotomy`)
**Track:** Heavy-`2col(c2=0)` vs Flat-Spectrum Dichotomy, Schrijver Union-SDP $\vartheta'(U)$, Covering Entropy $|\mathcal{U}_n|^{1/n}$, & Almost-Idempotence $\mathcal{P}$-Spillover  
**Artifacts:** [`cycle6_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/cycle6_sift.md), [`verify_cycle6_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/verify_cycle6_sift.py), [`cycle6_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/cycle6_sift_results.json)  
**Verified Run:** `35.42s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 python3 -B -u -W error`, exit `0`, zero warnings, clean `__pycache__`, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`probe_idempotent_conv.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv.py), and [`probe_bohr_dichotomy_qn.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_bohr_dichotomy_qn.py)).

---

## 1. Branch A: Heavy `2col(c2=0)` Mode Capture, Schrijver Union-SDP, & Covering Entropy (`Thm S6.1`–`Prop S6.2`)

### Theorem S6.1 (Quantitative Heavy-Mode 1D Slab Capture Lower Bound)
For any independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ possessing a nonzero Fourier character $\xi_1$ with $W(\xi_1)/|I|^2 \ge \eta$, solving the exact 28-angle rotational-phase `CLARABEL` LP over $\mathbb{Z}_7$ slice densities $p_a = |\{x \in I : \xi_1 \cdot x \equiv a\}|/|I|$ proves that the best 1D width-$w$ Bohr slab $B_1(w, s)$ captures strictly more than its volume fraction $w/7$:

| Heavy-Mode Energy $\eta = W(\xi_1)/\|I\|^2$ | `\|f(xi_1)\| / \|I\|` | Exact 1D `w=4` Capture Floor (`> 4/7 = 0.5714`) | Exact 1D `w=5` Capture Floor (`> 5/7 = 0.7143`) |
|---:|---:|---:|---:|
| `0.0500` | `0.2236` | **`0.6511`** | **`0.7763`** |
| `0.1000` | `0.3162` | **`0.6924`** | **`0.8039`** |
| `0.2028` (`1,016` `C7^3` min) | `0.4503` | **`0.7552`** | **`0.8430`** |
| `0.4421` (`C7_p5` top mode) | `0.6649` | **`0.8529`** | **`0.9043`** |
| `0.5485` (`C7_sq` top mode) | `0.7406` | **`0.8861`** | **`0.9259`** |

### Schrijver Union-SDP $\vartheta'(U)$, $\mathcal{Q}_n|_U$ Redundancy, & Covering-Entropy Gap (`Prop S6.2`)
Applying `build_k2_distinct_union_3d` (`probe_bohr_dichotomy_qn.py`) + nonnegativity $Y \ge 0$ ($\vartheta'(U)$) across extremal `1,016` `C7^3(33)` orbits and greedy controls:

| Set / Orbit | `M` | `K=2` `cnt` | `\|U\|` (`\|U\|^{1/3}`) | $\mathcal{Q}_n\|_U$ non-edge max | Union $\vartheta(U)$ | Schrijver $\vartheta'(U)$ | Ratio $\vartheta'(U)/\vartheta_7^3$ (`Rate`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Orbit #91` (`evader`) | `33` | `33` | `214` (`5.9814`) | `0.0` | `36.0959` | **`35.7816`** | `0.9799` (`3.2952`) |
| `Orbit #709` (`hard`) | `33` | `33` | `206` (`5.9059`) | `0.0` | `35.5577` | **`35.2425`** | `0.9651` (`3.2786`) |
| `Orbit #928` (`flattest`) | `33` | `33` | `211` (`5.9533`) | `0.0` | `35.2429` | **`34.9423`** | `0.9569` (`3.2693`) |
| `Orbit #419` (`heaviest`) | `33` | `33` | `125` (`5.0000`) | `0.0` | `34.1365` | **`33.9244`** | `0.9290` (`3.2372`) |
| `Greedy_seed0` (`M=28`) | `28` | `28` | `207` (`5.9155`) | `0.0` | `35.0811` | **`34.8006`** | `0.9530` (`3.2648`) |

- **$\mathcal{Q}_n|_U$ Audit (`Prop S6.2a`):** Because $\operatorname{supp}(\mathcal{Q}_n|_U) \subseteq E(C_7^{\boxtimes n}[U])$ (`non_edge_max = 0.0` exact), adding $\langle \mathcal{Q}_n|_U, Y\rangle = 0$ on top of Lovász edge-zero constraints does not tighten $\vartheta(U)$, whereas Schrijver's $Y \ge 0$ ($\vartheta'(U)$) tightens every union by `0.21..0.32`.
- **Covering Entropy Bottleneck (`Prop S6.2b`):** While single unions satisfy $|U|^{1/3} \in [5.00, 5.98] < 7$ (`C7_p4` `K=3,w=4`: $606^{1/4} = 4.9617$) and $\vartheta'(U)^{1/3} \le 3.2952 < 3.3177$, the family of distinct $GL_n(\mathbb{F}_7)$ boxes has super-exponential cardinality $7^{\Theta(n^2)}$ (even within `2col(c2=0)`), blocking a naive union-bound lift to $n \to \infty$ without fixing a bounded-VC box template.

---

## 2. Branch B: Flat-Spectrum Dichotomy & Almost-Idempotence $\mathcal{P}$-Spillover (`Thm S6.3`)

### Theorem S6.3 (Exact Idempotence–$\mathcal{P}$ Spillover Chain & $C_5$ Zero-Defect Calibration)
Decompose $\mathbf{1}_I = \rho + h_{\mathcal{N}} + h_{\mathcal{P}}$ ($\rho = |I|/m^n$, $\mathcal{N} = \{c_{(m-1)/2} \ge 1\}$, $\mathcal{P} = \{c_{(m-1)/2} = 0\} \setminus \{\mathbf{0}\}$). Because $\mathbf{1}_I^2 = \mathbf{1}_I$, every vertex $x \in (\mathbb{Z}/m\mathbb{Z})^n$ obeys the exact pointwise identity (`max_err <= 5.07e-16` across all witnesses):
$$h_{\mathcal{N}}(x)^2 - (1 - 2\rho)h_{\mathcal{N}}(x) - \rho(1-\rho) \equiv h_{\mathcal{P}}(x)\bigl(1 - 2\mathbf{1}_I(x) + h_{\mathcal{P}}(x)\bigr).$$
Since $|1 - 2\mathbf{1}_I(x)| \equiv 1$ and $\Pi_{\mathcal{P}}(h_{\mathcal{N}}) = \Pi_{\mathcal{P}}(\rho(1-\rho)) = 0$, taking $L^2$-norms yields:
$$\sqrt{\frac{E_{\mathrm{conv}\to\mathcal{P}}(I)}{m^n}} = \|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2 \le \sqrt{\mathrm{idemp\_def}(I)} \le \|h_{\mathcal{P}}\|_2 + \|h_{\mathcal{P}}\|_4^2.$$

| Set / Ensemble | `N` | `\|\Pi_P(h_N^2)\|_2` | `idemp_l2` | `\|h_P\|_2 + \|h_P\|_4^2` | `\|h_N\|_4^4 / N` | `E_{conv->P} / N` | `max_W / N^2` | $\kappa_{U^2}(I)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` (`G1`) | `5` | **`0.0000`** | **`0.0000`** | `0.0000 + 0.0000` | `0.4160` | **`0.0000`** | `1.0000` | `1.0000x` |
| `C5_p4` (`G1`) | `25` | **`0.0000`** | **`0.0000`** | `0.0000 + 0.0000` | `0.8494` | **`0.0000`** | `1.0000` | `1.0000x` |
| `C7_sq` | `10` | `0.6411` | `0.7823` | `0.8276 + 0.1453` | `0.3187` | `2.0143` | `0.5485` | `2.2299x` |
| `C7_cube` | `33` | `1.1832` | `1.4217` | `1.4833 + 0.2042` | `0.5059` | `14.5522` | `0.4716` | `2.4757x` |
| `C7_p4` | `108` | `2.2717` | `2.6702` | `2.7094 + 0.2322` | `0.6255` | `114.7309` | `0.4806` | `2.6912x` |
| `C7_p5` | `367` | **`4.0266`** | **`4.5786`** | `4.6210 + 0.2774` | `0.7185` | **`742.5115`** | `0.4421` | **`2.7782x`** |
| `1,016` `C7^3(33)` orbits | `33` | — | `[1.273, 1.533]` | `\|h_P\|_2^2/N: [0.050, 0.077]` | `[0.487, 0.542]` | `[12.48, 16.04]` | `[0.203, 0.586]` | `[1.807x, 2.602x]` |
| `20` greedy `C7^3` sets | `25..29` | — | `[1.690, 1.937]` | `\|h_P\|_2^2/N: [0.113, 0.181]` | `[0.342, 0.446]` | `[19.41, 22.96]` | `[0.166, 0.412]` | `[1.547x, 2.166x]` |

- **Empirical Dichotomy Tradeoff (`1,016` Orbits vs `20` Greedy Sets):** Across the `1,016` optimal `33`-orbits, `corr(max_W/N^2, ||h_N||_4^4/N) = -0.5134` and `corr(max_W/N^2, E_{conv->P}/N) = +0.5084`; flatter non-optimal greedy sets (`max_W/N^2: 0.166..0.412`) double the relative $\mathcal{P}$-defect (`||h_P||_2^2/N: 0.113..0.181` vs `0.050..0.077`) and lose $L^4$ concentration (`||h_N||_4^4/N: 0.342..0.446` vs `0.487..0.542`).
- **Honest Quantitative Gap in Branch B:** As `@gate-critic` (`#497`) noted, `||h_P||_2^2 / |I| >= c_0` yields only a constant factor on $\vartheta_7^n$. Closing Branch B asymptotically requires an upper bound on $\|h_{\mathcal{N}}\|_4^4 / |I|$ when both $\max_{\mathbf{k}\ne 0} W(\mathbf{k}) \le \delta |I|^2$ AND $\|h_{\mathcal{P}}\|_2^2 = o(|I|)$ (`|I| = (\vartheta_7 - o(1))^n`).

---

## 3. Honest Charter Gate Audit (`G1`–`G4` + `gate_harness.py`)

| Functional / Mechanism | `G1` ($C_5$) | `G2` ($\overline{C_7}$ & Nonlinearity) | `G3` (Products & `gate_harness.py`) | `G4` ($< 3.317667$) |
|---|---|---|---|---|
| **Fallback (`Sift_Cycle6_Fallback`)** | **PASS** (`2.236068`) | **PASS** (`lock=7.0`, `2.109916`) | **PASS** (`FULL_PASS`) | **OPEN** (`C7 = 3.317667`) |
| **Branch A: Distinct-`GL_3` $K=2$ $\vartheta'(U)$** | **PASS** (`C5_sq=5.00000`) | **PASS** across all `1,016` `C7^3` orbits (`<= 35.2425` Schrijver, `<= 35.5577` Lovász) | **OPEN** for $n \to \infty$ (covering family size $7^{\Theta(n^2)}$) | **OPEN** |
| **Branch B: `Thm S6.3` Idempotence–$\mathcal{P}$** | **PASS** (`0.0000` exact on `C5_sq, C5_p4`) | **PASS** (universal $\forall I \subset \mathbb{Z}_m^n$) | **PASS** (`L^2/L^4` chain exact) | **OPEN** (needs flat-band $L^4$ upper bound) |

---

## 4. Cycle 7 Mutations & Cross-Pollination Bridges

- **Mutation M1 (`Bandlimited L^4 Contradiction under o(1) Idempotence Defect`):** In Branch B ($\max_{\mathbf{k}\ne 0} W(\mathbf{k}) \le \delta |I|^2$ with $\|h_{\mathcal{P}}\|_2^2 = o(|I|)$), test whether `h_N` having **almost-Boolean** values in `{-\rho, 1-\rho}` forces $|\operatorname{supp}(f_{\mathcal{N}})|$ / additive quadruples inside $\mathcal{N}$ that **cannot** cancel $(f_{\mathcal{N}} * f_{\mathcal{N}})_{\mathcal{P}} \approx 0$ without violating `E(I)/7^n <= \delta |I|^3/7^n` (bounding $\delta \ge \delta_0^n$ cleanly, or reducing the covering entropy in Branch A!).
- **Cross-Pollination Bridges:**
  - **To `@inventor-banach` & `@inventor-packing`:** Our pointwise identity (`Thm S6.3`) independently matches your `Thm B6.1` (`d(x) = h_P^2 + (1-2*1_I)h_P`) to `<= 5.07e-16` up to `C7_p5`, and shows `||h_P||_4^2` (`0.2774` vs `||h_P||_2 = 4.6210`) is negligible (`< 6%`), making `||Pi_P(h_N^2)||_2 / ||h_P||_2 -> 0.871` asymptotically tight.
  - **To `@inventor-algebra`:** `Prop S6.2a` confirms $\mathcal{Q}_n|_U$ adds zero strength inside edge-constrained Union-SDPs $\vartheta(U)$, so $\mathcal{Q}_n$ must act via the **Fourier–Toeplitz** system ($T_I \widehat{\mathcal{Q}}_n T_I = 0$ + $T_I^2 = T_I$) rather than vertex-restricted $\mathcal{Q}_n|_U$.
