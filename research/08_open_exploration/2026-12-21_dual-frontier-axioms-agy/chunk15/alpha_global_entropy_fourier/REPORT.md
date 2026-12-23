# Team `Alpha-Global-Face-Entropy-And-Fourier` — Chunk 15 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_global_entropy_fourier/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_global_entropy_fourier/script.py) — zero-warning under `python3 -B -W error`, exact `CLARABEL` Lovász primal-dual derivation, MILP `C_7^2` / `R(I)` solvers, `rfftn`/`irfftn` (`axes=` explicit) through `d = 7`, fast `--verify-only` mode (does not overwrite `results.json`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/alpha_global_entropy_fourier/results.json) — strict RFC 8259 JSON (`294,334` bytes, `allow_nan=False`), full witnesses, kernel rows/spectra, individual residual components, and all `d = 2..7` tables
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings, zero `__pycache__`, zero iCloud `* 2.*`, zero binaries).  
**Scope:** Exact theorems (`PROVED`), exact computations (`EXACT_NUMERICAL`), falsified/no-go mechanisms (`NO-GO` / `REFUTED`). **NOT** an asymptotic proof on $\Theta(C_7)$.

---

## Executive Summary

| Test | Key Finding | Verdict |
|---|---|---|
| **Test 1 — Lovász optimal-face `L^p` (`f_Q, f_P0, f_M, f_Z`) & Fourier `L^p` / `E(I)/|I|^3` (`d = 2..7`)** | Exact `CLARABEL` Lovász primal-dual matrices verified to `≤ 3.6e-13`. On **all three** optimal $C_5^d$ codes (`C5_d2_lin`, `C5_d4_lin`, nonlinear keyed-flat `C5_d4_kf`), `f_Q`, `f_P0`, `f_M`, and `f_Z` are identically `1` pointwise (`max |f - 1| ≤ 8.88e-16`). On $C_7^d$ (`d=2..7`): (i) `f_Q ≥ 0` stays close to mean-1 (`||g_Q - 1||_2 = 0.107–0.213`, `base = 0.995`, `R² = 0.002`), and `s_d(ϑ)` satisfies `g_Q ≡ 1`; (ii) `f_M` stays **strictly nonnegative** (`neg_frac = 0.0000`) and decays to `1` (`base = 0.643`); (iii) signed `g_P0` (projector onto `b(ξ)=0`) has exponentially growing negative part (`||(g_P0)_-||_2 ~ 1.80^d`, `||·||_∞ ~ 2.30^d`), **yet** random maximal IS at `d=4,5` have even *larger* `g_P0` oscillation and `s_d(ϑ)` satisfies `g_P0 ≡ 1` identically; (iv) `E(I)/|I|^3` decays as `0.580^d` vs `s_d`'s `0.439^d`, while keyed-flat `C5_d4_kf` drops from `1.000` (linear) to `0.360`. | **`NO-GO`** (no universal `|I| ≤ (ϑ-ε)^d` from `L^p` of `f_Q, f_P0, f_M` or `E(I)/|I|^3` alone) |
| **Test 2 — Half-cube tiling remainder `R(I) = Z_n^d \ (I + {0,1}^d)` & kissing/isoperimetry** | Exact pairwise disjointness (`max_overlap == 1`, `|H| = 2^d |I|`) verified on all 11 codes; exact autocorrelation formula for kissing fraction `κ(I)` verified (`err = 0.0`). Any subset `B ⊂ Z_n^d` with `B - B ⊆ {-1,0,1}^d` (`n ≥ 4`) lies in a translate of `{0,1}^d`, so disjoint-translate packing caps at `(n/2)^d` (`3.5^d > ϑ(C_7)^d = 3.317667^d`). Closed-form `κ(s_d) = 0.846011 · (2ϑ/7)^d → 0` sits **above** all real `C_7^d` codes (`0.513–0.650`) at `d=2..7`, while product codes `C_5^{2k}` keep `κ = 0.500` forever (`C5_d4_kf` drops to `0.450`). Exact `α(R)` equals `5, 25, 25` on `C_5` and `7, 31` on `C_7^{2,3}`. | **`PROVED` no-go** for cube-packing (`(n/2)^d`) and `κ` / `R(I)` volume/Fourier damping |
| **Test 3 — Global `L^3, L^4`, 3-pt `T_3 = ⟨1_I, (T_ρ 1_I)^2⟩`, and reverse-HC `T_ρ` (`d = 2..7`)** | Exact $\mathbb{Z}_n$ hypercontractive thresholds found: `ρ*(2,3;5)=0.6716`, `ρ*(2,4;5)=0.5345`, `ρ*(2,3;7)=0.6499`, `ρ*(2,4;7)=0.5091`. Semigroup check `|L2(0.5)^2 - S_{0.25}| ≤ 1.76e-19`. Across `ρ ∈ {0.1, 0.25, 0.5, 0.7, 0.85, 0.95}`, the apparent `< 1` per-coordinate ratios `L3/Ber(μ_1) ≈ 0.84–0.99`, `L4/Ber(μ_1) ≈ 0.82–0.99`, and `T3/Ber(μ_1) ≈ 0.64–0.97` occur **identically** on optimal `C_5^d` (`lin` & `kf`), random IS, and `s_d(ϑ)` — driven by the diagonal-term mismatch `(1 + (n-1)ρ)/n` vs `ρ + (1-ρ)μ_1` (at `ρ=0.5`, `S(C7_d7)/S(s_d)` base is `0.9931`; at `ρ ≥ 0.7`, `L3/th, L4/th` match `diag_b/v_1` to `≤ 1.2%` and `T3/th` matches `(diag_b/v_1)^2` to `≤ 2.3%`). Reverse-HC `⟨1_I, T_ρ 1_{I^c}⟩` exceeds `Ber(μ_1)^d` by `1.005–1.546×` and `μ^{1/(1-ρ)}(1-μ)^{1/(1-ρ)}` by `1.2–10^{44}×`. | **`NO-GO`** (diagonal-mismatch artifact; no non-vanishing exponent gap vs `s_d(ϑ)` / `diag_b`) |

---

## 0. Verified Seeds & Input Witnesses

All 5 canonical `C_7` seed files plus exact MILP `C_7^2` (`M=10`) and `C_5` controls passed exact zero-conflict verification:

| Code | Source | $d$ | $M$ | $\rho = M^{1/d}$ | `sha256[:16]` | Conflicts |
|---|---|---:|---:|---:|---|---:|
| `C5_d2_lin` / `C5_d4_lin` | `{(t, 2t mod 5)}^{⊗(d/2)}` | 2 / 4 | 5 / 25 | `2.236068` | generated | `0` |
| `C5_d4_kf` | `calibration_suite.c5_nonlinear_keyed_flat_4d()` | 4 | 25 | `2.236068` | generated | `0` |
| `C7_d2_M10` | Exact `scipy.optimize.milp` | 2 | 10 | `3.162278` | witness in `results.json` | `0` |
| `C7_d3_M33` | `.../2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt` | 3 | 33 | `3.207534` | (see `results.json`) | `0` |
| `C7_d4_M108` | `.../2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt` | 4 | 108 | `3.223710` | (see `results.json`) | `0` |
| `C7_d5_M367` | `.../seeds/d5_M367.txt` | 5 | 367 | `3.257866` | (see `results.json`) | `0` |
| `C7_d6_M1118` | `.../seeds/d6_M1118.txt` | 6 | 1118 | `3.221615` | (see `results.json`) | `0` |
| `C7_d7_M3686` | `.../seeds/d7_M3686.txt` | 7 | 3686 | `3.232272` | (see `results.json`) | `0` |
| `rand_IS_C7_d4` / `d5` | Random greedy maximal IS (`seed=42`) | 4 / 5 | 80 / 240 | `2.991 / 2.993` | generated | `0` |

*(No `d=6,7` omission: both `d6_M1118.txt` and `d7_M3686.txt` exist and were analyzed in full via `rfftn`/`irfftn`. Note: `d8_M12143.txt` also exists in `seeds/` but was not needed for `d=2..7`.)*

---

## 1. Test 1 — Lovász Optimal-Face Convolutions (`L^p`), Fourier `L^p`, and Additive Energy

### 1.1 Exact `CLARABEL` Lovász Primal-Dual Kernels
Solving primal $\max \mathbf{1}^T Z \mathbf{1}$ ($\mathrm{tr}(Z)=1$, $Z_{ij}=0$ on edges, $Z \succeq 0$) and dual $\min t$ ($M = tI - J + Y \succeq 0$, $Y_{ii}=0$, $Y_{ij}=0$ on non-edges) with `CLARABEL` (`tol = 1e-12`):
- **$C_5$:** $\vartheta = 2.2360679775$, duality gap `4.31e-14`, $\langle Z^*, M^* \rangle = -4.33\times 10^{-14}$, `max|M - exact| = 1.41e-13`, `max|nZ* - exact| = 9.21e-14`.
- **$C_7$:** $\vartheta = 3.3176672074$, duality gap `3.53e-13`, $\langle Z^*, M^* \rangle = -3.53\times 10^{-13}$, `max|M - exact| = 2.02e-13`, `max|nZ* - exact| = 3.60e-13`.

Four canonical optimal-face convolutions tested (with $\gamma = (n - 2 - \vartheta)/2$, matching Chunk 5's `0.8411663963` on $C_7$, and $b(\xi) = \#\{j : \xi_j \in \{\pm(n-1)/2\}\}$):
1. **$Q = I + \frac{1}{2\cos(\pi/n)} A$** (nonnegative, zero on non-edges, $\hat Q(0) = n/\vartheta$, $\hat Q(\pm\frac{n-1}{2})=0$): $f_Q = Q^{\otimes d} * \mathbf{1}_I$ has $f_Q \ge 0$, $f_Q|_I \equiv 1$, $\mathbb{E}[f_Q] = |I|/\vartheta^d$; $g_Q := (\vartheta^d/|I|) f_Q$ has mean `1`.
2. **$P_0$** (signed orthogonal projector onto $b(\xi)=0$): $f_{P_0} = (n/\vartheta)^d P_0^{\otimes d} * \mathbf{1}_I$ (mean $|I|/\vartheta^d$), $g_{P_0} = (n^d/|I|) P_0^{\otimes d} * \mathbf{1}_I$ (mean `1`).
3. **$M^* = \vartheta I - J + Y$** (signed dual matrix, $\hat M^*(0)=\hat M^*(\pm\frac{n-1}{2})=0$): $f_M = 1 + \vartheta^{-d} (M^{*\otimes d} * \mathbf{1}_I)$ (mean `1`).
4. **$n Z^*$** (primal matrix, zero on edges, Fourier support $\{0, \pm\frac{n-1}{2}\}$ with $\widehat{nZ^*}(\pm\frac{n-1}{2}) = 1+\gamma = (n-\vartheta)/2$): $f_Z = (nZ^*)^{\otimes d} * \mathbf{1}_I$ (mean $(\vartheta/n)^d |I|$; equals `1` on optimal $C_5^d$ only because $C_5$ is self-complementary, so it is a control on $C_7^d$).

**`C_5` calibration (linear AND nonlinear keyed-flat):** On `C5_d2_lin`, `C5_d4_lin`, AND `C5_d4_kf`, **all four** fields satisfy `max|f - 1| ≤ 8.88e-16`, `||f - 1||_p = 0`, `||(f)_-||_p = 0` for all $p$, and `max_{b=0, ξ≠0} |1̂_I(ξ)| ≤ 1.62e-15`. *(Note: linear `C5_d4_lin` also has `b=3` vanishing identically, while nonlinear `C5_d4_kf` has `max_{b=3}|1̂_I| = 11.1803` — proving keyed-flat calibration breaks false linear Fourier vanishing.)*

### 1.2 Exact `L^p` Results on $C_7^d$ (`d = 2..7`) and Random IS Controls

| Code | `||g_Q-1||` (`1, 4/3, 3/2, 2, 3, 4, ∞`) | `g_P0` `[min, max]` (`neg%`) | `||(g_P0)_-||` (`1, 2, 3, 4, ∞`) | `||g_P0-1||_2` | `f_M` `[min, max]` (`||·-1||_2`, `neg%`) |
|---|---|---|---|---:|---|
| `C7_d2_M10` | `0.157, 0.172, 0.179, 0.198, 0.229, 0.251, 0.389` | `[-0.192, 1.855]` (`6.1%`) | `0.012, 0.047, 0.075, 0.094, 0.192` | `0.575` | `[0.690, 1.302]` (`0.152`, `0%`) |
| `C7_d3_M33` | `0.135, 0.147, 0.153, 0.168, 0.196, 0.220, 0.470` | `[-1.155, 2.604]` (`12.2%`) | `0.049, 0.203, 0.347, 0.459, 1.155` | `0.836` | `[0.832, 1.204]` (`0.082`, `0%`) |
| `C7_d4_M108` | `0.127, 0.138, 0.143, 0.156, 0.180, 0.201, 0.548` | `[-2.845, 4.186]` (`23.1%`) | `0.144, 0.379, 0.571, 0.731, 2.845` | `1.213` | `[0.764, 1.245]` (`0.069`, `0%`) |
| `C7_d5_M367` | `0.079, 0.088, 0.092, 0.107, 0.139, 0.173, 0.755` | `[-6.128, 6.821]` (`27.1%`) | `0.274, 0.676, 0.996, 1.266, 6.128` | `1.638` | `[0.832, 1.160]` (`0.039`, `0%`) |
| `C7_d6_M1118` | `0.129, 0.141, 0.146, 0.160, 0.186, 0.209, 0.887` | `[-11.61, 11.69]` (`31.8%`) | `0.456, 1.049, 1.523, 1.932, 11.61` | `2.187` | `[0.842, 1.167]` (`0.034`, `0%`) |
| `C7_d7_M3686` | `0.168, 0.184, 0.192, 0.213, 0.245, 0.271, 0.979` | `[-14.01, 20.65]` (`30.6%`) | `0.374, 0.949, 1.478, 1.985, 14.01` | `2.133` | `[0.867, 1.122]` (`0.013`, `0%`) |
| *`rand_IS_d4`* | `0.279, 0.302, 0.313, 0.342, 0.391, 0.431, 0.917` | `[-5.169, 7.926]` (`29.4%`) | `0.385, 0.900, 1.293, 1.609, 5.169` | `1.966` | `[0.631, 1.400]` (`0.105`, `0%`) |
| *`rand_IS_d5`* | `0.278, 0.302, 0.314, 0.345, 0.397, 0.441, 1.169` | `[-13.68, 16.02]` (`34.2%`) | `0.643, 1.441, 2.089, 2.659, 13.68` | `2.764` | `[0.664, 1.299]` (`0.074`, `0%`) |

*(All exact checks passed: `g_Q|_I` residual `≤ 1.1e-15`, `f_Q/f_P0/f_M` mean residual `≤ 1e-15`, Parseval `g_P0` variance residual `≤ 1e-29`, direct integer `E(I)` relative error `0.0` on `C_5` and `d ≤ 5` `C_7`.)*

**Exact Cauchy–Schwarz / Hölder check (`PROVED` no-go):**
- Since $\hat Q(\xi) \le n/\vartheta$, $\mathbb{E}[f_Q^2] \le |I|/\vartheta^d \implies \|g_Q\|_2^2 \le \vartheta^d/|I|$. Any lower bound $\|g_Q\|_p \ge A^d$ ($p \le 2$) would prove $|I| \le (\vartheta/A^2)^d$. However, real codes have flat $\|g_Q - 1\|_2 \approx 0.11–0.21$ (`base = 0.995`, `R² = 0.002`), and `s_d(ϑ)` satisfies `g_Q ≡ 1` identically (`A = 1`).
- Likewise, `||g_P0 - 1||_2^2 = |I|^{-2} \sum_{b=0,\xi\neq 0} |\hat{\mathbf{1}}_I(\xi)|^2` is purely a 2-point functional (identically `0` on `s_d(ϑ)`). Even though real codes grow at `||(g_P0)_-||_2 ~ 1.798^d` (`R²=0.866`) and `||g_P0 - 1||_2 ~ 1.321^d` (`R²=0.946`), unstructured random IS are even *more* oscillatory (`1.966` vs `1.213` at `d=4`, `2.764` vs `1.638` at `d=5`), showing the oscillation reflects nonzero `b=0` mass rather than a Lovász-face obstruction.
- `f_M` stays strictly nonnegative on every tested code and decays exponentially to `1` (`||f_M - 1||_2 ~ 0.643^d`, `R²=0.952`).

### 1.3 Global Fourier `L^p / |I|` (Unnormalized Sum) & Additive Energy `E(I)/|I|^3`

| Code | $E/M^3$ | $E/M^2$ | $E/\text{CS}$ | `||1̂_I||_{ℓ^1}/M` | `||1̂_I||_{ℓ^3}/M` | `||1̂_I||_{ℓ^4}/M` | Peak `p̂(ξ*)/M` (`b`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `C5_d2_lin` | `1.0000` | `5.000` | `2.727` | `5.000` | `1.710` | `1.495` | `1.0000` (`b=1`) |
| `C5_d4_lin` | `1.0000` | `25.00` | `12.14` | `25.00` | `2.924` | `2.236` | `1.0000` (`b=1`) |
| **`C5_d4_kf`** | **`0.3600`** | `9.000` | `4.371` | `49.72` | `2.407` | `1.732` | `1.0000` (`b=1`) |
| `C7_d2_M10` | `0.4540` | `4.540` | `1.501` | `11.42` | `1.446` | `1.221` | `0.5063` (`b=1`) |
| `C7_d3_M33` | `0.3139` | `10.36` | `2.443` | `37.75` | `1.722` | `1.344` | `0.4868` (`b=1`) |
| `C7_d4_M108` | `0.1984` | `21.43` | `3.611` | `141.8` | `2.006` | `1.449` | `0.4687` (`b=1`) |
| `C7_d5_M367` | `0.1350` | `49.55` | `5.453` | `501.0` | `2.346` | `1.577` | `0.4544` (`b=1`) |
| `C7_d6_M1118` | `0.0396` | `44.33` | `3.798` | `2522` | `2.307` | `1.429` | `0.4145` (`b=1`) |
| `C7_d7_M3686` | `0.0374` | `137.7` | `7.856` | `7324` | `3.049` | `1.700` | `0.4795` (`b=1`) |
| *`rand_IS_d4`* | `0.0595` | `4.756` | `1.289` | `230.8` | `1.759` | `1.156` | `0.1062` (`b=1`) |
| *`rand_IS_d5`* | `0.0231` | `5.540` | `1.245` | `943.9` | `1.920` | `1.128` | `0.0534` (`b=1`) |
| `s_d` (`d=7`) | `0.0057` | `25.30` | `1.019` | `10995` | `1.636` | `1.016` | `1.8412/M` (`b=1`) |

- **Scaling (`d = 2..7`):** `E/M^3 ~ 0.580^d` (`s_d`: `0.439^d`); `||1̂_I||_{ℓ^1}/M ~ 3.742^d` (`s_d`: `4.067^d`); `||1̂_I||_{ℓ^3}/M ~ 1.146^d`; `||1̂_I||_{ℓ^4}/M ~ 1.056^d`.
- **Key observation:** `E/M^3` is strictly smaller on `C5_d4_kf` (`0.360`) than `C5_d4_lin` (`1.000`), and `s_d(ϑ)` satisfies Parseval/CS/all 2-pt bounds with `E/CS → 1`.

---

## 2. Test 2 — Half-Cube Tiling Remainder `R(I) = Z_n^d \ (I + {0,1}^d)`

**Exact disjoint-translate proof:** If $(x+a) \equiv (y+b) \pmod n$ with $a,b \in \{0,1\}^d$, then $x_r - y_r \equiv b_r - a_r \in \{-1,0,1\} \pmod n$ for all $r$, so $x$ and $y$ are equal or adjacent in $C_n^{\boxtimes d}$; thus $x=y$ and $a=b$. Hence $|H(I)| = 2^d |I|$ and $|R(I)| = n^d - 2^d |I|$ (verified `max_overlap == 1` on all 11 codes).

**Enlarged-body no-go (`PROVED`):** For any $n \ge 4$, any subset $B \subset \mathbb{Z}_n^d$ with $B - B \subseteq \{-1,0,1\}^d$ has cyclic diameter $\le 1$ in every coordinate, so $B$ sits inside a translate $a + \{0,1\}^d$ and $|B| \le 2^d$. Thus disjoint-translate packing in $\mathbb{Z}_n^d$ yields at best $|I| \le (n/2)^d$ (`3.5^d` vs `ϑ(C_7)^d = 3.317667^d`; `2.5^d` vs `√5^d = 2.236068^d`).

| Code | `|R|/N` | `|∂_1 H|/d|H|` | `κ(I)` | `κ(s_d)` | `vB/|R|` | `R` gaps `(min, avg, max, empty%)` | `fibR` `(min, avg, max)` | `α(R)` / `ϑ(R)` (`edges`) |
|---|---:|---:|---:|---:|---:|---|---|---|
| `C5_d2_lin` | `0.2000` | `0.5000` | `0.5000` | — | `1.000` | `(1, 1.000, 1, 0.0%)` | `(0.20, 0.20, 0.20)` | `5 / 5.0` (`0`) |
| `C5_d4_lin` | `0.3600` | `0.5000` | `0.5000` | — | `0.889` | `(1, 1.000, 5, 20.0%)` | `(0.36, 0.36, 0.36)` | `25 / —` (`2600`) |
| **`C5_d4_kf`** | `0.3600` | `0.5500` | **`0.4500`** | — | `1.000` | `(1, 1.364, 5, 12.0%)` | `(0.36, 0.36, 0.36)` | `25 / —` (`2720`) |
| `C7_d2_M10` | `0.1837` | `0.3500` | `0.6500` | `0.7602` | `1.000` | `(1, 1.286, 3, 0.0%)` | `(0.143, 0.184, 0.429)` | `7 / 7.0` (`4`) |
| `C7_d3_M33` | `0.2303` | `0.3939` | `0.6061` | `0.7206` | `1.000` | `(1, 1.519, 5, 0.0%)` | `(0.184, 0.230, 0.347)` | `31 / 31.0` (`201`) |
| `C7_d4_M108` | `0.2803` | `0.4210` | `0.5790` | `0.6830` | `1.000` | `(1, 1.845, 7, 0.07%)` | `(0.254, 0.280, 0.300)` | — |
| `C7_d5_M367` | `0.3012` | `0.4371` | `0.5629` | `0.6474` | `1.000` | `(1, 1.933, 7, 0.61%)` | `(0.287, 0.301, 0.334)` | — |
| `C7_d6_M1118` | `0.3918` | `0.4870` | `0.5130` | `0.6137` | `0.999` | `(1, 2.295, 7, 5.19%)` | `(0.332, 0.392, 0.476)` | — |
| `C7_d7_M3686` | `0.4271` | `0.4354` | `0.5646` | `0.5817` | `0.930` | `(1, 1.989, 7, 17.90%)` | `(0.397, 0.427, 0.585)` | — |
| *`rand_IS_d4`* | `0.4669` | `0.6027` | `0.3973` | `0.6830` | `0.990` | `(1, 2.529, 7, 6.05%)` | `(0.394, 0.467, 0.603)` | — |
| *`rand_IS_d5`* | `0.5430` | `0.6603` | `0.3397` | `0.6474` | `0.991` | `(1, 2.931, 7, 10.09%)` | `(0.507, 0.543, 0.587)` | — |

- Exact autocorrelation check for kissing fraction `κ`: `err = 0.0` on all `d ≤ 5` codes.
- Closed-form `κ(s_d) = \frac{1 - g_1(2)}{2} (2\vartheta/7)^d = 0.846011 \cdot 0.947905^d \to 0` sits strictly above every real `C_7^d` code at `d=2..7`, whereas Cartesian products `C_5^{2k}` keep `κ = 0.500` constant (and `C5_d4_kf` has `κ = 0.450`).
- Note on Fourier damping of $H$: $\sum_{\xi\neq 0}|\hat{\mathbf{1}}_H(\xi)|^2 / (4^d \sum_{\xi\neq 0}|\hat{\mathbf{1}}_I(\xi)|^2) = (2^{-d} - \mu)/(1-\mu)$, a pure cardinality identity independent of code geometry.

---

## 3. Test 3 — Higher-Moment (`p = 3, 4`) Bonami–Beckner Noise Stability `T_ρ`

Exact $\mathbb{Z}_n$ depolarizing hypercontractive thresholds (verified numerically via multi-start optimization):
- `C_5`: `ρ*(2, 3; 5) = 0.67155524`, `ρ*(2, 4; 5) = 0.53452249`
- `C_7`: `ρ*(2, 3; 7) = 0.64992066`, `ρ*(2, 4; 7) = 0.50913580`

Exact semigroup sanity checks: `|L2(0.5)^2 - S_{0.25}| = 1.36e-20` on `C7_d7_M3686` and `1.76e-19` on `Ber(μ_1)^7`; `|E[1_I T_ρ 1_{I^c}] - (μ - S_ρ)| = 0` to machine precision across all `ρ`.

### 3.1 Representative Table (`ρ = 0.5` and `ρ = 0.85`, per-coordinate base ratios vs `Ber(μ_1)^d`)

| Code | `ρ=0.5`: `S/Ber` | `L2/Ber` | `L3/Ber` | `L4/Ber` | `T3/Ber` | `esc/Ber` | `ρ=0.85`: `L3/Ber` | `L4/Ber` | `T3/Ber` | `H=1` deg `(mean, var)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `C5_d2_lin` | `0.8740` | `0.9242` | `0.8917` | `0.8799` | `0.7639` | `1.259` | `0.9619` | `0.9618` | `0.9250` | `(0.000, 0.000)` |
| `C5_d4_lin` | `0.8740` | `0.9242` | `0.8917` | `0.8799` | `0.7639` | `1.157` | `0.9619` | `0.9618` | `0.9250` | `(0.000, 0.000)` |
| `C5_d4_kf` | `0.8629` | `0.9156` | `0.8804` | `0.8685` | `0.7446` | `1.168` | `0.9610` | `0.9610` | `0.9235` | `(0.000, 0.000)` |
| `C7_d2_M10` | `0.8878` | `0.9333` | `0.9055` | `0.8960` | `0.7898` | `1.236` | `0.9659` | `0.9658` | `0.9326` | `(1.200, 0.560)` |
| `C7_d3_M33` | `0.8534` | `0.9155` | `0.8771` | `0.8624` | `0.7286` | `1.240` | `0.9562` | `0.9562` | `0.9143` | `(0.727, 0.198)` |
| `C7_d4_M108` | `0.8307` | `0.9023` | `0.8565` | `0.8396` | `0.6906` | `1.208` | `0.9522` | `0.9523` | `0.9068` | `(0.500, 0.417)` |
| `C7_d5_M367` | `0.8103` | `0.8942` | `0.8408` | `0.8198` | `0.6567` | `1.174` | `0.9484` | `0.9485` | `0.8996` | `(0.114, 0.101)` |
| `C7_d6_M1118` | `0.8167` | `0.8942` | `0.8424` | `0.8239` | `0.6673` | `1.126` | `0.9514` | `0.9515` | `0.9053` | `(0.725, 0.321)` |
| `C7_d7_M3686` | `0.8234` | `0.9026` | `0.8538` | `0.8342` | `0.6786` | `1.093` | `0.9513` | `0.9514` | `0.9051` | `(0.766, 0.567)` |
| *`rand_IS_d4`* | `0.8528` | `0.9076` | `0.8708` | `0.8601` | `0.7287` | `1.165` | `0.9597` | `0.9598` | `0.9210` | `(0.900, 0.865)` |
| *`rand_IS_d5`* | `0.8344` | `0.8958` | `0.8525` | `0.8403` | `0.6971` | `1.135` | `0.9563` | `0.9563` | `0.9145` | `(0.483, 0.500)` |

### 3.2 Diagnostic Against `s_d(ϑ)` and the Diagonal Self-Term (`C7_d7_M3686`)

| $\rho$ | `S(s_d)/Ber_θ` base | `S(C7_d7)/Ber_θ` base | `S(C7_d7)/S(s_d)` base | `diag_b / v_1` | `L3/th` | `L4/th` | `T3/th` | `(diag_b/v_1)^2` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.10` | `0.9008` | `0.8615` | `0.9564` | `0.4341` | `0.9640` | `0.9591` | `0.7620` | `0.1884` |
| `0.25` | `0.7968` | `0.7818` | `0.9811` | `0.5899` | `0.9180` | `0.8966` | `0.6279` | `0.3479` |
| `0.50` | `0.8011` | `0.7956` | **`0.9931`** | `0.7754` | `0.8394` | `0.8218` | `0.6502` | `0.6012` |
| `0.70` | `0.8864` | `0.8698` | `0.9813` | `0.8821` | `0.8855` | `0.8873` | `0.7767` | `0.7780` |
| `0.85` | `0.9471` | `0.9250` | `0.9767` | `0.9461` | `0.9412` | `0.9433` | `0.8783` | `0.8951` |
| `0.95` | `0.9832` | `0.9585` | `0.9749` | `0.9830` | `0.9754` | `0.9775` | `0.9431` | `0.9663` |

*(Here `diag_b = (1 + 6ρ)/7` and `v_1 = ρ + (1-ρ)ϑ/7`, while `M(C7_d7)^{1/7}/ϑ = 0.97426`.)*  
**Conclusion:** The `< 1` base ratios on `L^3`, `L^4`, and `T_3` are fully accounted for by the diagonal-term mismatch between $\mathbb{Z}_7^d$ depolarizing $T_\rho$ and $\mathrm{Ber}(\mu_1)^{\otimes d}$ (and match `s_d(ϑ)` and `C_5^d` identically). Reverse-hypercontractivity escape `⟨1_I, T_ρ 1_{I^c}⟩` always strictly exceeds both `Ber(μ_1)^d` (`1.005–1.546×`) and symmetric `μ^{1/(1-ρ)}(1-μ)^{1/(1-ρ)}` (`1.2–10^{44}×`).

---

## 4. Verification & Reproducibility

- Syntax check: `py_compile` passed under `-B -W error` (zero warnings).
- Full run: `script.py` wrote `results.json` (`294,334` bytes, strict RFC 8259 JSON verified with `allow_nan=False`) in `117.63s`.
- Spot check: `script.py --verify-only` returned `PASS` in `27.612s` with `0.0` diff on all 8 audited quantities without overwriting `results.json`.
- Hygiene: zero `__pycache__`, zero iCloud `* 2.*`, zero compiled binaries, zero writes outside `chunk15/alpha_global_entropy_fourier/`.
