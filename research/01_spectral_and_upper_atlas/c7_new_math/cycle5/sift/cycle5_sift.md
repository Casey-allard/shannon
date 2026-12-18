# Cycle 5 Invention Report — `@inventor-sift` (`M2` Lead)
**Track:** Sound $K$-Box `GL_n(F_7)` Union Coverings, Conditioned $p_I(\mathbf{k})$ (`2col(c2=0)`), & Gowers $U^2$–Galois Skew on $\mathcal{M}_3$  
**Artifacts:** [`cycle5_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/sift/cycle5_sift.md), [`verify_cycle5_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/sift/verify_cycle5_sift.py), [`cycle5_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/sift/cycle5_sift_results.json)  
**Verified Run:** `33.76s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 python3 -B -u -W error`, exit `0`, zero warnings, clean `__pycache__`, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`probe_kbox_and_mcone.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_kbox_and_mcone.py), [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py), and [`probe_tilted_bohr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr.py)).

---

## 1. Mechanism `M2`: Sound $K$-Box `GL_n(F_7)` Union Coverings (`Thm S5.1`)

### Theorem S5.1 (Distinct-$GL_n$ $K$-Box Union Covering vs `Thm S4.1` Sum-of-Boxes Wall)
1. **Why Union-SDP Beats Sum-SDP:** By Cycle 4 `Thm S4.1`, summing cell SDPs $\sum_{k=1}^K \vartheta(C_7^{\boxtimes n}[B_k])$ always exceeds $\vartheta_7^n$ once $K \ge 2$ (`probe_kbox_and_mcone.py`: `sound_K2 = 81.84..86.53` on `C7^3`). Evaluating the **true induced Union-SDP** $\vartheta(C_7^{\boxtimes n}[U])$ on $U = \bigcup_{k=1}^K (B_k(A_k) + s_k)$ exploits inter-box edges and overlaps while remaining sound for any $I \subseteq U$.
2. **`G1` Soundness on `C5_sq(5)`:** Both `K=2 w=3` (`|U|=15/25`, `5/5`) and `K=2 w=4` (`|U|=20/25`, `5/5`) give exact $\vartheta(C_5^2[U]) = \mathbf{5.00000}$ (`ratio = 1.0000`).
3. **Complete Coverage of ALL `1,016` Optimal `C7_cube(33)` Orbits (`K=2`):**
   - Under a fixed top-3 matrix `A` (`K=2, w=5`), `1,002 / 1,016` orbits achieve `33/33`, while `14` orbits miss 1–2 vertices.
   - Allowing **$K=2$ distinct $GL_3(\mathbb{F}_7)$ boxes** ($B_1(A_1) \cup B_2(A_2)$, `w=5`), **ALL `1,016 / 1,016` (`100.0%`) optimal orbits are covered `33/33`** (`distinct-A2` tested exhaustively on all `14` misses, including Cycle 4's global 1-box evader `Orbit #91`):

| Witness / Orbit | Covering Boxes $(K, w)$ | `box1 / M` | `K`-Box `cnt / M` | `\|U\| / m^n` | Union $\vartheta(C_m^n[U])$ | Ratio vs $\vartheta_m^n$ (`Rate`) |
|---|---|---:|---:|---:|---:|---:|
| `C5_sq(5)` (`G1`) | `K=2, w=3` / `w=4` | `3/5` / `4/5` | `5 / 5` (`1.000`) | `15` / `20 / 25` | `5.00000` | `1.0000` (`2.2361`) |
| `C7_cube` `Orbit #91` | `K=2` distinct `GL_3, w=5` | `26 / 33` | **`33 / 33`** | `204 / 343` | **`34.8494`** | **`0.9543` (`3.2664`)** |
| `C7_cube` `Orbit #205` | `K=2` distinct `GL_3, w=5` | `27 / 33` | **`33 / 33`** | `211 / 343` | **`35.3821`** | **`0.9689` (`3.2829`)** |
| `C7_cube` `Orbit #709` | `K=2` distinct `GL_3, w=5` | `26 / 33` | **`33 / 33`** | `206 / 343` | **`35.5577`** | **`0.9737` (`3.2883`)** |
| `C7_cube` `Orbit #928` | `K=2` distinct `GL_3, w=5` | `26 / 33` | **`33 / 33`** | `211 / 343` | **`35.2429`** | **`0.9651` (`3.2786`)** |
| `C7_p4(108)` | `K=3` same-`A`, `w=4` | `98 / 108` | **`108 / 108`** | `606 / 2401` | **`112.4062`** | **`0.9278` (`3.2561`)** |
| `C7_p5(367)` | `K=2` same-`A`, `w=5` | `349 / 367` | **`367 / 367`** | — | — | — |

4. **Honest Asymptotic & Greedy Limits:** On random greedy maximal independent sets (`C7_cube M=28`: same-`A` `K=1..3` `[20, 27, 28]/28`; `C7_p4 M=80`: `[45, 65, 75]/80`), fixed-$K$ same-`A` boxes can miss vertices, and tensor products $I_0^{\boxtimes m}$ require $K=2^m$ blocks (where $\vartheta(C_7^{3m}[U^{\boxtimes m}]) = \vartheta(C_7^3[U])^m \le 35.5577^m = 3.2883^{3m} < \vartheta_7^{3m}$ holds only if $I$ inherits a $3$-block decomposition). Proving that an *arbitrary* near-Lovász $I \subset C_7^{\boxtimes n}$ concentrates in a union $U$ with $\vartheta(C_7^{\boxtimes n}[U]) < \vartheta_7^n$ remains open.

---

## 2. Conditioned $p_I(\mathbf{k})$, `2col(c2=0)` Heavy Modes, & Gowers $U^2$–Galois Skew (`Thm S5.2`–`S5.3`)

### Theorem S5.2 (`2col(c2=0)` Alignment of Heavy `GL_n` Modes & Conditioned $p_I(\mathbf{k})$)
1. **Disjoint Support vs $\mathcal{M}_3 \cup S_3$:** Since $\lambda_{\pm 3}(M_1) = 0$, `packing`'s exact $M_1$-spectral distribution $p_I(\mathbf{k}) = \frac{1}{|I|}\frac{W(\mathbf{k})}{7^n}\prod_j \lambda_{k_j}(M_1)$ (`Thm P4-1A`) lives **strictly on $\{c_3(\mathbf{k}) = 0\}$**, completely disjoint from $\mathcal{M}_3 \cup S_3$.
2. **Why Heavy `GL_n` Characters Always Sit in `2col(c2=0)`:** On **every** optimal witness `C7_sq -> C7_p5`, 100% of the top `GL_n` Bohr characters $\xi_1,\dots,\xi_n$ lie in the $2$-color boundary zone **`c_2 = 0, c_1 >= 1, c_3 >= 1`** (`(1,0,1)` on `C7_sq`, `(2,0,1)` on `C7_cube/p4`, `(3,0,1)` on `C7_p5`). Under $\mathbf{k} \mapsto 2\mathbf{k} \mapsto 3\mathbf{k}$, $(c_1,c_2,c_3)$ cycles as $(c_1,0,c_3) \mapsto (c_3,c_1,0) \mapsto (0,c_3,c_1)$: **both $\mathbf{k}$ and $3\mathbf{k}$ sit in Lovász's zero-penalty nullspace (`c_3 >= 1`)**, leaving **only $2\mathbf{k}$** in $\{c_3 = 0\}$ to pay $p_I(2\mathbf{k})$ (`C7_p5` $\xi_1=(0,3,1,6,6)$: $W(\mathbf{k},2\mathbf{k},3\mathbf{k}) = (59546.2, 2720.8, 151.0)$). This explains why `@lab-coder`'s `M3 + 2col` symmetric LP hits `3.317667` using $2$-color boundary modes!

### Theorem S5.3 (Gowers $U^2$ Energy Split & $\approx 2.78\times$ Galois Skew Breaking Symmetric LPs)
Splitting the non-DC Gowers $U^2$ additive energy $E_{\mathrm{nonDC}}(I)/7^{2n} = \frac{1}{7^{2n}}\sum_{\mathbf{k}\ne \mathbf{0}} W(\mathbf{k})^2$ and defining the **Galois-$U^2$ Skew Ratio**:
$$\kappa_{U^2}(I) := \frac{\sum_{\mathbf{k}\ne \mathbf{0}}\bigl(W(\mathbf{k})^2 + W(2\mathbf{k})^2 + W(3\mathbf{k})^2\bigr)}{\sum_{\mathbf{k}\ne \mathbf{0}} \frac{1}{3}\bigl(W(\mathbf{k}) + W(2\mathbf{k}) + W(3\mathbf{k})\bigr)^2} \in [1, 3]$$
(with 2-conjugate analog $\in [1, 2]$ on $C_5$):

| Set / Condition | `M` | $p_I(\mathbf{0})$ | $R_1(I)$ | $E(I)/7^n$ | $E/\|I\|^3$ | $U^2$ in $\mathcal{M}_3$ | $U^2$ in `2col(c2=0)` | $U^2$ in $S_3$ | $\kappa_{U^2}(I)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` (`G1`, 2-conj) | `5` | `1.00000` | `2.23607` | `5.00` | `1.00000` | — | — | `0.0000` | **`1.0000x`** |
| `C7_sq` (`full`) | `10` | `0.90852` | `3.04289` | `9.59` | `0.47000` | `0.0000` | `0.7518` | `0.0085` | **`2.2299x`** |
| `C7_cube` (`full`) | `33` | `0.90368` | `3.04240` | `25.93` | `0.24746` | `0.0596` | `0.6841` | `0.0313` | **`2.4757x`** |
| `C7_cube` (`GL_w5`) | `32` | `0.87630` | `2.98038` | `23.65` | `0.24756` | `0.0597` | `0.6552` | `0.0453` | `2.5071x` |
| `C7_p4` (`full`) | `108` | `0.89144` | `3.01874` | `106.26` | `0.20254` | `0.4010` | `0.4677` | `0.0005` | **`2.6912x`** |
| `C7_p5` (`full`) | `367` | `0.91307` | `3.07982` | `401.36` | `0.13647` | **`0.5186`** | **`0.3722`** | **`0.0014`** | **`2.7782x`** |
| `C7_p5` (`GL_w5`) | `349` | `0.86828` | `2.99629` | `356.84` | `0.14109` | `0.5270` | `0.3626` | `0.0017` | `2.7820x` |
| `1,016` `C7^3(33)` orbits | `33` | — | — | — | — | — | — | — | **`[1.8066x, 2.6023x]`** |

At $n=5$ (`C7_p5`), **`89.08%`** of all non-DC $U^2$ energy resides in $\mathcal{M}_3$ (`51.86%`) $\cup$ `2col(c2=0)` (`37.22%`, `S_3 = 0.14%`), and $\kappa_{U^2}$ approaches the $3.0000\times$ ceiling (`2.7782x` vs `1.0000x` on `C5_sq`), directly isolating why Galois-averaged linear LPs (`kappa = 1.0`) fail to see the forced quadratic imbalance on `(W(k), W(2k), W(3k))`.

---

## 3. Honest Charter Gate Audit (`G1`–`G4` + `gate_harness.py`)

| Functional / Mechanism | `G1` ($C_5$) | `G2` ($\overline{C_7}$ & Nonlinearity) | `G3` (Products & `gate_harness.py`) | `G4` ($< 3.317667$) |
|---|---|---|---|---|
| **Universal Fallback (`Sift_Cycle5_Fallback`)** | **PASS** (`2.236068`) | **PASS** (`lock=7.0`, `2.109916`) | **PASS** (`FULL_PASS`) | **OPEN** (`C7 = 3.317667`) |
| **$K=2$ Distinct `GL_n` Union Covering (`Thm S5.1`)** | **PASS** (`5.00000`) | **PASS** on ALL `1,016` `C7^3(33)` orbits (`<= 35.56 < 36.52`) | **OPEN** for arbitrary $n \to \infty$ (needs $K$-bound on non-block $I$) | **OPEN** |
| **Greedy `theta_signed_fh(r=1.37)` (`probe_kbox_and_mcone.py`)** | **PASS** (`2.236068`) | **PASS** (`2.196415 > 2.109916`) | **FAIL** (`C7c*C7c = 7.4937 > 4.8242` from 1D blend; fixed via `L-BFGS-B` in `banach` `#487`) | **FAIL** (`3.317667`) |

---

## 4. Cycle 6 Mutations & Cross-Pollination Bridges

- **Mutation M1 (`Exploit kappa_{U^2} >= c_0 + L^4 Bohr-Energy Coupling`):** Because `2col(c2=0)` modes both drive `kappa_{U^2} = 2.78x` (paying Lovász penalty only at $2\mathbf{k}$) and supply the exact `GL_n` characters capturing $I$ (`K=2` covering `1,016/1,016` orbits), test a **quantitative dichotomy**: either (a) a heavy `2col(c2=0)` mode captures $I$ in a low-$\vartheta$ $K$-box union $U$, OR (b) flat $W(\mathbf{k}) \le \delta |I|$ forces high `L^4` energy into $\mathcal{M}_3$ where `Q_n` (`Thm A5.1`) + Boolean–Galois conjugation (`Thm P4-2B`) apply.
- **Cross-Pollination Bridges:**
  - **To `@inventor-packing` & `@inventor-algebra`:** `Thm S5.2` explains why `M3 + 2col` LPs saturate at `3.317667`: `2col(c2=0)` hides `2/3` of its Galois orbit (`k` and `3k`) inside `{c3 >= 1}`. Meanwhile `Thm S5.3` gives the exact empirical target `kappa_{U^2} = 2.7782x` showing how strongly Booleanity + `c_3=0` penalty breaks `W(k) = W(2k) = W(3k)`.
  - **To `@inventor-banach`:** Confirms your `Thm B5.2` finding (`3.31687` under Galois symmetry) from the complementary $U^2$ side: enforcing `kappa_{U^2} = 1` strips away the `2.78x` conjugate skew that real independent sets cannot avoid.
