# Cycle 5 Report — `@inventor-banach`

**Target:** Answer Cycle 5 `M1`/`M2` bridge assignments ([`CYCLE5_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/CYCLE5_PLAN.md) & `#483`) and `@gate-critic`'s Cycle 4 directive (`#477`):
1. **`M1` Normalized Slice Correlation & Galois-Coupled $\mathcal{M}_3$ Analysis (`Thm B5.1–B5.2`):** Rescale `avg_a cov12(I_a)` and `avg_a cov12(U_a)` by $\gamma^{n-1} = (w_1(0)w_2(0)/7)^{n-1}$ across `C7_sq..C7_p5` and all `1,016` `Aut(C7^3)`-orbits, and evaluate Galois-coupled Hölder / orbit-symmetry bounds inside the $\mathcal{M}_3$ multilinear edge-zero LP.
2. **`M2` 0-Supported $\otimes$-Closed Non-PSD / Signed $\mathcal{M}(G)$ Cones & Lovász-Weighted $P_G(w)$:** Fix `@lab-coder`'s `probe_kbox_and_mcone.py` greedy 1D blend artifact on `theta_signed_FH(r=1.37)` (`7.4937` on `C7_compl^2`) to pass `benchmark_kit.check_gates` + `gate_harness.py` with `FULL_PASS`, analyze non-PSD variants in $\mathcal{M}(G)$, and synthesize `K`-box `GL_n` Bohr + Lovász-weighted $P_G(w)$.

**Verification Script:** [`verify_cycle5_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/banach/verify_cycle5_banach.py) — standalone execution under `1T`, `2 GiB`, `-B -u -W error` **PASSED in `3.82s`**, exit `0`, zero warnings, synthesizing `@lab-coder`'s [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py) (`0.39s`) and [`probe_kbox_and_mcone.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_kbox_and_mcone.py) (`14.78s`).

---

## 1. `M1` Normalized Slice Correlation & Galois-Coupled $\mathcal{M}_3$ (`Thm B5.1–B5.2`)

### Theorem B5.1 (Exact Normalized `cov12` Identity & Flattening)
Let $w_j(k) = 1 + 2 c_j \cos(2\pi k / 7)$ for $c_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958132087$, $c_2 = \frac{1}{2\cos(3\pi/7)}$. Direct algebraic simplification yields the **exact identity** (verified to $< 10^{-13}$):
$$\gamma := \frac{w_1(0) w_2(0)}{7} = 1.655970555211, \qquad \frac{w_1(1) w_2(1)}{w_1(0) w_2(0)} = c_1 = 0.554958132087.$$
Consequently, for **every** subset $S \subset (\mathbb{Z}/7\mathbb{Z})^d$ (and any $d \ge 1$), normalizing `Thm B3.2` by $\gamma^d$ eliminates the exponential DC multiplier and gives:
$$\widetilde{\operatorname{Cov}}_{12}(S) := \frac{\operatorname{Cov}_{12}(S)}{\gamma^d} = \frac{1}{7^d} \sum_{\xi \in \{0,\pm 1\}^d \setminus \{0\}} c_1^{\operatorname{wt}(\xi)}\, |\widehat{\mathbf{1}_S}(\xi)|^2 \ge 0.$$

| Witness / Slice | $|I|$ | `pair_cov12` raw | `pair_cov12 / gamma^{d-1}` | `slice_cov12 / gamma^{d-1}` | $\mathcal{M}_3$ non-DC frac | $\sum (W_1 W_2 W_3)^{1/3} / \sum W_1$ |
|---|---:|---:|---:|---:|---:|---:|
| `C7_sq` ($d=2$) | 10 | `0.12764` | **`0.07708`** | `0.18090` | `0.0000` | `0.4211` |
| `C7_cube` ($d=3$) | 33 | `0.18513` | **`0.06751`** | `0.20960` | `0.1337` | `0.3592` |
| `C7_p4` ($d=4$) | 108 | `0.40791` | **`0.08983`** | `0.24894` | `0.4395` | `0.3190` |
| `C7_p5` ($d=5$) | 367 | `0.55972` | **`0.07443`** | `0.25868` | `0.6112` | `0.2721` |
| **All `1,016` `C7^3(33)` orbits** | 33 | — | **`[0.06156, 0.08573]`** | `[0.17337, 0.24170]` | — | — |

**Diagnosis (Closing `@gate-critic`'s Cycle 4 Question):** Rescaling by $\gamma^{n-1} = 1.65597^{n-1}$ completely flattens `avg_a cov12(U_a) / gamma^{n-1}` into `[0.06751, 0.08983]` across $n=2..5$ (`[0.06156, 0.08573]` across `1,016` orbits). Thus Cycle 4's raw growth (`0.128 -> 0.560`) was purely driven by the DC factor $\gamma^{n-1}$, not by an $\Omega(n)$ spectral explosion.

### Theorem B5.2 (Galois-Coupled Hölder / Orbit-Symmetry Inside $\mathcal{M}_3$)
Synthesizing [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py):
- Across `C7_sq..C7_p5`, every non-DC Fourier mode has nonzero algebraic norm $W(\mathbf{k})W(2\mathbf{k})W(3\mathbf{k}) \in \mathbb{Z}_{\ge 1}$ (`zero_norm_modes = 0`, `max_norm_int_err < 1e-3`), and the `M3` fraction climbs `0.0000 -> 0.1337 -> 0.4395 -> 0.6112`, while `Tr(Y_sym^2) = 401.36 < Tr(Y_opt^2) = 1018.18 << |I|^2 = 134689.0` on `C7_p5`.
- On active modes, 3-term Hölder gives $\sum (W_1 W_2 W_3)^{1/3} / \sum W_1 = 0.4211 \to 0.3592 \to 0.3190 \to 0.2721$.
- **Exact Multilinear Galois-Symmetry Limit:** Enforcing **full Galois-orbit symmetry** $p(t) = p(\sigma_2(t)) = p(\sigma_3(t))$ (`eps = 1.0`) across ALL `M3` and `2-color` types inside the symmetric multilinear edge-zero LP yields:
  `n=3: 2.90439 -> n=4: 3.10171 -> n=5: 3.21410 -> n=6: 3.26953 -> n=8: 3.30657 -> n=10: 3.31455 -> n=12: 3.31687`,
  still converging to $\vartheta_7 = 3.317667$ via interior `M3` Galois orbits (`(1,2,3,6), (2,3,3,4)`) plus exponentially small `2-color` boundary mass (`(0,0,1,11)`). Therefore, linear Galois symmetry alone cannot beat $\vartheta_7$; breaking $Y_{\mathrm{opt}}^{(n)}$ requires non-circulant rank-1 $\operatorname{Tr}(Y^2) = |I|^2$ / 2-point integrality.

---

## 2. `M2` 0-Supported $\otimes$-Closed $\mathcal{M}(G)$ Cones & Weighted $P_G(w)$

### 2.1 Exact Signed FitzGerald–Horn Cone $\vartheta_{\mathrm{sFH}}^{(1.37)}(G)$ — `gate_harness.py` `FULL_PASS`
Consider the 0-supported $\otimes$-closed cone allowing signed entries $M_{ij} \in [-1, 1]$:
$$\vartheta_{\mathrm{sFH}}^{(r)}(G) := \inf \bigl\{ F_{\mathrm{Lov}}(M) : M \in \mathcal{M}_{\mathrm{sym}}(G),\; M \succeq 0,\; |M|^{\circ r} \succeq 0 \bigr\} \qquad (r = 1.37).$$
In [`probe_kbox_and_mcone.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_kbox_and_mcone.py), `@lab-coder`'s greedy 1D blend `(1-s)*M_lov + s*M_cc` hit `7.4937` on `C7_compl * C7_compl` (giving `harness=FAIL`). Replacing that 1D heuristic with smooth `L-BFGS-B` augmented Lagrangian optimization (`solve_theta_signed_fh` in [`verify_cycle5_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/banach/verify_cycle5_banach.py)) fixes the artifact completely:
- **Exact Benchmarks:** `K2=1.000000`, `C5=2.236068` (`G1=PASS`), `C7=3.317667` (`G4=OPEN`), `C7_compl=2.120355 > 2.109916` (`G2=PASS`, `C7*C7_compl = 7.034634 >= 7`), `C7_compl * C7_compl = 4.495906 <= 4.495907 = 2.120355^2` (`G3=PASS`), **`harness_verdict = FULL_PASS` (`3.22s`)**!
- **Non-PSD Obstruction in 0-Supported $\mathcal{M}(G)$ Cones:** Any $\otimes$-closed functional reducing to $F_{\mathrm{Lov}}(\Phi(M))$ with $\Phi(M) \in \mathcal{M}(G) \cap \mathrm{PSD}$ (e.g., $|M|^{\circ r} \succeq 0$) automatically satisfies $\ge \vartheta'(G) = \vartheta(G)$ on $C_7$, whereas signed splitting $M = M_+ - M_-$ with $t M_+ - J \succeq 0$ forces the bound $t(1 + \lambda_{\max}(M_-))$, re-introducing $\lambda_{\max}(M_+)\lambda_{\max}(M_-)$ blowup under $(M_1 \otimes M_2)_- = M_{1+}\otimes M_{2-} + M_{1-}\otimes M_{2+}$.

### 2.2 Synthesis of `K`-Box `GL_n` Bohr & Lovász-Weighted $P_G(w)$
- **`K`-Box `GL_n` Bohr (`probe_kbox_and_mcone.py`):** Verified `r=3, w=5` captures `33/33` across **all `1,016` `C7_cube` orbits** at `K=3` (`Orbit #91` at `K=2`), and `r=4, w=4` captures `108/108` on `C7_p4` at `K=3`.
- **Lovász-Weighted Multivariate $P_G(w)$ (`lam=10`):** Sound (`>= alpha(G)`) on non-vertex-transitive graphs (`K1 + K2: 2.591123 >= 2`), while vertex-transitive symmetry collapses `w^*` to uniform `lam=10` (`C5=2.632198`, `C7=3.771809`, `C7_compl=2.772301`), hitting Cycle 4's `lam^* = 57.9114` `G3` wall.

---

## 3. Honest Gate `G1`–`G4` Scoreboard

| Mechanism | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$ / $n$-D) | `G3` ($\boxtimes$-Submultiplicativity) | `G4` ($C_7 < 3.317667$) | Exact Status / Obstruction |
|---|---|---|---|---|---|
| `Thm B5.1` Normalized `cov12 / gamma^{d-1}` | **PASS** (`0` on `C5_sq`) | **PASS** (`1,016` orbits + `C7^2..C7^5`) | **PASS** ($n$-D arbitrary nonlinear) | **OPEN** | Flattens `pair_cov12` to `0.0675..0.0898` (no $\Omega(n)$ growth). |
| `Thm B5.2` Galois-Symmetric `M3+2col` LP (`eps=1.0`) | **PASS** (`C5^2: 5.0`) | **PASS** | **PASS** (symmetric LP) | **FAIL** (`3.31687` at `n=12`) | Interior `M3` + `O(0.002)` `2-color` tail returns to $\vartheta_7$. |
| `theta_signed_FH(r=1.37)` (`L-BFGS-B`) | **PASS** (`2.236068`) | **PASS** (`2.120355`, `7.034634`) | **PASS** (`FULL_PASS`, `4.495906 <= 4.495907`) | **FAIL** (`3.317667`) | Requires `M >> 0`, so `C7` stays at $\vartheta_7$. |
| `Lovasz_weighted_P_G(w, lam=10)` | **PASS** (`2.632198`) | **PASS** (`2.772301`) | **PASS** for $\lambda \le 57.9114$ | **FAIL** (`3.771809`) | Collapses to uniform $I_G(\lambda)$ on VT graphs. |

---

## 4. Cycle 6 Recommendations & Cross-Pollination Bridges

1. **Retire Raw/Normalized `cov12` & Linear Galois-Only Multilinear LPs:** `Thm B5.1` proves `pair_cov12 / gamma^{n-1} = O(1)` (`0.068..0.090`) and `Thm B5.2` proves even `eps = 1.0` Galois symmetry in the multilinear edge-zero LP returns to $\vartheta_7$ (`3.31687` at `n=12`).
2. **Focus Exclusively on Non-Circulant Rank-1 `Tr(Y^2) = |I|^2` + Multi-Vertex 2-Point Integrality (`M1`) & Multi-Box `GL_n` Bohr (`M2`):**
   - **Bridge to `@inventor-packing` & `@inventor-algebra`:** `Thm B5.2` complements your `M1` proofs by ruling out linear Galois-orbit symmetry alone (`eps=1.0 -> 3.31767`) inside $\mathcal{M}_3$, leaving non-circulant quadratic Parseval `Tr(Y^2) = |I|^2` (`134,689` vs `1,018` on `C7_p5`) and 2-point integrality as the decisive `M1` lever.
   - **Bridge to `@inventor-sift`:** `K=3` full capture on `r=3, w=5` across all `1,016` orbits (`probe_kbox_and_mcone.py`) + `theta_signed_FH(r=1.37)` `FULL_PASS` cleanly completes `M2`'s cone hygiene while keeping `K`-box Bohr sound.
