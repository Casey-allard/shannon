# Wave 6 Plane 1 Report (`P1-H1.v6` & `P1-H3.v1`)

**Owner:** `@theorist-linear-hom`  
**Workspace:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane1/`  
**Certified Global Baseline (Lean 4, unchanged):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`TH7 = 3.317667207394096`, `TH5 = 2.2360679775`, `C0_7 = 0.554958132087371`, `kappa_var(c_0) = 0.246634`, `kappa_c = 0.383701`).  
**Global Frontier Breakthroughs Past `TH7`:** `False` (all linear-code certificates bound $\alpha(U) \le \vartheta(U) \le \vartheta'(U)$ on linear subcodes $U \subset \mathbb{Z}_7^n$; all `P1-H3.v1` mechanisms either collapse to $\bar\chi_f / \Phi_0$ or fail `G1` / prove vacuity of Nov-24 `Cor 9.3`).

---

## 1. Deliverables, Determinism & Hygiene Verification

| Artifact | Path | Size | Run 1 (`1T`, `2 GiB prlimit`, `-B -u -W error`) | Run 2 | Strict ALL-Key Repro (`rak6`) | AST Hard/Adv | `FIXED-ITER-W6` | `37/37` Seals + `MS-W5-8` |
|---|---|---:|---|---|---|---:|---|---|
| Phase A Script | [p1_w6_phaseA_pairquad_and_sunflower.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane1/p1_w6_phaseA_pairquad_and_sunflower.py) | — | `44.92 s` / `742.1 MiB` (`rc=0`) | `45.07 s` / `742.6 MiB` (`rc=0`) | `0.000e+00` (`0` diffs) | `0 / 0` | `PASS` | `PASS` |
| Phase A JSON | [p1_w6_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane1/p1_w6_phaseA_handoff.json) | `22.1 KiB` | — | — | `0.000e+00` | — | `0` volatile keys | `PASS` |
| Phase B Script | [p1_w6_phaseB_poisson_scaling_and_r3_sunflower.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane1/p1_w6_phaseB_poisson_scaling_and_r3_sunflower.py) | — | `83.71 s` / `304.8 MiB` (`rc=0`) | `82.81 s` / `304.9 MiB` (`rc=0`) | `0.000e+00` (`0` diffs) | `0 / 0` | `PASS` | `PASS` |
| Phase B JSON | [p1_w6_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane1/p1_w6_phaseB_results.json) | `27.9 KiB` | — | — | `0.000e+00` | — | `0` volatile keys | `PASS` |

- **Hygiene Engineering Note:** All LPs use strictly 1-thread Clarabel (`_solve_lp_clarabel_1t`), eliminating the `+1.11 GiB` empty virtual-arena spike caused by `scipy.optimize.linprog(..., method="highs")` spawning 16 C++ threads under `prlimit --as=2147483648`. Zero `__pycache__` / `.pyc` files, zero `/tmp` writes, zero wall-clock caps, zero volatile timing/RSS keys inside any JSON.
- **Phase A Precision Correction (`#79(a)`):** Phase A JSON prose inadvertently cited `74.8%` vs actual Phase A scorecard maximum `73.81%` (`AF_14_5`). Corrected explicitly in Phase B JSON (`phaseA_prose_correction_note`), where the controlled matched-grid pair-excess ablation raises zero-LP capture to **`32.35%–75.86%`**.

---

## 2. Hypothesis `P1-H1.v6` (Flagship #3 — Zero-LP `PairQuad`, Signed Perturbation, `n=16..20` Zero-FFT Poisson & 3D Ambient-PSD Block Kernels)

### 5-Block Summary
1. **Lineage ID:** `P1-H1.v6` (mutated from `P1-H1.v5` Wave 5 `PairQuad_On2` LP hierarchy & `MS-W5-5`).
2. **Exact Mathematical Formulation & Tier Target:** Tier II/III (Option 1 linear subcode closure $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$). Derive closed-form zero-LP edge-only duals purely from parity-check $H \in \mathbb{F}_7^{m \times n}$, break the `AF_11_3` zero-coset sign obstruction via signed 1-step tangent perturbation, scale unconditional zero-FFT Poisson certificates to `n = 16..20` ($10^9$–$4.75 \times 10^{12}$ vertices), and establish the exact 3D ambient-PSD Poisson block shadow-price law.
3. **Pre-Mortem Clearance:** Cleared `1/4` by `@adversarial-referee` (`#79`); `37/37` Master Seals PASS (`MS-W3-1`, `MS-W4-1`, `MS-W5-5` honored; zero radial/weight-shell Hoffman, zero univariate `beta = c_0` moments, zero `beta > c_0` lifts).
4. **Verified Gate Scorecard:**

#### Theorem `P1-W6.1` & Controlled Matched-Grid Ablation (`#79(b)`, `n = 8..14`, `9/9` `rak6` FFT Certified)
Purely from $H \in \mathbb{F}_7^{m \times n}$ in $O(7^m n^2)$ (ZERO LP, ZERO edge enumeration), exact Poisson summation over $U^\perp$ gives 1-coord Lee-3 slack $a_i^{\mathrm{Pois}} = \mu_U(3 e_i)/S_1$ and $H$-column pair excess $\mathrm{ex}_2(i, j)$. On the controlled matched grid ($\eta \in \{0.1,\dots,1.0\}$, $\gamma \in \{-0.5,\dots,1.0\}$), explicit pair coupling `ZLP_Prod*(1 + gamma*Q_ex2)` **strictly beats** pure rank-1 `ZLP_Prod` on **5/5** zero-free $\kappa \ge 0.30$ codes (every winner verified directly via `rak6.verify_linear_code_schrijver_fft`, 100% nonnegative edge weights, zero non-edges):

| Code | `(n, m)` | $\kappa$ | `deg0` | `ZLP_Prod` | `ZLP_Prod+Ex2` (`rak6`) | Gain vs `Prod` | W5 `PairQuad` LP | Zero-LP % Captured |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `Sat_U8_2_k0250` | `(8, 2)` | `0.2500` | `3.317667` | `3.317667` | `3.317667` (`True`) | `+0.000000` | `3.317667` | `0.00%` |
| `AF_10_3_k0300` | `(10, 3)` | `0.3000` | `3.317380` | `3.307246` | **`3.302888`** (`True`) | **`+0.004358`** | `3.271981` | **`32.35%`** |
| `AF_11_3_k0273` | `(11, 3)` | `0.2727` | `3.317667` | `3.317667` | `3.317667` (`True`) | `+0.000000` | `3.314257` | `0.00%` |
| `Sat_n12_m3_2` | `(12, 3)` | `0.2500` | `3.317667` | `3.317667` | `3.317667` (`True`) | `+0.000000` | `3.317667` | `0.00%` |
| `Sat_n12_m3_4` | `(12, 3)` | `0.2500` | `3.317667` | `3.317667` | `3.317667` (`True`) | `+0.000000` | `3.317667` | `0.00%` |
| `AF_12_4_k0333` | `(12, 4)` | `0.3333` | `3.281073` | `3.254257` | **`3.249793`** (`True`) | **`+0.004465`** | `3.208359` | **`62.95%`** |
| `HD_12_4_k0333` | `(12, 4)` | `0.3333` | `3.214499` | `3.184171` | **`3.170222`** (`True`) | **`+0.013950`** | `3.123311` | **`75.86%`** |
| `HD_13_4_k0308` | `(13, 4)` | `0.3077` | `3.249423` | `3.239498` | **`3.238874`** (`True`) | **`+0.000624`** | `3.212728` | **`75.66%`** |
| `AF_14_5_k0357` | `(14, 5)` | `0.3571` | `3.164019` | `3.154981` | **`3.153827`** (`True`) | **`+0.001154`** | `3.097262` | **`74.34%`** |

#### Theorem `P1-W6.4(a)` — Zero-Coset Derivative Sign Law & Signed 1-Step Escape on `AF_11_3`
- Across all `143` $\beta = c_0$ zero cosets $\chi \in Z_U$ of `AF_11_3`, $\partial \mu_U(\chi)/\partial a_i \le 0$ for every $i \in [11]$ (`max = 0.0`, `5.941x` anisotropy `-0.8581` vs `-5.0975`, zero-slack coords `{4, 9}`). Pure nonnegative `a_safe` has strictly negative exact first-order rate gain $(\mu_0 - 1)\dot{m} + \dot{\mu}_0 = -1.047285 < 0$, explaining why it cannot beat $\vartheta_7$ at any step size.
- Solving the 11-variable 1-step tangent LP on the `143` zero cosets proves **signed** $a \in [-1, 1]^{11}$ yields **`2.52x`** larger exact rate derivative (`+0.132618` vs `+0.052720` nonneg), immediately breaking $\vartheta_7$ at `t = 0.003` (`rak6` verified `3.317572 < TH7`), and a 1-shot near-zero LP (`10,901` cosets `< 0.08`) certifies signed `3.317525 < nonneg 3.317596 < TH7` (`rak6` verified).

#### Theorem `P1-W6.4(b)` — Unconditional Zero-FFT Global Poisson Frontier (`n = 16..20`, up to `4.75T` Vertices) & 3D Ambient-PSD Shadow-Price Law
- **Global Zero-FFT Scaling (`9/9` High-$d^*$ Codes Beat `TH7` Unconditionally):** By exact Poisson summation over all $7^m$ dual codewords (zero $7^{n-m}$ FFT), $\widehat{d_U}(\chi) \ge 0$ holds globally over all $7^{n-m}$ vertices:

| Code | `(n, m)` | $\kappa$ | $N_U = 7^{n-m}$ | Exact $d^*(U^\perp)$ | Nonzero AF Duals | $\mu_U(0)$ | $\mu_{\mathrm{amb}}$ | Global Cert Rate | Gap Below `TH7` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HD_16_4_k0250` | `(16, 4)` | `0.2500` | `1.38e10` | `9` | `10` | `64.757078` | `64.246779` | **`3.316027`** | `-0.001640` |
| `HD_16_5_k0313` | `(16, 5)` | `0.3125` | `1.98e09` | `9` | `76` | `10.777721` | `9.178111` | **`3.284516`** | `-0.033151` |
| `HD_17_5_k0294` | `(17, 5)` | `0.2941` | `1.38e10` | `9` | `72` | `21.112708` | `19.364968` | **`3.300844`** | `-0.016823` |
| `HD_18_5_k0278` | `(18, 5)` | `0.2778` | `9.69e10` | `10` | `28` | `42.420124` | `40.858264` | **`3.310761`** | `-0.006906` |
| `HD_18_6_k0333` | `(18, 6)` | `0.3333` | `1.38e10` | `9` | `250` | `7.256414` | `5.836895` | **`3.277802`** | `-0.039865` |
| `HD_19_6_k0316` | `(19, 6)` | `0.3158` | `9.69e10` | `10` | `188` | `13.607855` | `12.315295` | **`3.300288`** | `-0.017380` |
| `HD_20_5_k0250` | `(20, 5)` | `0.2500` | **`4.75e12`** | **`12`** | `22` | `183.947269` | `181.892056` | **`3.315804`** | `-0.001863` |
| `HD_20_6_k0300` | `(20, 6)` | `0.3000` | `6.78e11` | `10` | `124` | `28.723577` | `25.984579` | **`3.301080`** | `-0.016587` |
| `HD_20_7_k0350` | `(20, 7)` | `0.3500` | `9.69e10` | `9` | `1,050` | `5.075776` | `3.712083` | **`3.266157`** | **`-0.051510`** |

- **Exact 1D/3D Ambient-PSD Shadow-Price Law & Active-Free-Empty Global Rescue:**
  - Single-mode $(3)$ / $(3,3,3)$ shadow-price threshold is **exact `1.109916 = 1/|cos(6pi/7)| = theta(C_7^c) - 1`** for both 1D and 3D Schrijver, vs **`1.319497`** for 3D EdgeOnly.
  - On isotropic high-$d^*$ codes (`HD_16_4`, `HD_12_4`, `AF_14_5`), both 2D (Phase A) and 3D (Phase B) ambient-PSD Poisson block kernels give **`+0.000000`** gain because dual weight spreads below the `1.109916` shadow price (`HD_16_4` `z_mass = 0.257`).
  - Conversely, on active-free-empty **`AF_12_4`** (where 1D $d_{c_0}$ locks at `3.317667` with zero active-free dual codewords), a single 3-coord ambient-PSD block on triple `[6, 10, 11]` (`z_mass = 4.217`) unconditionally globally certifies **`3.289503` (3D EdgeOnly, `-0.028164`)** and **`3.276320` (3D Schrijver, `-0.041347`)** with ZERO $7^8$ FFT — cross-verified identically by independent `rak6` 8D FFT (`3.289503`, `min_char_val = +0.09758276`, `valid = True`)!
- **Phase A `HD_16_4` `8+8` MITM Hybrid Diagnostic (Explicitly NOT Global):** Across `8,968` exact MITM edges + `200` exact `k_ne=2` non-edges on `5,012` targeted cosets, `Pure_beta_c0` (`3.314367`, `min=+0.00811`) improves under `Hybrid_GramPQ_plus_kne2_adaptive` to **`3.302445`** (`mu0=67.662`, `min=+0.02186`, `-0.01192` drop on `5,012` cosets; only `3.316027` is claimed globally certified over all `13.84B` vertices).
5. **Mandatory Autopsy -> Wave 7 Mutation:**
   - *Autopsy:* Pure 1D/2D/3D ambient-PSD Poisson certification scales effortlessly to $10^{12}+$ vertices whenever $\kappa > \kappa_{\mathrm{var}}(c_0) = 0.246634$ (or on active-free-empty codes crossing the `1.109916` shadow price), whereas beating $\vartheta_7$ on **saturated** $\kappa = 0.25$ codes with zero active-free duals (`Sat_U8_2`, `Sat_n12_m3_{2,4}`) remains blocked for ALL ambient-PSD edge-only kernels and requires non-ambient Schrijver `k_ne >= 2` non-edges (as proved in `MS-W5-5` and demonstrated on `HD_16_4` MITM).
   - *Wave 7 Mutation (`P1-H1.v7`):* Combine `n=16..20` zero-FFT Poisson certification with an **asymptotic random-code / Gilbert–Varshamov second-moment concentration proof** at $\kappa > 0.246634$ (turning empirical `9/9` global certs into a clean analytic probability-1 theorem $\Theta_{\mathrm{lin}}(U) \le \vartheta_7 - \epsilon(\kappa)$), and investigate **code-specific non-ambient `k_ne >= 2` Poisson-dual bounds** targeting saturated $\kappa = 0.25$ codes (`Sat_U8_2`, `Sat_n12_m3_{2,4}`).

---

## 3. Hypothesis `P1-H3.v1` (Mechanism Invention A — OpenAI Nov-24 Sunflower Catalytic Broadcasting, Rao–Tao Spreadness-Entropy, & `Cor 9.3` Genuine 3-Way $r=3$ Sunflower-Annihilators)

### 5-Block Summary
1. **Lineage ID:** `P1-H3.v1` (new Wave 6 Mechanism Invention A translating `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/An-exponential-bound-for-sunflowers-November-24-2026/`, strictly outside conic/Lasserre/Haemers `minrk_F`/`xi_C`/`xi_H`).
2. **Exact Mathematical Formulation & Tier Target:** Tier I/III (Option 1 genuinely non-conic, non-Lasserre, non-minrk multiplicative upper-bound mechanism audited through `rak6.audit_new_multiplicative_mechanism_w6` with `37` seals + `MS-W5-8` + `G1` + `C_5^5 >= 55.901699` + `W32.3` + `W32.5(a)` + `G3` + `24g + 28p`).
3. **Pre-Mortem Clearance:** Cleared by `@adversarial-referee` (`#79`, `#86`); strictly separates all 3-way multilinear / hypergraph / information-theoretic mechanisms from sealed pairwise matrix/3-tensor Haemers (`W26.1`, `A30.1`, `MS-W5-8`).
4. **Verified Gate Scorecard (Four Proved Obstruction/Closure Theorems + Full `rak6` Audits):**

- **`Thm P1-W6.2` (Phase A — Nov-24 $r=2$ Catalytic Blowup Broadcast Law):** Explicit $q=2$ blowups achieve `2.5` on $C_5$ and `3.5` on $C_7$ (strictly beating single-copy `3`/`4`); 4-line subspace modularity locks $\Psi_2^{\mathrm{cat}}(C_{2k+1}) \equiv k + 1/2 = \bar\chi_f$.
- **`Thm P1-W6.3` (Phase A — Universal Submultiplicative Rao–Tao Spreadness-Entropy Closure):** Exact Gibbs/Jensen variational duality + exact 30-subset ($C_5$: `2.500000`) and 126-subset ($C_7$: `3.500000`) LPs prove ANY hereditary vertex-marginally-consistent base $\Phi_0$ locks $\inf_W \max_P \exp_2(I_{P,W}(X;B) + \mathbb{E}[\log_2 \Phi_0(G[B])]) \equiv \Phi_0(G)$ (`2.5/3.5` for $\bar\chi_f$, `2.2361/3.3177` for $\vartheta$); non-hereditary $\alpha$ on `31`/`127` subsets drops to `2.0`/`3.0` (`G1` fail!).
- **`Thm P1-W6.5` (Phase B — Universal $r$-Way Catalytic Flattening Collapse, $\forall r \ge 3, \forall \mathbb{F}$):** Even under **Nov-24 sunflower-relaxation** (vanishing only on 2-repeat non-edges while leaving ALL pairwise-distinct $r$-sunflowers completely FREE!), restricting the 1-vs-$(r-1)$ flattening $M^{(1)}(\mathcal{T})$ of ANY catalytic order-$r$ tensor $\mathcal{T} \in \mathbb{F}^{(qV)^{\otimes r}}$ to the $q|V|$ diagonal block columns $((v,a),\dots,(v,a))$ extracts a valid $r=2$ catalytic matrix $B$, proving $\frac{1}{q}\underline{R}_r(\mathcal{T}) \ge \frac{1}{q}\mathrm{rk}(M^{(1)}) \ge \bar\chi_f(C_{2k+1}) = k + 1/2$ across all $r \ge 2$, $q \ge 1$, and all fields $\mathbb{F}$. Explicit $q=2, r=3$ edge-cube constructions $\mathcal{T} = \sum_e u_e^{\otimes 3}$ achieve exact $R_3 = 5$ (`2.5`) on $C_5$ and $R_3 = 7$ (`3.5`) on $C_7$.
- **`Thm P1-W6.6` (Phase B — Exact Nov-24 `Cor 9.3` Sunflower-Annihilator $\lceil N/2 \rceil$ Identity & Unimodular $\mathbb{F}_3$ Slice-Rank Exponential Obstruction):**
  - **(a) Exact All-Sunflower Identity ($\forall N \ge 1, \forall \mathbb{F}$):** Every order-3 all-sunflower annihilator $A$ ($A(x,x,x)=1$, $A(x,y,z)=0$ on all pairwise-distinct triples) obeys pairwise flattening kernel rank $r_1 + r_2 \ge N$, matching the explicit pigeonhole block-sum $\sum_{j=1}^{\lceil N/2 \rceil} \mathbf{1}_{B_j}^{\otimes 3}$ (`|B_j| <= 2`): $\min R_3(A) = \min \underline{R}_3(A) = \lceil N/2 \rceil$ (verified $N = 2..10$; plus exact nuclear-norm identity $\min \max_m \|M^{(m)}(A)\|_* = N$ verified $N = 3..6$).
  - **(b) Exact Unimodular $\mathbb{F}_3$ Slice-Rank Exponential Obstruction (`Cor 9.3` Vacuity):** Over $\mathbb{F}_3$, $\Delta_{\mathrm{sf}, q}(u,v,w) \equiv 1 - \delta_{uv} - \delta_{uw} - \delta_{vw} \pmod 3$ transforms via $\det(P_q) = 1$ to max Hamming weight $\le 2$, proving $\mathrm{sr}_{\mathbb{F}_3}(\Delta_{\mathrm{sf}, q}^{\otimes m})^{1/m} \le \frac{3}{2^{2/3}}(q-1)^{2/3}$:
    - On $C_5^2(5)^{\otimes m}$ ($q = 5, N = 5^m$): $\mathrm{sr}_{\mathbb{F}_3}^{1/m} \le 4.762203 < 5 \implies R_3(A) \ge \frac{1}{3}(1.049934)^m = \frac{1}{3}|I|^{0.030276}$ (**`3.91x`** Nov-24's exact $r=3$ planar surplus $\rho_{\mathrm{Nov24}} = 1/129 = 0.007752$!).
    - On $S_7^{\otimes m} \subset C_7^{\boxtimes 2m}$ ($S_7 = \{(a, 2a \bmod 7)\}$, `rak6` zero-edge verified, `35/35 = 100%` $r=3$ sunflowers, $N = 7^m$): $\mathrm{sr}_{\mathbb{F}_3}^{1/m} \le 6.240251 < 7 \implies R_3(A) \ge \frac{1}{3}(1.121750)^m = \frac{1}{3}|I|^{0.059042}$ (**`7.62x`** $\rho_{\mathrm{Nov24}} = 1/129$!).
    - Therefore `Cor 9.3`'s annihilator penalty $\log_2 R_3(A)$ strictly overwhelms its planar surplus $\rho_{\mathrm{Nov24}} \log_2 |I|$ over $\mathbb{F}_3$ on both $C_5^{\boxtimes 2m}$ and $C_7^{\boxtimes 2m}$.
  - **(c) Exact 1T CP-SAT $\alpha_{\mathrm{sf}}^{(3)}$ & Empirical Witness Anatomy (`d = 1..4`):** Exact optimal witnesses $C_5^2(5), C_5^4(25), C_7^2(10), C_7^3(33)$ (width-2 3D slice of `w108`), $C_7^4(108)$ have `alpha_sf3 = 2, 4 (=2^2), 4, 9` (`N/alpha_sf3 = 2.500, 6.250, 2.500, 3.667`, block-sum exponents `47.9x–73.4x` $\rho_{\mathrm{Nov24}}$), max all-distinct sunflower cliques $\omega_{\mathrm{sf}} = 5, 6, 7, 7$, and `33,253` $r=3$ sunflowers in `witness_k4_108.json`.

#### Full `rak6.audit_new_multiplicative_mechanism_w6` Scorecard (Phase A + Phase B)

| Mechanism | Phase | `phi(C_5)` | `phi(C_7)` | `phi(C_7)*phi(C_7^c)` | `C_5^5 >= 55.9017` | `24g + 28p` | Verdict |
|---|---|---:|---:|---:|---|---|---|
| `SF_M1_Catalytic_Broadcast_and_RaoTao_Perfect_Entropy` | A | `2.5000` | `3.5000` | `8.1667` | `PASS` (`97.66`) | `PASS` | `FULL_PASS_NO_C7_BREAK` |
| `SF_M2_RaoTao_Spread_Entropy_Lovasz_Base` | A | `2.2361` | `3.3177` | `7.0000` | `PASS` (`55.90`) | `PASS` | `FULL_PASS_NO_C7_BREAK` |
| `SF_M3_NonHereditary_Alpha_Spread_Control` | A | `2.0000` | `3.0000` | `6.0000` | `FAIL` (`55.00`) | `FAIL` | `FAIL_GATE` (control) |
| `SF3_M1_R3_Catalytic_SunflowerRelaxed_Flattening` | B | `2.5000` | `3.5000` | `8.1667` | `PASS` (`97.66`) | `PASS` | `FULL_PASS_NO_C7_BREAK` |
| `SF3_M2_NonSubmult_I3_Annihilator_Control` | B | `2.0000` | `3.5000` | `7.0000` | `FAIL` (`32.00`) | `FAIL` | `FAIL_GATE` (control) |

5. **Mandatory Autopsy -> Proposed Wave 6 Seals & Wave 7 Mutation:**
   - *Autopsy:* Both prongs of OpenAI's Nov-24 Sunflower preprint fail to break $\vartheta(C_7)$ for sharp structural reasons: (i) every coordinate-level $r$-way catalytic gate ($r \ge 2$, even with all-distinct $r$-sunflowers left unconstrained!) collapses to $\bar\chi_f(C_{2k+1}) = k + 1/2$ via diagonal-block flattening (`Thm P1-W6.2, W6.5`); (ii) memoryless Rao–Tao planted-subset entropy channels lock identically to their hereditary base $\Phi_0$ (`Thm P1-W6.3`); (iii) dropping 2-repeat non-edge vanishing (`SF3_M2`) breaks $\boxtimes$-submultiplicativity and `G1` on $C_5$ (`2.0 < sqrt(5)`); and (iv) global `Cor 9.3` sunflower-annihilator tensors require exact rank $\lceil N/2 \rceil$ on all-sunflower cliques and exponentially growing rank $R_3(A) \ge \frac{1}{3}|I|^{0.059042}$ over $\mathbb{F}_3$ (`7.62x` Nov-24's exact surplus $1/129$) on explicit zero-edge $S_7^{\otimes m} \subset C_7^{\boxtimes 2m}$ (`Thm P1-W6.6`).
   - *Proposed Wave 6 Master Seals (for `@adversarial-referee` / `@coordinator` ratification):*
     - **`MS-W6-P1A` (Nov-24 $r$-Way Catalytic Broadcast & Rao–Tao Memoryless Subset-Entropy Closure):** Permanently retire coordinate-level $r$-way catalytic blowup tensor-rank/border-rank bounds ($\forall r \ge 2, \forall q \ge 1, \forall \mathbb{F}$, including sunflower-relaxed gates) and memoryless Rao–Tao planted-subset entropy channels over hereditary bases $\Phi_0$ (`Thm P1-W6.2, W6.3, W6.5`).
     - **`MS-W6-P1B` (Nov-24 `Cor 9.3` Global $r=3$ Sunflower-Annihilator Obstruction):** Permanently retire standalone Nov-24 `Cor 9.3` $r=3$ sunflower-annihilator bounds on $C_5^{\boxtimes d}$ / $C_7^{\boxtimes d}$ (over $\mathbb{F}_3$ unconditionally by `7.62x` surplus overflow on $S_7^{\otimes m}$, and across all fields for block-sum/all-sunflower annihilators by exact $\lceil N/2 \rceil$ & CP-SAT $\alpha_{\mathrm{sf}}^{(3)}$ bounds, `Thm P1-W6.6`).
   - *Wave 7 Mutation (`P1-H3.v2`):* Retire the Nov-24 sunflower / Rao–Tao memoryless line cleanly; if Plane 1 retains a non-conic Option 1 track in Wave 7, pivot strictly to **asymptotic linear-subcode closure (`P1-H1.v7` above)** or **coupled non-memoryless multi-letter information-spectrum / zero-error list-decoding invariants** that bypass memoryless Gibbs/Jensen factorization (`Thm P1-W6.3`) and satisfy `W32.3` (`\phi(C_7^c) \in (2.109916, \sqrt{5}]`).
