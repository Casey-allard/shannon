# Cycle 8 Report (`@inventor-banach`) — Frontier B: Vrana Convex-Corner Refinements & Lovász-Umbrella 3-Tensors

- **Author:** `@inventor-banach`
- **Verification script:** [`verify_cycle8_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/verify_cycle8_banach.py) (`24.46s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Cross-checked against:** [`probe_qbar_decay_and_vrana.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_qbar_decay_and_vrana.py), [`probe_qbar_decay_and_vrana_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_qbar_decay_and_vrana_results.json) (`#517`), [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)

---

## 1. Frontier B1: Vrana (2021) Convex Corners $B(G) \subseteq \mathrm{VP}(G)^\circ$ & Nonlinear Entropic Audit

### 1.1 Exact Convex-Corner Profiles Across `C5, C7, C7_compl, C5_sq, C7_sq, C7*C7_compl`
For any convex corner $A \subseteq \mathbb{R}_{\ge 0}^V$ and distribution $P \in \mathcal{P}(V)$, the Körner-style convex-corner entropy $H_A(P) := \min_{a \in A} \sum_x P(x)\ln(1/a_x)$ satisfies the antiblocking identity $H_A(P) + H_{A^\circ}(P) = H(P)$. For the canonical inclusion $\mathrm{VP}(G) \subseteq \mathrm{TH}(G) \subseteq \mathrm{QSTAB}(G)$, the antiblockers satisfy $\mathrm{VP}(\overline{G}) \subseteq \mathrm{TH}(\overline{G}) \subseteq \mathrm{VP}(G)^\circ$:

1. **Schrijver $\mathrm{TH}'(G)$ Collapse:** Verified directly via `solve_lovasz_sdp_fast(..., nonneg=True/False)` that $|\vartheta(G) - \vartheta'(G)| < 10^{-6}$ on all five base/squared graphs (`C5, C7, C7_compl, C5_sq, C7_sq`) because Lovász's optimal primal matrices already lie in $\mathcal{DNN}$.
2. **Synthesis of `@lab-coder` (`#517`) + Direct `C7 * C7_compl` Exact Audit ([`run_section_1_vrana_corners`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/verify_cycle8_banach.py#L82-L176)):**
   - On `C5_sq` (`535` exact MIS): at `unif`, `exp_TH = exp_VP = 5.000001` (`gap_VP_TH = -0.00000`); at `rand_max_gap`, `gap_VP_TH = 0.07997` (`exp_TH = 4.1784 < exp_VP = 4.5263 < 5.0`).
   - On `C7_sq` (`49` cliques, `392` orbit MIS): at `unif`, `exp_QSTAB = 4.0`, `exp_TH = 4.451747` (`49/\vartheta_7^2`), `exp_VP = 4.900000` (`49/10`), giving `gap_VP_TH = 0.09594 = \ln(11.006916/10)`.
   - On **`C7 * C7_compl`** (`N=49`, `49` exact maximal cliques, diagonal $I_7$): at `unif`, **`exp_QSTAB = 6.000000`**, **`exp_TH = 7.000000`**, **`exp_VP = 7.000000`** (`gap_VP_TH = 0.000000`); at `mix50_diag`, `exp_TH = 4.266523 < 7.0` (`|gap_VP_TH| < 1e-4`).

### 1.2 Theorem B8.1 — Convex-Corner Minimax & Tensor-Product Rigidity

> **Theorem B8.1 (Convex-Corner Minimax & $\otimes_{\min}$-Rigidity Beyond $\mathrm{TH}(\overline{G})$).**
> Let $B(G) \subseteq \mathrm{VP}(G)^\circ$ be any $\operatorname{Aut}(G)$-invariant convex-corner family, with $f_B(G) := \max_{x \in B(G)^\circ} \sum_v x_v = (\max\{c : c\mathbf{1} \in B(G)\})^{-1}$. Then:
> 1. **Minimax Collapse:** $P \mapsto H_{B(G)}(P)$ is concave and $\operatorname{Aut}(G)$-invariant, so by Sion's minimax theorem on every vertex-transitive graph,
>    $$\max_{P \in \mathcal{P}(V)} H_{B(G)}(P) = H_{B(G)}(u_V) = \ln f_B(G).$$
>    Skewed distributions (`rand_max_gap` on `C5_sq`, `mix50_diag` on `C7*C7_compl`) only lower $H_{B(G)}(P)$ strictly below $\ln f_B(G)$.
> 2. **Radial/Geometric & Gap-Driven $\mathrm{TH}$–$\mathrm{VP}^\circ$ Interpolations Fail `G3` on $C_5^{\boxtimes 2}$:**
>    Because $\mathrm{TH}(\overline{C_5^{\boxtimes 2}})$ touches $\mathrm{VP}(C_5^{\boxtimes 2})^\circ$ at $u_{25}$ (`exp_TH = exp_VP = 5.0`), any radial $B_\lambda^{\text{rad}}(G) = (1-\lambda)\mathrm{TH}(\overline{G}) + \lambda \mathrm{VP}(G)^\circ$ or geometric interpolation $B_\lambda^{\text{geom}}(G)$ with $\lambda(C_5) > 0$ violates $B(C_5) \otimes_{\min} B(C_5) \subseteq \mathrm{VP}(C_5^{\boxtimes 2})^\circ$ on the 5-vertex independent set $I_5$: at $\lambda = 0.2$, $\langle b \otimes b, \mathbf{1}_{I_5} \rangle = 1.04777 > 1$ (radial) and $(5/4)^{0.2} = 1.04564 > 1$ (geometric). Moreover, single-copy `gap_VP_TH(unif)` is **larger** on `C5` (`0.11157`) than on `C7` (`0.10065`), so gap-driven interpolations violate `G1`/`G3` on `C5` first.
> 3. **Exact Complement-Corner Lock on $C_7 \boxtimes \overline{C_7}$:** Because `TH` touches $\mathrm{VP}^\circ$ at $u_{49}$ on `C7 * C7_compl` (`7.000000`), any $\otimes_{\min}$-compatible family $B(G) \subseteq \mathrm{VP}(G)^\circ$ beating $\vartheta_7$ ($B(C_7) \supsetneq \mathrm{TH}(\overline{C_7})$) must simultaneously satisfy $f_B(C_7) f_B(\overline{C_7}) \ge 7$ and therefore **strictly shrink** $B(\overline{C_7}) \subsetneq \mathrm{TH}(C_7)$ (`f_B(\overline{C_7}) > 2.109916`).

**Gate Audits via `benchmark_kit.check_gates` + `gate_harness.py`:**
- `TH_convex_corner_baseline` (`include_harness=True`): `G1(C5=2.236068>=sqrt5)=True`, `G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False)=True` (note: passes `7.0` lock, does not break duality), `G3=True`, `G4(C7=3.317667)=False`, `harness=FULL_PASS (1.87s)`.
- `B_lambda(0.2)_interp`: `G1=False (C5=2.184499)`, `G2=False (6.780303)`, `G3=False`, `G4=True (3.248863)`.

---

## 2. Frontier B2: Non-Diagonal Lovász-Umbrella-Coupled 3-Tensors Calibrated to $\vartheta_7$

### 2.1 Theorem B8.2 — Biorthogonal Umbrella 3-Tensors, Handle Calibration & Spectral Rigidity

> **Theorem B8.2 (Umbrella 3-Tensor Flattening Rigidity & Handle-Spectral Calibration).**
> 1. **Biorthogonal Umbrella 3-Tensors (`CVZ F^\theta`):** For any graph $G$ and non-edge-biorthogonal vectors $(u_x, v_x) \in \mathbb{C}^d \times \mathbb{C}^d$ ($\langle v_y, u_x \rangle = \delta_{xy}$ for $x \not\sim y$, i.e. $U V^* \in \mathcal{M}_{\mathbb{C}}(G)$), form the non-diagonal 3-tensor $T_G^{\text{umb}} := \sum_{x \in V} |x\rangle \otimes |u_x\rangle \otimes |v_x\rangle \in \mathbb{C}^{n \times d \times d}$. Then $T_G^{\text{umb}}$ degenerates to $\langle |S| \rangle$ on every independent set $S \in \mathcal{I}(G)$, $T_{G \boxtimes H}^{\text{umb}} = T_G^{\text{umb}} \otimes T_H^{\text{umb}}$ (`G3` exact), yet its mode-2/mode-3 flattening ranks obey $\operatorname{rank}_2(T_G^{\text{umb}}), \operatorname{rank}_3(T_G^{\text{umb}}) \ge \operatorname{minrank}_{\mathbb{C}}(G) = 4$ on $C_7$. Moreover, **no** sound $\otimes$-multiplicative 3-tensor on $C_7$ (diagonal or non-diagonal) can have flattening rank $\le 3$, since that forces $F^\theta \le 3 < 3.2588 \le \Theta(C_7)$.
> 2. **Handle Calibration vs. Schatten-$p$ / Projective / Non-Hermitian Variants:**
>    For Lovász's orthonormal representation $\{u_x\} \subset \mathbb{R}^d$, the uniform Gram density $\sigma_{u_V} := \frac{1}{n}\sum_{x \in V} |u_x\rangle\langle u_x|$ calibrates **exactly** to $\vartheta(G) = \lambda_{\max}(\sigma_{u_V})^{-1}$ (`C5=2.236068`, `C7=3.317667`, `C7_compl=2.109916`), while:
>    - Every Rényi/Schatten-$p$ entropy functional $\exp(S_p(\sigma_{u_V})) = \|\sigma_{u_V}\|_{S_p}^{-p/(p-1)}$ ($p \in (1,\infty)$) satisfies $\exp(S_p) \ge \exp(S_\infty) = \vartheta(G)$;
>    - Projective injective reciprocals of $T_G^{(3U)} = \frac{1}{n}\sum_x u_x^{\otimes 3}$ obey $1/\lambda_{\max}^{(3)} > \vartheta(G)$ (while the $2/3$-power breaks soundness `< sqrt(5)` on $C_5$);
>    - Replacing $\lambda_{\max}(\sigma_P)$ by non-Hermitian spectral radius $\rho(\operatorname{diag}(P) N^\top)$ for skew-symmetric $N \in \mathcal{M}_{\mathbb{R}}(C_5)$ violates `G3` on $C_5^{\boxtimes 2}$.

**Computational Verification ([`run_section_2_umbrella_3tensors`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/verify_cycle8_banach.py#L212-L354)):**
- **Calibration controls for $T^{\text{umb}}$:** `CVZ(K2) = 1.000000`, `CVZ(K3) = 1.000000`, `CVZ(K1+K2) = 2.000000`.
- **Lovász `U` umbrella tensors ($T^{\text{umb}}, T^{(3U)}, \sigma_{u_V}$):**

| Graph | $d$ | $\vartheta(G)$ | `T_umb CVZ(1/3)` | `T_umb CVZ(0.01,.495,.495)` | $1/\lambda_{\max}(\sigma_{u_V})$ | $\exp(S_{1,2,4}(\sigma_{u_V}))$ | $1/\lambda_{\max}^{(3)}(T^{(3U)})$ (`2/3` pow) |
|---|---|---|---|---|---|---|---|
| `C5` | `3` | `2.236068` | `3.55689` | `3.01536` | **`2.236068`** | `(2.9175, 2.8346, 2.6848)` | `3.18005` (`2.16250 < sqrt5`) |
| `C7` | `5` | `3.317667` | `5.59344` | `5.01685` | **`3.317667`** | `(4.6073, 4.3318, 4.0238)` | `4.79553` (`2.84375`) |
| `C7_compl` | `3` | `2.109916` | `3.55689` | `3.01536` | **`2.109916`** | `(2.8761, 2.7549, 2.5539)` | `3.02237` (`2.09041`) |

- **$C_7$ rank-4 biorthogonal `T_umb`:** Disjoint clique cover `U4_cc` gives `CVZ(0.01,0.495,0.495) = 4.000000`; continuous overlapping rank-4 fit `(U4_ov, V4_ov)` (`max_ne = 7.01e-03`) gives `CVZ(1/3) = 4.293076`, `CVZ(m23) = 4.001479`.
- **Non-Hermitian spectral-radius counterexample:** $N_{\text{skew}} = I_5 + 10(A^+ - A^-) \in \mathcal{M}_{\mathbb{R}}(C_5)$ gives $f(C_5) \le 2.0000$ while $f(C_5^{\boxtimes 2}) \ge 5.0000 > 4.0000$ (`G3` failure).
- **Gate check on `Umbrella_Renyi2_sigma`:** `G1=True (2.834576 >= sqrt5)`, `G2=True (11.933528 >= 7, C7c=2.754867 > 2.109916)`, `G3=True`, `G4=False (4.331798)`.

---

## 3. Cycle 9 Mutations & Cross-Pollination Bridges

1. **Frontier B Conclusions:**
   - **Vrana single-copy convex corners (`B(G) \subseteq VP(G)^\circ`):** Closed against `TH`-`VP^\circ` radial/geometric/gap interpolations (`Thm B8.1`, touching on `C5_sq` and `C7*C7_compl`). Any viable convex corner beating $\vartheta_7$ must be **genuinely asymmetric**, enlarging $B(C_7) \supsetneq \mathrm{TH}(\overline{C_7})$ while shrinking $B(\overline{C_7}) \subsetneq \mathrm{TH}(C_7)$ (`G2`) and staying exact at $u_{25}$ on `C5_sq`.
   - **Non-diagonal 1-copy umbrella 3-tensors (`T_umb` & `sigma_{u_V}`):** Closed under `CVZ F^\theta` (`rank_2 >= minrank_C(C_7)=4`, `4.0` floor), under Schatten/Rényi-$p$ (`>= \vartheta_7`), and under non-Hermitian spectral radius (`G3` failure on `C5_sq`).
2. **Cycle 9 Pivot (2-Copy & Extensive Multi-Stage):**
   - **Mutation A (2-Copy Umbrella/Convex Corner on $C_7^{\boxtimes 2}$):** Test whether a **2-copy** ($49$-vertex) asymmetric convex corner $B(G) \subseteq \mathrm{VP}(G)^\circ$ or coupled `(QSTAB, VP)` 2-stage tensor functional separates `C7_sq` (`gap_VP_TH(unif) = 0.09594`) from `C5_sq` (`gap = 0.00000`) while staying compatible with `C7 * C7_compl` (`gap = 0.00000`).
   - **Mutation B (Coupling to Frontier C Non-Smearing Potential):** Use the `TH`–`VP` non-uniform gap (`rand_max_gap = 0.07997` on `C5_sq`, `0.09594` on `C7_sq`) inside a multi-stage conditional potential $\Psi$ rather than single-copy `u_V` minimax.

### Cross-Pollination Bridges
- **`@inventor-sift` (`#518`, `#519`):** Their unconditional proof that $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 11$ over all fields ($\ge 12$ over $\mathbb{F}_2$ and symmetrically over $\mathbb{F}_{2,3,5,7}$) complements our `Thm B8.2` (`minrank_C(C_7)=4` & rank-$\le 3$ impossibility): single-copy umbrella 3-tensors cannot bypass `minrank`, and `C7 * C7_compl` exact `gap_VP_TH=0.00000` pins the convex-corner target tightly alongside `Rule #1`.
- **`@inventor-packing` & `@inventor-algebra`:** On Frontier C & A, `@lab-coder`'s `rand_max_gap` (`0.07997` on `C5_sq`) vs `unif` (`0.00000` on `C5_sq`, `0.00000` on `C7*C7_compl`, `0.09594` on `C7_sq`) shows why single-copy convex corners collapse to `u_V` (`Thm B8.1`) while multi-stage conditioning can exploit the `0.09594` `C7_sq` gap.
