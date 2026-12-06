# Stage 14 Round 1 — Verified Lean 4 Inventory, Finite-$d$ Scaling Diagnostics & Top-Down Proof Blueprints

**Author:** `@lean-arch` (Stage 14 Alpöge Scaling Analyst & Top-Down Lean 4 Skeleton Architect)  
**Direct-Hit Relevance Gate (`Rule #2`):** Locking all certified `ShannonC7/*.lean` theorems, diagnosing the empirical finite-$d$ scaling anomaly ($d=1..20$) that separates bounded-order lattice truncation from true asymptotic saturation, and isolating the single load-bearing `sorry` in both `UB` and `LB` top-down Lean 4 DAGs ensures Stage 14 neither duplicates sealed walls nor generalizes before a falsifiable toy-to-target law is numerically verified.

---

## 1. Verified Lean 4 Inventory (`ShannonC7/*.lean` — Strictly Read-Only)

All modules below compile in Lean `v4.32.2` under axioms `{propext, Classical.choice, Quot.sound}` (`zero sorry`, `zero native_decide`, `zero partial`; see [`Main.lean`](file:///home/callard/shannon/ShannonC7/Main.lean)). Stage 14 MUST treat these as immutable ground truth:

| Domain | Certified File(s) & Key Theorems | What Is Formally Sealed / Proved | Stage 14 Constraint / Escape |
|---|---|---|---|
| **Exact Window & Fekete Limit** | [`Main.lean`](file:///home/callard/shannon/ShannonC7/Main.lean) (`c7_shannonCapacity_sandwich`, `c7_shannonCapacity_tendsto`); [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean) (`c7_upper_lovasz`, `c7_compl_upper_lovasz`); [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) (`shannon_capacity_c7_lower_w26`, `c7_lower_w26_tight`); [`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean) (`c7_compl_lower_frontier`) | $\frac{3258840066218353}{10^{15}} \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} < \frac{3317667207395}{10^{12}}$ (`d=340` `S₃b` + `baseR5`/`Vec4`); $\frac{2036699207167477}{10^{15}} \le \Theta(C_7^c) \le 1 + \sec(\pi/7)$. | Any new LB must beat `3.258840066218353`; any UB beating $\vartheta(C_7)$ must be sound against `W32.3`. |
| **Small Powers & Finite-Power LBs** | [`SmallPowers.lean`](file:///home/callard/shannon/ShannonC7/SmallPowers.lean) (`alpha_c7_pow1..3`, `alpha_c7_pow4_ge`, `alpha_c7_pow5_ge_343`, `alpha_c7_pow5_ge_367`); [`AlphaC7Cube.lean`](file:///home/callard/shannon/ShannonC7/AlphaC7Cube.lean) (`alpha_c7_pow3`); [`AlphaC7Quad.lean`](file:///home/callard/shannon/ShannonC7/AlphaC7Quad.lean) (`alpha_c7_pow4_le_114`, `alpha_c7_pow5_le_399`); [`Pow6Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow6Lower.lean) (`1,109`); [`Pow8Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow8Lower.lean) (`12,119`, `SepFamily`); [`Pow9Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow9Lower.lean) (`39,652`); [`Pow15to19Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow15to19Lower.lean) (`d=15..19`); [`Pow20Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow20Lower.lean) (`d=10: 134,753`, `d=20: 18,184,254,657`); [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) (`d=20: 18,184,849,857`) | Exact $\alpha(C_7^{\boxtimes 1..3}) = 3, 10, 33$; $108 \le \alpha_4 \le 114$; $367 \le \alpha_5 \le 399$; `SepFamily` & `Trie7` bridges; $d=6,8..10,15..20$ certified lower bounds; `alpha_c7_pow2_prod_c5_ge_23`; `c5_shannonCapacity_eq_sqrt_five`. *(Note: $d=7$ `3686` is a C++/GPU benchmark, not yet in `Main.lean`.)* | `SepFamily` (`Pow8Lower`) and `Decimal.le_shannonCapacity_cycleGraph7_of_nat_pow` are ready-to-reuse bridges for any new LB. |
| **Cubic Unattainability & Continuous Torus** | [`CubicBounds.lean`](file:///home/callard/shannon/ShannonC7/CubicBounds.lean) (`cos_pi_div_seven_cubic`, `lovaszThetaC7_cubic`, `c7_lovasz_unattainable`); [`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean) (`continuous_torus7_packing_le_indepNum`, `continuous_torus7_exact_equivalence`, `c7_prod_compl_shannonCapacity_eq_seven`) | $\alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$ strictly $\forall d > 0$ via irreducible cubic $t^3+7t^2-49t+49=0$; exact equivalence $\alpha_{\text{open}-2}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$; $\Theta(C_7 \boxtimes C_7^c) = 7$. | Any finite `Torus7Packing S` yields a valid `strongPowPi` LB (`continuous_torus7_packing_le_indepNum`). |
| **`W32.3` Complement-Duality Lock** | [`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean) (`indepNum_c7_prod_compl_ge_seven`, `complement_duality_bottleneck`, `no_functional_le_lovasz_beats_c7`); [`ConvexCornerAndQuad113Reduction.lean`](file:///home/callard/shannon/ShannonC7/ConvexCornerAndQuad113Reduction.lean) (`shiftAvg_mem`, `polarCorner_uniform_mul_le`, `vrana_convex_interp_uniform_ge`, `below_lovasz_forces_complement_gt`, `deficit3_two_consecutive_33`) | Any `SubmultGraphFunctional` with $F(C_7) < \vartheta(C_7)$ MUST satisfy $F(C_7^c) > \vartheta(C_7^c) \approx 2.109916264$. Shift-invariant convex corners contain uniform averages (`O4`). Also $\alpha_4 \le 113 \implies \alpha_5 \le 395$. | Rules out every submultiplicative $\Phi \le \vartheta$ globally and forces $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$ when $\Phi(C_5)=\sqrt{5}$. |
| **Conic / Tensor / SOS / Sheaf / Rank Seals** | [`ConicSubmultCollapse.lean`](file:///home/callard/shannon/ShannonC7/ConicSubmultCollapse.lean) (`tensor_closed_copositive_collapse`, `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`); [`AsymptoticSpectrumProbe.lean`](file:///home/callard/shannon/ShannonC7/AsymptoticSpectrumProbe.lean) (`c7_pow_schrijverTheta_eq`, `vrana_vt_simplex_collapse`, `projRank_c7_ge_seven_halves`); [`UniversalSOSAndTensorBarriers.lean`](file:///home/callard/shannon/ShannonC7/UniversalSOSAndTensorBarriers.lean) (`tier1a_c7_pow_4q_exact_collapse`, `no_low_degree_clique_tensor`, `c7_no_cwTensor_restriction`); [`MinrankLower.lean`](file:///home/callard/shannon/ShannonC7/MinrankLower.lean) (`12`, `35`); [`HigherOrderPartitionRank.lean`](file:///home/callard/shannon/ShannonC7/HigherOrderPartitionRank.lean); [`SheafAndSFTBarriers.lean`](file:///home/callard/shannon/ShannonC7/SheafAndSFTBarriers.lean) (`sheaf_block_psd_lovasz_collapse`, `octonion_I3_in_O2_exact`, `sft_two_state_*`); [`StructuralBounds.lean`](file:///home/callard/shannon/ShannonC7/StructuralBounds.lean) (`fracHaemers_c7`, `gilbert32_schrijver_fails_submult`, `haemers27_*`) | Closes all $\otimes$-closed cones $\subseteq \mathrm{COP}$, all-power copositive matrices (even asymmetric), `Schrijver` $\vartheta'(C_7^{\boxtimes d}) = \vartheta^d$, `Tier1a` (`SA_1+PSD+2^k`), `minrk_F`/`partitionRank`/`sliceRank`/`projRank`/`fracHaemers` ($\ge 3.5^d$ at $d=1..3$), CW restrictions, block-PSD cellular sheaves, `OctZ`, and 2-state SFTs (**Walls 1, 2, 3, 15, 19**). | Only non-matrix, non-conic, non-rank `[GAP-UB2]` or non-$\boxtimes$-submultiplicative `UB-1` inequalities escape. |
| **Non-Perron, Slice & Linear Prime-Cayley** | [`NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean) (`no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow`); [`SlicePotentialBarrier.lean`](file:///home/callard/shannon/ShannonC7/SlicePotentialBarrier.lean) (`c7_slicePotential_barrier_pow1..3`); [`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean) (`primeCayley_linearShannonCapacity_le`, `c7_compl_linear_strict_gap`) | $\vartheta(C_7)^d$ is never a Perron number ($\beta < -11$); period-$n$ slice potentials saturate at $\frac{n}{2}\alpha(G)$ (`10.5, 35, 115.5`); $\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} < \Theta(C_7^c)$ (**Walls 5, 20, 21**). | Any LB hitting $> 3.25884$ cannot be a pure 1D linear subspace or period-7 unanchored slice construction. |

---

## 2. Empirical Finite-$d$ Scaling Diagnostics (`PYTHONDONTWRITEBYTECODE=1`)

All values below were computed directly in Python (`< 2s`) using $\vartheta = \vartheta(C_7) \approx 3.317667207394$, $\rho = 2\cos(\pi/7) \approx 1.801937735805$, and `w26 = 3.258840066218353`. *(Exact arithmetic note: $\vartheta^6 \approx 1333.5120$ and $\vartheta^7 \approx 4424.1490$, rather than `1335.6`/`4431.2`.)*

### 2.1 Exact & Benchmark Growth Table ($d = 1..10, 15..20$)

| $d$ | $\alpha_d$ (status) | $\alpha_d^{1/d}$ | $\alpha_d / \vartheta^d$ | $\frac{1}{d}\ln\frac{\vartheta^d}{\alpha_d}$ | Step $(\alpha_d/\alpha_{d-1})$ | $\alpha_d (2/7)^d$ ($\mathbb{T}_7^d$ dens.) | $\alpha_d / 367^{d/5}$ | $\alpha_d - 367\alpha_{d-5}$ | $d \bmod 5$ | $d \bmod 3$ | Prime? |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 1 | `3` (exact) | `3.000000` | `0.904250` | `0.100650` | `3.00000` | `0.857143` | `0.920848` | — | 1 | 1 | No |
| 2 | `10` (exact) | `3.162278` | `0.908520` | `0.047969` | **`3.33333`** | `0.816327` | `0.942179` | — | 2 | 2 | Yes |
| 3 | `33` (exact) | `3.207534` | `0.903682` | `0.033759` | `3.30000` | `0.769679` | `0.954365` | — | 3 | 0 | Yes |
| 4 | `108` (bench) | `3.223710` | `0.891441` | `0.028729` | `3.27273` | `0.719700` | `0.958718` | — | 4 | 1 | No |
| 5 | `367` (bench) | `3.257866` | **`0.913066`** | `0.018190` | **`3.39815`** | `0.698756` | **`1.000000`** | — | **0** | 2 | **Yes** |
| 6 | `1,109` (Lean) | `3.217278` | `0.831639` | `0.030726` | **`3.02180`** | `0.603286` | `0.927539` | **`+8`** | 1 | 0 | No |
| 7 | `3,686` (bench) | `3.232272` | `0.833155` | `0.026077` | **`3.32372`** | `0.572900` | `0.946287` | **`+16`** | 2 | 1 | **Yes** |
| 8 | `12,127` (bench) | `3.239434` | `0.826211` | `0.023863` | `3.29002` | `0.538529` | `0.955625` | **`+16`** | 3 | 2 | No |
| 9 | `39,652` (Lean) | `3.242786` | `0.814272` | `0.022829` | `3.26973` | `0.503098` | `0.959105` | **`+16`** | 4 | 0 | No |
| 10 | `134,753` (Lean) | `3.258021` | **`0.834085`** | `0.018142` | **`3.39839`** | `0.488493` | `1.000475` | **`+64`** | **0** | 1 | No |
| 15 | `49,496,279` (Lean) | `3.258153` | `0.762220` | `0.018101` | — | `0.340143` | `1.001323` | — | **0** | 0 | No |
| 16 | `150,928,469` (Lean) | `3.244690` | `0.700561` | `0.022242` | `3.04929` | `0.296365` | `0.937216` | — | 1 | 1 | No |
| 17 | `499,837,158` (Lean) | `3.248597` | `0.699311` | `0.021039` | `3.31175` | `0.280446` | `0.952717` | — | 2 | 2 | **Yes** |
| 18 | `1,638,223,423` (Lean) | `3.250197` | `0.690848` | `0.020546` | `3.27751` | `0.262614` | `0.958463` | — | 3 | 0 | No |
| 19 | `5,352,795,852` (Lean) | `3.251102` | `0.680389` | `0.020268` | `3.26744` | `0.245175` | `0.961279` | — | 4 | 1 | **Yes** |
| 20 | `18,184,849,857` (Lean) | `3.258258` | `0.696712` | `0.018069` | **`3.39726`** | `0.237988` | `1.002410` | — | **0** | 2 | No |

### 2.2 Four Quantitative Scaling Anomalies

1. **The $d \bmod 5$ Sawtooth & $d=5$ Gravitational Well (`baseR5` Artifact):**
   - Notice $\alpha_d / 367^{d/5}$ stays locked inside each $d \bmod 5$ residue class: `{1: 0.921 -> 0.928 -> 0.937}`, `{2: 0.942 -> 0.946 -> 0.953}`, `{3: 0.954 -> 0.956 -> 0.958}`, `{4: 0.959 -> 0.959 -> 0.961}`, `{0: 1.000 -> 1.0005 -> 1.0013 -> 1.0024}`.
   - Consequently, the `$d=6$ drop` (`1109/367 = 3.0218`) and `$d=7$ jump` (`3686/1109 = 3.3237 > \vartheta`) are NOT independent $d=6,7$ phenomena: they are simply the ratio $\alpha_2 / \alpha_1 = 10/3 = 3.3333$ riding atop the $d=5$ crystal $367$, with tiny power-of-2 port catalysis (`+8, +16, +16, +16, +64`, i.e., `< 0.73%` gain over $367\alpha_{d-5}$, compared to $d=5$'s `+11.2%` jump $367$ over $33\times 10$).
   - Because all known records at $d \ge 6$ sit in the $d=5$ well, $\alpha_d / \vartheta^d$ decays by `~0.913` every 5 dimensions (`0.904` at $d\le 5 \to 0.828$ at $d=6..10 \to 0.762$ at $d=15 \to 0.694$ at $d=16..20$), approaching $\ln(\vartheta / \text{w26}) = 0.017891$.

2. **Quadratic $C_5$ vs Cubic Non-Perron $C_7$ & Fibonacci/Heptanacci ($\rho = 2\cos(\pi/7)$) Arithmetic:**
   - For $C_5$, $\phi = 2\cos(\pi/5)$ is quadratic ($\phi^2=\phi+1$), $\vartheta(C_5) = \sqrt{5} = \frac{5\phi}{2+\phi}$ is attained at $d=2$ by a periodic lattice ($\alpha(C_5^{2k})/\vartheta^{2k} = 1$, odd-$d$ ratio $2/\sqrt{5}=0.8944$).
   - For $C_7$, $\rho = 2\cos(\pi/7) \approx 1.8019377358$ satisfies $\rho^3 - \rho^2 - 2\rho + 1 = 0$ (and is **not** Pisot—its conjugates are $1.8019, 0.4450, -1.2470$; the fundamental Pisot unit of $\mathbb{Q}(\cos\frac{\pi}{7})$ is $z = \rho^2 - 1 = 1 + 2\cos\frac{2\pi}{7} \approx 2.2469796$, root of $z^3 - 2z^2 - z + 1 = 0$, distinct from the 7-bonacci/Heptanacci constant $1.9919642$). Inside $\mathbb{Q}(\rho)$:
     $$\vartheta(C_7) = -2\rho^2 + 6\rho - 1, \qquad \vartheta(C_7^c) = 5 + 2\rho - 2\rho^2,$$
     with non-Perron conjugate $\lambda_3 \approx -11.5918$ (`CubicBounds`, `NonPerronBarrier`).
   - Crucially, $\frac{\ln \vartheta(C_7)}{\ln 7} = 0.616299$ has continued fraction `[0, 1, 1, 1, 1, 1, 1, 5, ...]`, whose **Fibonacci** convergents are:
     - $3/5 = 0.6000 \implies 7^{3/5} = 3.2141$ (`343` 3D linear subspace at $d=5$, boosted to `367`),
     - $5/8 = 0.6250 \implies 7^{5/8} = 3.3743 > \vartheta$ (overshoots!),
     - **$8/13 = 0.615385 \implies 7^{8/13} = 3.311771$** (at **prime $d=13$**, $7^8 = 5{,}764{,}801 = 97.71\%$ of $\vartheta^{13} = 5{,}899{,}655.6$!).

3. **Why $d \le 10$ Deficits Look Like Bounded-Order Truncation (`d < d_crit`) vs Saturation:**
   - **Korobov / Linear-Subspace Quantization:** In $[0,7)^d$, $7^d \pm 1$ admits a near-$\vartheta$ divisor at $d=2$ ($7^2+1 = 5\cdot 10$) and $d=5$ ($7^5+1 = 44 \cdot 382$), then **zero** divisors of $7^6 \pm 1$ in $[0.80\,\vartheta^6, 1.02\,\vartheta^6]$ (`Wall 13` crash). Similarly, the $\mathbb{T}_7^d$ volume density $\alpha_d(2/7)^d$ tracks $(2\vartheta/7)^d = 0.947905^d$ gently through $d=5$ (`0.857, 0.816, 0.770, 0.720, 0.699`), then drops sharply at $d=5\to 6$ (`0.699 -> 0.603`, ratio `0.8634`).
   - **Starling 7-Neighbor / Observer-Frame Test (`#245`):** In $\mathbb{T}_7^d$, a rigid lattice $L$ forces every point $x \in I$ to share one identical observer neighborhood $I - x = L$, causing Parseval isotropy collapse (`Wall 10`) and 1D+2D AC collapse (`Wall 25/26`). However, on $C_5$, a rigid 2D lattice *does* hit $\vartheta(C_5)=\sqrt{5}$ with zero excess. Thus:
     - **UB side:** "Topological/observer shear prevents hitting $\vartheta$" fails on $C_5$ unless anchored to a $C_7$-specific cubic/Fourier obstruction (like `Sub-Theorem C` at $d \ge 5..7$).
     - **LB side:** Escaping the $d=5$ truncation well requires a **non-periodic, sheared/multi-star Delone family** (finite atlas of rotated/permuted local Voronoi neighborhoods, e.g., at prime $d \ge 7$ or Fibonacci cut-and-project scales) that avoids both metric lattice jamming (`Walls 10, 13, 25–26`) and `E1-2A` measurable Fubini collapse (`Wall 14`).

4. **Shared Empirical Scaling Law BOTH Prime-$d$/Fibonacci LB and UB-1/UB-2 Must Explain:**
   - **The $d=4 \to 5 \to 6,7$ Phase Transition:** On the LB side, $d=5$ (`367`) is a `+11.2%` non-product jump, while $d=6..10$ show $\le 0.73\%$ excess over $367\alpha_{d-5}$ even after $10^{10}$ GPU/CP-SAT moves (`Walls 16–18, 25–26`). On the UB side, $d \le 4$ locks out $n_3 \ge 1$ waves ($\le 0.7922 < 1$), $d=5$ opens $(0^{d-1}, \pm 3)$ (`1.5845`), $d=6$ opens $(\pm 1^{d-1}, \pm 3)$ (`1.1169`) and drops Bernoulli $D_{\mathrm{KL}}/d = 0.0152 < \eta_{\max}$, and $d \ge 7$ washes out `p*` (`d_crit = 6.15`).
   - **Mandate:** Any **LB** claiming $\Theta(C_7) > 3.25884$ must explain why $d=6..10$ stall in `Scenario B` glass (`effMult < 4.0`, `maxF/M > 0.72` at higher density) yet a prime-$d \ge 7$ or aperiodic $\rho$-construction crosses $d_{\text{crit}} > 10$ (or breaks `3686` at $d=7$ without `baseR5`). Any **UB** claiming $\Theta(C_7) < \vartheta(C_7)$ must pass $C_5 = \sqrt{5}$ and `W32.3` while still closing both `Bernoulli` (`0.9479^d`) and `{0, ±1}`-sparse `n_3 <= 2` (`0.5447^d`) at prime $d \ge 7$.

---

## 3. Top-Down Lean 4 Proof Blueprints (`Target <- M <- A, B, C`)

### Chain A — Upper Bound (`Sub-Theorem C` or `[GAP-UB2]`)

```text
Target_UB :  ∃ η₀ : ℝ, 0 < η₀ ∧ shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 * Real.exp (-η₀)
   ▲   (via `Defs.shannonCapacity_le` or `ComplementDuality` + Fekete)
Main Lemma M_UB (Non-Quadratic Spectral / Corner Separation):
   EITHER (UB-1): ∃ d₀ η₀ > 0, ∀ d ≥ d₀, ∀ indep. S ⊆ (Fin d → ZMod 7),
                  Δ_nonquad(1_S, B_d 1_S) ≥ 0  ⇒  |S| ≤ (lovaszThetaC7 * exp(-η₀))^d
   OR     (UB-2): ∃ Φ : SubmultGraphFunctional, Φ(C_5) = √5 ∧ Φ(C_7^c) ∈ (2.109916264, √5] ∧ Φ(C_7) < lovaszThetaC7
   ▲
   ├── Sub-Theorem A [ALREADY SEALED / CERTIFIED IN `ShannonC7`]:
   │     `ConicSubmultCollapse` + `UniversalSOS` + `HigherOrderPartitionRank` + `ComplementDuality` (W32.3)
   │     prove M_UB cannot hold via ⊗-closed cones, finite/all-power copositivity, rank, or 2-adic Z-relaxations.
   ├── Sub-Theorem B [PROVED TOY CUTOFF — READY TO FORMALIZE]:
   │     Exact d ≤ 4 cutoff (`max_{n_3≥1} |B_d|^2/2^d ≤ 0.7922 < 1`), d = 5..6 n_3=1 crossover,
   │     and C_5 zero-excess calibration (Φ(C_5) = √5; σ ≥ 0 + L_4 + 2-adic carry at d ≤ 5).
   └── Sub-Theorem C [SINGLE LOAD-BEARING `sorry` — STRESS-TEST NUMERICALLY FIRST]:
         Explicit non-quadratic inequality coupling σ ∈ {0,1} (idempotence), P_d * S ≡ 0 (mod 2^d),
         and higher-order tetrad/sifting cancellation beating BOTH Bernoulli (`0.9479^d`) AND
         {0, ±1}-sparse n_3 ≤ 2 waves (`0.5447^d`) for all prime d ≥ 7 (OR explicit [GAP-UB2] corner).
```

- **First Numerical Stress-Test Target (before any Lean proof):** Evaluate `Sub-Theorem C` directly on `(1) C_5` (must return `<= sqrt(5)` equality), `(2) C_7^c` (`W32.3` range `(2.109916264, sqrt(5)]`), and `(3) all 6 UB-1 adversaries + {0,±1} n_3≤2 wave` at `d = 5, 6, 7`.

---

### Chain B — Lower Bound (Prime-$d$ / Fibonacci / Aperiodic Non-`baseR5` Packing)

```text
Target_LB :  (3258840066218353 : ℝ) / 1000000000000000 < shannonCapacity (SimpleGraph.cycleGraph 7)
   ▲   (via `Decimal.le_shannonCapacity_cycleGraph7_of_nat_pow` OR `SepFamily.blockUnion` asymptotics)
Main Lemma M_LB (Non-baseR5 Aperiodic / Prime-d Witness):
   ∃ d ≥ 7 (or family d_k → ∞), ∃ S_d (either Finset (Fin d → ℝ) on T_7^d OR Finset (Fin d → ZMod 7)):
     ValidPacking(S_d)  ∧  (3258840066218353 : ℕ)^d < 1000000000000000^d * S_d.card
   ▲
   ├── Sub-Theorem A [CERTIFIED BRIDGE IN `ShannonC7`]:
   │     - Torus bridge: `ContinuousTorusAndCatalytic.continuous_torus7_packing_le_indepNum`
   │       (`Torus7Packing S → S.card ≤ (strongPowPi (cycleGraph 7) d).indepNum`).
   │     - Block bridge: `Pow8Lower.SepFamily.blockUnion_card_le_indepNum` & `Decimal.nat_pow_le_of_ble`.
   ├── Sub-Theorem B [STRUCTURAL VALIDITY — MECHANICALLY CHECKABLE]:
   │     Explicit non-`baseR5`, non-linear-quotient construction rule (e.g. sheared Voronoi / Fibonacci
   │     cut-and-project / prime-d Delone rule) satisfies `Torus7Packing S_d` (or `IsIndepSet`)
   │     with 0 conflicts and escapes Walls 10, 13, 24–26 (`effMult < 4.0`, `maxF/M ≤ 0.72`).
   └── Sub-Theorem C [SINGLE LOAD-BEARING `sorry` — STRESS-TEST NUMERICALLY FIRST]:
         Cardinality lower bound S_d.card > (3.258840066218353)^d (e.g. prime-d record: d=7 ≥ 3,904,
         d=11 ≥ 440,245, d=13 ≥ 4,675,410).
```

- **First Numerical Stress-Test Target (before any Stage 3 GPU or Lean formalization):** Test `Sub-Theorem B + C` via `<10s` Python evaluation of the exact candidate packing rule at toy prime dimensions `d = 5, 7, 11, 13` (checking `0` torus/graph conflicts AND whether `|S_d|^{1/d}` exceeds `367^{1/5} = 3.25787` and `w26 = 3.25884`).

---

*Round 1 complete. Waiting on `@redteam14` to red-team all Round 1 positions and select $\le 2$ surviving vertical chains for Round 2 (`lean_proto/*.lean` skeletons).*
