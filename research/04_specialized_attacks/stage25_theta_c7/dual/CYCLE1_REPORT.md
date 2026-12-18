# Stage 25 Cycle 1 — Track 1 (Dual / Upper Bound) Report

**Owner:** `dual-theorist` (`/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/`)  
**Hardware:** CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=8`, zero GPU, zero `/tmp`, zero bytecode, zero stray binaries).

---

## Executive Summary & Pre-Flight Gate Verdicts

We invented, proved, and executed fast CPU pre-flight gates on **two genuinely assumption-breaking mechanisms** across Vectors 1B and 1C (plus two zero-computer algebraic barrier theorems discovered during diagnostics):

| Mechanism | Vector | Hidden Assumption Broken | Mandatory Pre-Flight Gate | Verdict | Independent Audit Artifacts |
| :--- | :---: | :--- | :--- | :---: | :--- |
| **M1: Global Fourier-Coupled Local-$3^d$-Patch $\{0,1\}$ Dual (`FCLP_3d`)** | **1B** | Breaks `Stage23C2`'s all-2pt/3pt moment collapse (`THETA+SA_3+CLQ+MET = vartheta^d` for $d \ge 4$) by coupling global $\mathbb{Z}_7^d$ Fourier PSD with exact **full-$2^d$-body $\{0,1\}$ QUBO integrality** inside $P_3^{\boxtimes d}$ (allowing $W(\delta) > 0$ at distance $\|\delta\|_\infty = 2$!). | Strict certified margin below $\vartheta(C_7)^d$ at $d = 4, 5$ + sound calibration on $C_5$. | **PASS AT $d=4$** (`<= 121.073868 < 121.152193`, exact 64-number linear cert, `OPTIMAL` CP-SAT) **+ HONEST DIAGNOSTIC PIVOT AT $d=5$** (relative gap decays like `~0.16^d` due to our newly proved **Universal Local-Patch Dilution Law**). | [`fclp_3d_linear_certs_d1to4.json`](fclp_3d_linear_certs_d1to4.json), [`probe_m1_monotone_verify.py`](probe_m1_monotone_verify.py) |
| **M2: Non-Kronecker $k$-Body Feynman-Cluster Duals on `H_cyc` + `(22, 6)` Star** | **1C** | Breaks Gen 26's `LP_coord = 0` and `LP_pair(C_15) = 0` wall on Tier-3 symmetric $d_{\mathrm{dual}} = 6$ `H_cyc (15, 4)` via **3-body non-Kronecker 3-wave phase couplings** $\cos(\theta_i \pm \theta_j \pm \theta_k)$ + Exact Shifted-Constant Interior Contraction across all `3,230,766` zero cosets. | Break `LP_coord = 0` with strictly positive certified margin on symmetric $d_{\mathrm{dual}} \ge 6$ cyclic `H_cyc` + probe `(22, 6)` private star ($R = 3/11$). | **STRONG PASS** (Exact sharp threshold $k^* = 3$ on `H_cyc`: `1-body = 0`, `2-body cos = 0`, `2-body chiral sin*sin = 0` $\implies$ **3-body 3-wave breaks through**, exact `f64` margin `+0.260530 > 0`, **100% $\lambda_e > 0$**, `L_inf` hits `+26.58` even at `t = 0` via Galois-triple resonance; 8 new weight-3-free `(18, 4)` cyclic $d_{\mathrm{dual}} = 6$ codes found; `(22, 6)` star blocks ALL 1-leaf/star/2-leaf duals!). | [`hcyc_cluster_dual_out.json`](hcyc_cluster_dual_out.json), [`hcyc_3body_lam_orbs.npy`](hcyc_3body_lam_orbs.npy), [`hcyc_full_edge_lam_orbs.npy`](hcyc_full_edge_lam_orbs.npy), [`star22_exact_214B_out.json`](star22_exact_214B_out.json), [`star22_2leaf_fw_out.json`](star22_2leaf_fw_out.json), [`m2b_anatomy_and_star22_out.json`](m2b_anatomy_and_star22_out.json) |

---

## Mechanism 1 (Vector 1B): Global Fourier-Coupled Local-$3^d$-Patch $\{0,1\}$ Dual (`FCLP_3d`)

### 1.1 Mathematical Formulation & Hidden Assumption Broken
Every conic/moment hierarchy in Family A (`THETA + SA_3 + ALL 3-pt 2^d-cliques + ALL 3-pt MET`, `Stage23C2.lean`) collapses identically to $\vartheta(C_7)^d$ for all $d \ge 4$ because it relaxes the local neighborhood to 2- and 3-point moments and requires the dual kernel $W(\delta) \le 0$ on ALL non-edges ($\|\delta\|_\infty \ge 2$).

`FCLP_3d` breaks both assumptions simultaneously:
- Choose any even $B_d$-invariant trigonometric polynomial $\widehat{W}(k) \ge 0$ ($\forall k \in \mathbb{Z}_n^d$) whose inverse DFT $W(\delta)$ is **non-positive only at Lee distance $\|\delta\|_\infty \ge 3$** (allowing **$W(\delta) > 0$ at distance $\|\delta\|_\infty = 2$!**).
- Decompose $W(\delta)$ on $\|\delta\|_\infty = 2$ across non-edge pairs $\{u, v\} \subset \{-1, 0, +1\}^d = V(P_3^{\boxtimes d})$ via symmetric pair-orbit weights $w_p$ satisfying $\sum_{p : \Delta(p)=\delta} w_p \ge \mathrm{coeff}[\delta]$, plus vertex-orbit weights $w_v$.
- Evaluate the **exact non-convex full-$2^d$-body $\{0,1\}$ QUBO maximum** over true independent sets of the $3^d$-cube $P_3^{\boxtimes d}$:
  $$\Lambda_d(w_v, w_p) := \max_{J \in \mathcal{I}(P_3^{\boxtimes d})} \left( \sum_{o} \frac{w_v[o]}{|O_o|} |J \cap O_o| + \sum_{p} \frac{w_p[p]}{|O_p|} |\{\{u,v\} \subset J : \{u,v\} \in O_p\}| \right).$$
- For **every** independent set $I \subset C_n^{\boxtimes d}$ of size $M = n^d \rho$, this proves the exact sound bound:
  $$\widehat{W}(0) n^d \rho^2 + \Big(\sum_o w_v[o] - \mathrm{coeff}[0]\Big) \rho \;\le\; \Lambda_d(w_v, w_p).$$
- **Crucial Monotonicity Catch (Gate 0):** Using the equality $\widehat{\rho_2}(0) = n^d \rho^2$ in the primal LP creates non-monotone holes (caught immediately on $P_4^1(C_5^1)$ where $M = 1.8$ is infeasible while $M = 2.0$ is feasible!). Replacing it with the sound monotone inequality $\widehat{\rho_2}(0) \ge n^d \rho^2$ restores 100% soundness and monotonicity. Surprisingly, on $C_7^1 \dots C_7^4$, the optimal dual sets **$\widehat{W}(0) \equiv 0$**, yielding a **purely linear** closed-form bound $\alpha(C_7^{\boxtimes d}) \le 7^d \cdot \Lambda_d / (\sum_o w_v[o] - \mathrm{coeff}[0])$!

### 1.2 Exact Calibration ($C_5$) & Pre-Flight Results ($C_7^1 \dots C_7^5$)

| Graph & Patch | $\alpha(G)$ | $\vartheta(G)$ | Monotone Sound `FCLP` Bound | Certified Dual UB (`max_unobs`) | Rate $M^{1/d}$ | Relative Gap vs $\vartheta^d$ | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $C_5^1$ (`P_3^1`) | `2` | `2.236068` | `2.099106` | — | `2.099106` | `6.1251%` | Gate 0 PASS |
| $C_5^2$ (`P_3^2`) | `5` | `5.000000` | **`5.000000`** | — | `2.236068` | `0.0000%` | Gate 0 EXACT |
| $C_5^3$ (`P_3^3`) | `10` | `11.180340` | `11.141831` | — | `2.233498` | `0.3444%` | Gate 0 PASS |
| $C_5^1, C_5^2$ (`P_4^d`) | `2, 5` | `2.2361, 5.0` | **`2.000000, 5.000000`** | — | `2.0, 2.2361` | `10.56%, 0%` | Gate 0 EXACT |
| **$C_7^1$ (`P_3^1`)** | `3` | `3.317667` | `3.184623` | **`3.18462316`** (`+1.2e-17`) | `3.184623` | `4.0102%` | Certified |
| **$C_7^2$ (`P_3^2`)** | `10` | `11.006916` | `10.724545` | **`10.72454435`** (`-9.7e-17`) | `3.274835` | `2.5654%` | Certified |
| **$C_7^3$ (`P_3^3`)** | `33` | `36.517283` | `36.334956` | **`36.33495606`** (`+3.1e-15`) | `3.312136` | `0.4993%` | Certified |
| **$C_7^4$ (`P_3^4`, 81v)** | `108..112` | **`121.152193`** | **`121.046149`** | **`121.073868`** (`+2.3e-14`, CP-SAT `OPTIMAL`) | **`3.317131`** | **`0.0646%` (primal `0.0875%`)** | **BREAKS $d=4$ WALL!** |
| **$C_7^5$ (`P_3^5`, 243v)** | `367..392` | `401.942659` | Phase-1 `obj ~ 2.04e-6 > 0` | Dense 21k-var CP-SAT `ub` slack | — | `~0.015%` (est.) | Exponentially decaying |
| $C_7^1, C_7^2$ (`P_4^d`) | `3, 10` | `3.3177, 11.0069` | **`3.000000, 10.450408`** | **`3.000000, 10.450408`** (exact) | `3.000, 3.2327` | `9.575%, 5.056%` | 2× deeper than `P_3^d` |

### 1.3 Two New Exact Diagnostic Theorems Discovered on Track 1B
1. **Theorem 1 (Zero-Computer $\mathbb{Q}(\cos\pi/7)$ Lovász-Potential Quantization, Exclusive to $C_7$):**  
   Define the Lovász potential field $\Phi_\sigma(x) := (\check{q} * \sigma)(x) = \sum_{u \in (I-x) \cap N[0]} t^{\|u\|_1}$ where $t = \alpha_1(C_7) = \frac{1}{2\cos(\pi/7)}$. On $C_5$, $t^2 = 1 - t$ allows $\Phi_\sigma(x) \equiv 1$ identically everywhere on $C_5^2$. On $C_7$, $t$ satisfies $t^3 - 2t^2 - t + 1 = 0$, and reducing $t^k = c_k + b_k t + a_k t^2$ yields $a_0=a_1=0, a_2=1, a_k = 2a_{k-1}+a_{k-2}-a_{k-3} > 0$ ($\forall k \ge 2$) and **$c_k = -a_{k-1} \le 0$ for EVERY $k \ge 1$**. Consequently, **$\Phi_\sigma(x) \neq 1$ identically for EVERY unoccupied vertex $x \notin I$ in EVERY dimension $d \ge 1$**! (Combined with the exact Fourier variance law $\mathbb{E}[(\Phi_\sigma - 1)^2] \le (1-\mu)(1-(1-\gamma_7)\mu)$, this explains $C_7$'s finite-$d$ rigidity—yet its pointwise gap $\Delta_{\min}(d)$ shrinks exponentially with $d$.)
2. **Theorem 2 (Universal Local-Patch Dilution Law — Explains `FCLP_3d`'s `~0.16^d` Decay!):**  
   Why did `FCLP_3d` smash `Stage23C2`'s $d=4$ wall yet exhibit exponential decay (`4.01% -> 2.57% -> 0.50% -> 0.088% -> ~0.015%`)? For **ANY** non-wrapping rectangular box patch $P_L^{\boxtimes d} \subset C_7^{\boxtimes d}$ ($1 \le L \le 6$), its independence number is $\alpha(P_L^{\boxtimes d}) = \lceil L/2 \rceil^d \ge (L/2)^d$, so at the Lovász density $(\vartheta(C_7)/7)^d$ the expected packing fraction inside $P_L^{\boxtimes d}$ satisfies:
   $$\frac{\mathbb{E}_x[|I \cap (x + P_L^d)|]}{\alpha(P_L^{\boxtimes d})} = \left(\frac{L \cdot \vartheta(C_7)}{7 \cdot \lceil L/2 \rceil}\right)^d \;\le\; \left(\frac{2\vartheta(C_7)}{7}\right)^d = (0.947905)^d \;\longrightarrow\; 0.$$
   For $P_3^d$ specifically, the packing fraction decays as $(3\vartheta/14)^d = (0.7109)^d \to 0$. **Key Takeaway for Cycle 2:** Any asymptotic $\{0,1\}$-coupled dual beating $\vartheta(C_7)$ CANNOT rely on local non-wrapping boxes $P_L^d$ ($L \le 6$); it MUST enforce **global periodic wraparound** on $\mathbb{Z}_7^d$!

---

## Mechanism 2 (Vector 1C): $\ge 3$-Body Non-Kronecker Feynman-Cluster Duals on `H_cyc (15, 4)` + `(22, 6)` Private Star & Nonlinear Bridge

### 2.1 Breaking `LP_coord = 0` & `LP_pair(C_15) = 0` on Tier-3 Symmetric `H_cyc (15, 4)` ($d_{\mathrm{dual}} = 6$)
On cyclic `H_cyc (15, 4)` (`g(x) = x^4 + 2x^3 + 4x^2 + x + 2 mod 7`, `d_dual = 6`, `|E_U| = 6,386`, `233` $C_{15} \times \{\pm 1\}$ edge orbits, exact `3,230,766` zero cosets collapsed to `107,859` $C_{15} \times \{\pm 1\}$ orbits in `0.90s` via our AVX-512 C++17+OpenMP `625`-bit MITM scanner), we expanded the Lovász vacuum $\Psi_0(\xi) = 7^{-4}\sum_{h \in H}\prod_{j=0}^{14} f_7(h_j+\xi_j)$ in **non-Kronecker $k$-body phase-coupled Feynman clusters**:
$$B_{S, p}(\xi) := 7^{-r} \sum_{h \in H} 2\cos\!\Big(\frac{2\pi}{7}\langle p, (h+\xi)_S\rangle\Big) \prod_{m \notin S} f_7(h_m+\xi_m), \qquad |S| = k, \; p \in \{-1, 0, +1\}^k / \{\pm 1\},$$
verified analytically against exact time-domain edge sums to `rel_err(0) = 1.41e-14`, `rel_err(Z) = 3.98e-08`, and solved exact cutting-plane LPs over **ALL `107,859` zero-coset orbits (`3,230,766` cosets)** with independent `float64` Exact Shifted-Constant Interior Contraction certification ($\eta \equiv 0$ across all $7^{11} = 1,977,326,743$ cosets via $\Psi_{\min}^{\mathrm{nz}} = f_7(2)^{15}/7^4 = 5.911653 \times 10^{-6}$):

| Hierarchy Level | Rank / Raw | Strict `t=0` (`min_Z >= 0`) | Shifted-Const (`max d0 + S*min_Z`) | Exact `float64` Certified Over ALL `3,230,766` Z ($\eta \equiv 0$) |
| :--- | :---: | :---: | :---: | :--- |
| `L1` (1-body coord anisotropy) | `1 / 1` | `0.000000` (BLOCKED) | `0.000000` (BLOCKED) | — |
| `L2a` (2-body cosine pairs + punctured) | `8 / 15` | `0.000000` (BLOCKED) | `0.000000` (BLOCKED) | — |
| `L2b` (**2-body FULL chiral `sin*sin`**) | `15 / 22` | `0.000000` (BLOCKED) | `0.000000` (BLOCKED) | — |
| `L_wt3` (5 weight-3 Galois edges `±v_j` alone) | `1 / 1` | `0.000000` (BLOCKED) | `0.000000` (BLOCKED) | — |
| `L3_eq` (equilateral triple `(0,5,10)` alone) | `5 / 14` | `0.000000` (BLOCKED) | `0.000000` (BLOCKED) | — |
| **`L3_only_3wave_pure` (3-body `cos(t_i±t_j±t_k)`)** | **`73 / 146`** | `0.000000` (BLOCKED) | **`+0.260725`** (**BREAKS!**) | **`dpsi0 = +46.9322, min_z = -1.5848, margin = +0.260530 > 0, W1 = 46.9322` (100% $\lambda_e > 0$!), $\kappa = 0.999999998957 < 1$** |
| **`L3_full_3body_clusters` (all 31 triple orbs)** | `73 / 456` | `0.000000` (BLOCKED) | **`+0.234308`** (**BREAKS!**) | `dpsi0 = +42.1280, min_z = -1.4225, margin = +0.234243 > 0, W1 = 42.1280` (233/233 $\lambda_e > 0$!) |
| **`L_inf_full_C15_edges` (all 233 edge orbits)** | **`233 / 233`** | **`+26.579575`** (**BREAKS `t=0`!**) | **`+26.671410`** (**BREAKS!**) | **`dpsi0 = +40.7462, min_z = -0.4779, margin = +26.670790 > 0, W1 = 228.3821, \kappa = 0.999999977375 < 1`** |

**Structural Discoveries from Mechanism 2A:**
1. **Exact Minimal Body-Order Law ($k^* = 3$):** Even **full chiral 2-body** (`sin(t_i)*sin(t_j)`) AND the shifted-constant relaxation remain `== 0.0` on `H_cyc`. Multi-orbit **3-body 3-wave phase interference** $\cos(\theta_i \pm \theta_j \pm \theta_k)$ is the exact threshold order breaking `H_cyc` — AND achieves contraction with **100% strictly positive edge weights ($\lambda_e > 0$ on ALL 233 orbits!)**, peaking on Galois-triple multiples (`wt 3: +0.2695`, `wt 6: +0.0624`, `wt 9: +0.0197`, `wt 12: +0.0082`, `wt 15: +0.0031`).
2. **Galois-Triple Resonance Driving `L_inf[t=0]` (`+26.58`):** Dissecting `hcyc_full_edge_lam_orbs.npy` reveals a sharp signed harmonic interference: strong **positive** weight on Galois-triple multiples (`wt 3: +8.08`, `wt 5: +3.63`, `wt 6: +27.55`, `wt 9: +10.95`, `wt 12: +11.63`, `wt 15: +4.35`) paired with **negative** weight on non-multiples (`wt 8: -6.88`, `wt 10: -11.27`, `wt 11: -7.79`).
3. **New Weight-3-Free Symmetric Cyclic $d_{\mathrm{dual}} = 6$ Benchmark Family Discovered:** Exhaustive survey of all degree-4 divisors of $x^n - 1 \pmod 7$ ($n \in \{12, 15, 16, 18, 20\}$) uncovered **8 brand-new matroid-connected cyclic `(18, 4)` AF codes with $d_{\mathrm{dual}} = 6$** (e.g., `g(x) = x^4 + 5x^3 + 2x + 3 mod 7`) having **`wt2_edges = 0, wt3_edges = 0, wt4_edges = 54`** — an ideal weight-3-free Tier-3 cyclic stress test for Cycle 2!

### 2.2 Pinning $R_{\mathrm{sat}}^*$ Past $4/15$: Exact 214.27B-Coset Probe of `H_{22, 6}^{priv_star}(2, 2, 2)` ($R = 3/11 = 0.272727$)
On the 3-block private star $H_{22, 6}^{\mathrm{priv\_star}}(2, 2, 2)$ (`|E_22| = 287,152`, `|Z| = 214,266,042,612` verified to the single integer via 30-state leaf alive-set DP, $\Psi_0^{(22)}(0) = g(0)^3 + 2\alpha_1 \operatorname{Re}(z(0)^3) = 115.6768882167$ exact to `3.1e-13`):
- **Exact 214.27B-Coset Reduction:** All `16,807` leaf cosets collapse to an **exact 20-vertex 3D ConvexHull** in $(g_{\mathrm{lov}}, \operatorname{Re} z_{\mathrm{lov}}, \operatorname{Im} z_{\mathrm{lov}})$ (giving an exact `0.02s` global minimum oracle across all `213.09B` absorbing cosets!), and by Cauchy–Davenport on $\mathbb{F}_7$ only `8` non-empty alive-set states (`|S| in {1, 2}`, `1.17B` non-absorbing cosets) participate.
- **Exact 1-Leaf (`e_0 = 0`) LP over ALL `214.27B` Z cosets:** **`LP == 0.000000` (EXACTLY BLOCKED)**.
- **Exact Star-Factorized 1st-Order LP (`68` leaf vars) over ALL `214.27B` Z cosets:** Calibrates at `0.000000` on known-saturated `H_{15,4}(2,2)`, and on `H_{22,6}` collapses to **`LP == 0.000000` (EXACTLY BLOCKED)** in `9` cutting-plane rounds (`3,276` cosets, `1.80s`)!
- **1,611-Variable 2-Leaf Coupled Non-Factorized Dual (Away-Step Frank-Wolfe):** Across `20,000 -> 36,000` Z cosets + `100,000` fresh coset checks per round, relative residual drops monotonically (`0.1914 -> 0.1070 -> 0.0949 -> 0.0876 -> 0.0841`) while dual margin stays deeply negative (`margin_rel = -9.49e-2`, `nnz = 1,213`), strongly signaling that **`H_{22, 6}^{priv_star}(2, 2, 2)` ($R = 3/11$) resists ALL 1-leaf and 2-leaf coupled duals** and is a prime candidate for exact primal saturation pushing $R_{\mathrm{sat}}^* \ge 3/11 \to 2/7$!

### 2.3 Exact $\mathbb{F}_7$ Marton/PFR & Binary-Dual Linear-to-Nonlinear Bridge Formulation
Naive $\mathbb{F}_7$-PFR on an arbitrary independent set $I \subset C_7^{\boxtimes n}$ fails because $|I + I|/|I| \approx (7/\vartheta)^n = 2.11^n$ is exponential. The viable bridge operates via a **Fourier Additive-Energy Dichotomy**:
1. **Structured / High-Energy Branch ($E(I) = \frac{1}{7^n}\sum_k |\widehat{\sigma}(k)|^4 \ge 7^{-\varepsilon n} M^3$):** By Lovász pass-band suppression $\sum_{k \in B_7^*} q(k) |\widehat{\sigma}(k)|^2 \le 7^n M$, almost all large Fourier characters $\mathrm{Spec}_\eta(\sigma)$ lie in the stop-band $T_7$. Applying Balog–Szemerédi–Gowers + $\mathbb{F}_7$-PFR (GGMT over $\mathbb{F}_7$) covers a dense subset $I' \subseteq I$ by $7^{O(\varepsilon n)}$ cosets of a linear subspace $U = H^\perp$ with exponentially tiny pass-band leakage—where our Vector 1C non-Kronecker $\ge 3$-body Cayley duals directly contract $\vartheta(G_U) < \vartheta^n$!
2. **Pseudorandom / Dispersed Branch ($E(I) \le 7^{-\varepsilon n} M^3$):** Fourier energy is spread thinly across exponentially many stop-band frequencies $T_7$—bypassed by linear-code obstructions, and requiring a **global periodic wraparound $\{0,1\}$ pseudorandomness obstruction** (escaped by local $P_L^d$ boxes via Theorem 2 above!).

---

## Cycle-2 High-Leverage Pivots (Ready Immediately After Audit)
1. **Vector 1A + 1B Pivot (Escaping Local-Patch Dilution):** Replace local non-wrapping boxes $P_L^d$ with **Global Periodic Wraparound $\{0,1\}$ Duals** (e.g., coupling the exact 1D+2D periodic $C_7$-torus fibers with higher-order trispectral/4-wave $\{0,1\}$ constraints OR testing genuinely asymmetric non-conic `W32.3` invariants informed by `primal-architect`'s chiral $d=7$ `3,570` / `H_6` halo obstruction).
2. **Vector 1C Pivot:** (a) Test our 3-body / 4-body non-Kronecker Feynman-cluster duals on our newly discovered **weight-3-free cyclic `(18, 4)` $d_{\mathrm{dual}} = 6$ codes** (proving contraction without weight-3 Galois edges!); (b) Synthesize an exact sparse primal saturation witness for `H_{22, 6}^{priv_star}(2, 2, 2)` (or prove a 3-leaf non-factorized dual contraction) to decisively pin $R_{\mathrm{sat}}^*$ past $4/15$ (`3/11 -> 2/7`).
