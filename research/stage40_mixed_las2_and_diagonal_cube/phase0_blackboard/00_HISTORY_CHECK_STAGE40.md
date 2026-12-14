# Stage 40 Phase 0 (Beat 0A) — 39-Stage Historical Deduplication & Asset Excavation

**Author:** `theory-integrator` (Chair 4 — Living Theory Map & Historical Memory)  
**Charter:** [CHARTER_STAGE40.md](file:///home/callard/shannon/research/stage40_mixed_las2_and_diagonal_cube/CHARTER_STAGE40.md) (`main` at `2398a87`, Rev 94)  
**Prior Audits & Synthesis:** [STAGE39_REPORT.md](file:///home/callard/shannon/research/stage39_residual_frontier/STAGE39_REPORT.md) · [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md) · [AUDIT_B_REPLAY_NEON.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_B_REPLAY_NEON.md) · [00_HISTORY_CHECK_STAGE39.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase0_blackboard/00_HISTORY_CHECK_STAGE39.md)

---

## 0. Honest Certified Corridor & Permanent Methodological Guardrails

**Certified Ground Truth (`corridor_moved = False` across Stages 1–39):**
$$3.258840066218353\;\text{[Pure-Kernel Lean 4: }\texttt{ShannonC7/Main.lean}\text{, 74 files, 20,010 thms, 0 sorry]} \;<\; 3.2588407547461085\;\text{[Audited }d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$
- Pure-kernel Lean 4 ground truth (read-only): [Main.lean](file:///home/callard/shannon/ShannonC7/Main.lean).
- Audited external lower checkpoint ($d=700$, read-only): [CYCLE23_PRIMAL_REPORT.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle23_recovery/CYCLE23_PRIMAL_REPORT.md).

**Permanent Audit-Hardened Methodological Guardrails (Non-Negotiable for ALL 4 Moves):**
1. **Schrijver $\vartheta'$ is NOT $\boxtimes$-submultiplicative** (Sason 2024–25: $\vartheta'(G) < \Theta(G)$ on a 32-vertex Tanner graph; Stage 39 Audit A `F9`, [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L134-L145)). Never cite $\vartheta'_w(G_0)^{1/d_0}$ as an asymptotic ceiling; only Lovász $\vartheta_w^{1/d_0}$ is multiplicative (`\vartheta'(C_q^{\boxtimes n}) = \vartheta(C_q)^n` holds only because the optimal primal is nonnegative).
2. **Every primal continuous-packing claim MUST define an explicit torus map into $(\mathbb{R}/3.5\mathbb{Z})^n$** (Stage 39 Audit A `F8` refuting `T3-2`'s undefined Euclidean Meyer density map, [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L126-L132)) AND pass **Gate G1** ($C_5^{\boxtimes 2m} = \sqrt{5}$) + **size-matched random-MIS null** (`A38-3`, [STAGE38_REPORT.md](file:///home/callard/shannon/research/stage38_full_frontier_attack/STAGE38_REPORT.md)).
3. **Every Move 2 functional candidate MUST pass the four paper gates:** $\overline{K_m} = m$, $C_5 = \sqrt{5}$, $F(\overline{C_7}) > \bar\vartheta(C_7) = 2.1099162642$ (or $F(C_7) < 3.3176672074$), and $\boxtimes$-submultiplicativity.

---

## 1. Move 1 — Mixed-Pair-Supported `Las_2` on $G_{27}^{\boxtimes n}$ & $C_7^{\boxtimes n}$

### 1.1 Exact Closed History (DO NOT REPEAT)
- **`T1-OR-SEAL` + `Consequence A39-1` (Stage 39 Headline, 100% Verified):** Any signed `Las_2` moment vector on $G^{\boxtimes n}$ whose $y_2$ vanishes on every OR-product edge (mixed edge/non-edge pairs) is unconditionally capped at $\vartheta(K_1 \sqcup G[N_{\overline{G}}(0)])^n = 2^n (C_5), 3^n (C_7), 7^n (G_{27})$ ([T1_LAS2_G27_AND_OMEGA_LOW.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase1_targets/T1_LAS2_G27_AND_OMEGA_LOW.md), [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L60-L76)). **Killed forever:** ALL Lovász-shaped prefixes ($Y_1^{\otimes n}$, rescalings, `gen18–20`, `#751`'s $Y_{n,2}$).
- **Flat-mixing primal (`G_flat = 1 - \eta^{\otimes n}`):** Places $y_2$-mass on mixed pairs, but dies at `Las_2` (`D1-1`, [STAGE35_REPORT.md](file:///home/callard/shannon/research/stage35_chiral_flux_sos_exact/STAGE35_REPORT.md)).
- **1D-product 3-point kernels on fixed 2-point prefix $X$:** Sealed by `T1-POLYTOPE-SEAL` (`min s_0 = 1.539628 > 1` on `[3.25884, \vartheta_7]`, $\theta_{\mathrm{crit}} = 3.073669$; exact trig identity `-(2 + 2\cos(\pi/7)) = -3.80193774`, Stage 39 `B39-1`).
- **Fixed-weight $\Omega_{\mathrm{low}}$ duals:** Explode on $C_5^{\boxtimes 3}$ (`38.0197` at $y \le 1$, `T1-4`). Conversely, the **Zero-Mode Cube $\mathcal{Z}_n$** (`20`-irrep blocks on $G_{27}$, `k_ne = 1` rows on $C_7$) captures **`77.7%`** of $C_5^{\boxtimes 3}$ (`B39-3`), **`94.82%`** of $C_7^{\boxtimes 2}$ (`T1-5`), and **`96.35%`** of $G_{27}^{\boxtimes 2}$ (`T1-2`).

### 1.2 Reusable Stage 34 $W(E_6) \wr S_n$ Assets & BRAND-NEW Excavation of `G_27^3` Mixed-Pair Mass!
Stage 34 built exact `W(E_6)` (`|W(E_6)| = 51,840`, 2-class Bose–Mesner algebra on `G_27 = SRG(27,10,1,5)` with pair relations `{D, E, N}` of degrees `(1, 10, 16)`) Wedderburn machinery ([S34_1_LEVEL2_FULL_K2.md](file:///home/callard/shannon/research/stage34_k2_hoc_spectral/phase2_track1/S34_1_LEVEL2_FULL_K2.md), [solve_g27_cube_full_las2.py](file:///home/callard/shannon/research/stage34_k2_hoc_spectral/phase2_track1/solve_g27_cube_full_las2.py), [s34_1_receipts.json](file:///home/callard/shannon/research/stage34_k2_hoc_spectral/phase2_track1/s34_1_receipts.json)):
- **1-copy pair sectors:** `D(27), E_+(135), I_+(216), E_-(135), I_-(216)` decompose into **10 real irreps** `(1, 6, 15, 15, 20, 24, 30, 60, 64, 81)` (`116` 4-tuple orbits, Parseval error `2.19e-14`).
- **Certified finite-$n$ trajectory on $G_{27}^{\boxtimes n}$** ($\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}} = 7 < 9 = \vartheta(G_{27})$):
  - $n=1$: `6.000`; $n=2$: `FULL Las_2 = 42.621132` (`6.5285^2 < 49`, `ONLY 20-blocks = 44.0239`, `NO 20-blocks = 81.985 > 81`);
  - $n=3$ (`19,683`v, `5,195` orbits: `I_1=1, I_2=6, I_3=84, I_4=5,104`; `195` blocks max `150×150`): unshifted `FULL Las_2 = 360.833` (`7.1193^3 > 343`), strict-PD rational certificate `w1 = 356.237799` (`7.0889^3`), dual UB `360.94–367.61` (top dual block `(20,20,20)`, `dim 150`, `trace = 25,658`).
- **NEW PHASE-0 EXCAVATION (Exact `I_2` Mixed-Pair Distribution of Stage 34's Strict-PD Witness [g27_cube_las2_strict_pd_num.npy](file:///home/callard/shannon/research/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_strict_pd_num.npy)):**
  Extracting the 6 `I_2` pair moments of `w1` (`M = 19683 * y_1 = 356.23779927`, `y_1 = 0.018098755234`) reveals **exactly how `Las_2(G_27^3)` breaks `T1-OR-SEAL`**:

| Orbit idx | Pair Type | Mixed (OR-edge)? | Degree per $u$ | Exact $y_2$ | $y_2 / y_1$ | $y_2 / y_1^2$ | $\mathbb{E}[\text{partners}\mid u]$ |
|---:|---|:---:|---:|---:|---:|---:|---:|
| `1` | `(D,D,N)` | No (OR) | `48` | `1.573023e-3` | `0.086913` | **`4.802`** | `4.172` |
| `4` | `(D,E,N)` | **YES** | `960` | `4.104989e-4` | `0.022681` | **`1.253`** | `21.774` |
| `7` | `(D,N,N)` | No (OR) | `768` | `4.642604e-4` | `0.025652` | **`1.417`** | `19.700` |
| `101` | `(E,E,N)` | **YES** | `4,800` | `3.410663e-4` | `0.018845` | **`1.041`** | `90.455` |
| `104` | `(E,N,N)` | **YES** | `7,680` | `3.193431e-4` | `0.017644` | **`0.975`** | `135.510` |
| `340` | `(N,N,N)` | No (OR) | `4,096` | `3.786964e-4` | `0.020924` | **`1.156`** | `85.704` |
| **Sum** | **All 6** | **69.33% MIXED** | `18,352` | — | — | — | **`357.315`** (`247.74` mixed vs `109.58` OR!) |

**Direct Actionable Blueprint Signal for Move 1:** In the ONLY certified `Las_2(G_27^3) > 7^3` witness on disk, **`69.33%` of all `y_2` pair mass sits on mixed pairs**, and the bulk pair densities `(E,E,N), (E,N,N), (N,N,N)` are **nearly flat** ($y_2/y_1^2 \approx 0.98\text{--}1.16$, interpolating `G_flat`) while the `k_ne = 1` diagonal spike `(D,D,N)` sits at **`4.80 y_1^2`**! An all-$n$ type-symmetric mixed-pair ansatz on $G_{27}^{\boxtimes n}$'s 2-class Bose–Mesner algebra (tracking counts $(n_D, n_E, n_N)$ with $n_N \ge 1$) has **ZERO prior attempts anywhere in Stages 1–39** and can immediately use this exact `G_27^3` profile as its $n=3$ anchor!

---

## 2. Move 2 — Three Newly Exposed Non-Submodular Spectrum Cracks

### 2.1 Sealed Families (DO NOT REPEAT — All Verified Across Stages 15, 29, 34, 38, 39)
- **Monotone Hilbert / $C^*$-GNS / Kubo–Ando / clique-$\ell_p$ (`Wall 28B`):** [STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md](file:///home/callard/shannon/research/stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md).
- **Submodular rank/entropy / Schur–Weyl rank-only / balanced matroid functionals (`CS38-Submod-Wall` + `T2-2(b)`):** [STAGE38_REPORT.md](file:///home/callard/shannon/research/stage38_full_frontier_attack/STAGE38_REPORT.md), [T2_SUPERMODULAR_NONPSD_SPECTRUM.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md).
- **Entangled orthogonal $k$-tensor projective norm (`T2-1`), diagonal-scaled $\ell_p$ fitting (`T2-5(b)`), $q<p$ operator norms (`T2-5(c)`), disjoint-interior Gaussian / Moreau obtuse cones (`T2-6`), single-network Crofton upper bounds (`T2-3/T2-4`), clique-tensor subrank $\widetilde{Q}_{\mathbb{F}}(T_G^{(s)}) \ge \operatorname{minrk}_{\mathbb{F}}(G)$ & $C_5$ minimal-flattening rigidity to $\Delta_3(3)$ (`T2-7(a,b)`):** [T2_SUPERMODULAR_NONPSD_SPECTRUM.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md).
- **Product oblique idempotents on $\overline{K_2}^{\boxtimes n}$ (`T2-2(c)` Parity-Echo)** and **finite local/Artinian/commutative ring module-length Haemers (`Thm TI38-1`, `>= 3.5`):** [STAGE38_REPORT.md](file:///home/callard/shannon/research/stage38_full_frontier_attack/STAGE38_REPORT.md), [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L98-L102).

### 2.2 The Exact Three Unsealed Stage 40 Cracks (100% Virgin or Audit-Reopened!)
1. **Crack 2a — $\pm 1$ $\ell_p$-Contractive Orthogonal Representations (`B39-2` / Audit A §2.4 — 100% VIRGIN across Stages 1–39!):**
   - Repo-wide grep confirms ZERO prior study! Jointly exposed when both audits refuted `T2-5(a)` via $P_1 = \frac{1}{2}\begin{pmatrix}1&1\\1&1\end{pmatrix}$, $P_2 = \frac{1}{2}\begin{pmatrix}1&-1\\-1&1\end{pmatrix}$ ($\|P_i\|_{p\to p} = 1\;\forall p \in [1,\infty]$, $P_1 P_2 = P_2 P_1 = 0$, overlapping support `{0,1}`, [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L108-L120)).
   - *Sharp Stage 40 question:* Define an explicit $\boxtimes$-submultiplicative functional on $\ell_p$-contractive (Hadamard/$\pm 1$) orthogonal representations and decide cleanly whether it collapses to $\vartheta$ (via `T2-1` / $\ell_2$ interpolation) OR breaks $\vartheta(C_7)$ while preserving $C_5 = \sqrt{5}$.
2. **Crack 2b — Non-Product Oblique Idempotents & Balanced Kempf–Ness Families (`Stage 29 Open Lemma S29-Tracial-Mult`, Reopened by Audit A `F4`/`F5`):**
   - Exact historical spec in [S29_A_TRACIAL_SPECTRUM.md](file:///home/callard/shannon/research/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md#L170-L220) (`Thms S29-A2.2–A3.2` + `Open Lemma S29-Tracial-Mult`): ANY surviving non-normal tracial point MUST simultaneously break **four** traps: (i) non-fitting ($A_u A_v = 0$ without $A_u^* A_v = 0$), (ii) uniform-tracial (no rank-1 handle / $\|\cdot\|_{\mathrm{op}}$), (iii) **non-product / non-factorizable** on $C_7^{\boxtimes n}$ (escaping both `Tracial-NPA_k` / `Thm S29-A2.3` $k \ge 3$ vanishing AND Stage 39 `T2-2(c)` product Parity-Echo!), and (iv) non-modular (escaping `CS38-Submod-Wall`). Note Audit A `F4`: Kempf–Ness yields balanced moment map $\sum_v [P_v, P_v^*] = 0$, NOT orthogonality beyond $\overline{K_2}$.
3. **Crack 2c — Ordinary-Sum Crossing Decompositions `R1` (`OpenAI #379` + Stage 34/39 `T2-4`/`T2-7`):**
   - Audit A `F6` ([AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L104-L106)) established that `T2-4` bounds only *single-network Crofton upper bounds* ($\ge \mathcal{H}_f^{\overline{k}}$), while `T2-7` proved clique-tensor subrank $\ge \operatorname{minrk}_{\mathbb{F}}(G)$ and $C_5$ minimal-flattening rigidity at $s = 3$.
   - *Exact open space:* High-flattening-rank ($s \ge 4$, e.g. Stage 34 Class #1 `Ref(Q)` with $m_{01} \ge 2$ in [S34_2_DISCONNECTED_4TENSOR_W323.md](file:///home/callard/shannon/research/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md)) $\boxtimes$-sound tensors admitting **ordinary-sum crossing decompositions** $T = \sum_a T_a$ with $\widetilde{Q}(T) < \widetilde{\operatorname{sr}}(T)$ strictly beating single-network Crofton cuts!

---

## 3. Move 3 — Diagonal-Cube `(1,1,1)` Stacked-$A_2$-Sheet Geometry on $C_7^{\boxtimes 3m}$ & $(\mathbb{R}/3.5\mathbb{Z})^{3m}$

### 3.1 Exact Deduplication Guard: What `stage26/cycle3` & `stage32` ALREADY PROVED (DO NOT REPEAT!)
Four archived folders already touched pieces of the `(1,1,1)` projection and sum-layer geometry — **Move 3 MUST start strictly beyond ALL five of these results:**
1. **3-Cube Wheel $W_6$ Projection (`cycle3_wrappers`):** [README.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle3_wrappers/README.md#L28-L33) already projected $\{0,1\}^3 \perp (1,1,1)$ (fusing `000/111` at the center surrounded by the 6-cycle rim, `H(b|proj) = 1/4 bit`) and proved $\Theta(W_6) = 3$ (injective map into $C_6$).
2. **Single Sheet $S_0 = A_2/7A_2$ (`G_\triangle`) & Two-Sheet Union $S_0 \sqcup S_3$ (`TWO_LAYER_EXPERIMENT.md` + `Stage 32 Thm 32-2.B2`):**
   - [TWO_LAYER_EXPERIMENT.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle3_wrappers/TWO_LAYER_EXPERIMENT.md#L5-L13) ALREADY noticed that on 3 coordinates with fixed sum $0$ or $3 \pmod 7$, the **unique cross-layer edge is `(1,1,1)`**, that each single sheet $S_c = A_2/7A_2$ (`49` vertices, 6-regular) has exact $\alpha(S_c) = 14$, and that the two-sheet union $S_0 \sqcup S_3$ (`98` vertices) has exact **$\alpha(S_0 \sqcup S_3) = 28$** (achieved by $y = 3x + c \pmod 7$ on $(\ell,c) \in \{(0,0),(0,2),(3,1),(3,3)\}$, giving `108 * 28 = 3,024` in $d = 7$).
   - Stage 32 `Thm 32-2.B2` ([S32_2_COUPLED_MDS_AND_FRONTEND.md](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/phase2_track2_expander/S32_2_COUPLED_MDS_AND_FRONTEND.md#L129-L148)) independently proved exact Hoffman tightness on $S_0 = G_\triangle = A_2/7A_2$: $\lambda_{\min} = -2(\cos\frac{\pi}{7} + 2\cos\frac{3\pi}{7}) = -2.6920214716$, $\bar\vartheta(G_\triangle) = 3.2288083744$, **$\vartheta(G_\triangle) = 49/3.2288083744 = \mathbf{15.1758773882}$**, and $\alpha(G_\triangle) = 14$.
   - *Phase-0 Verification Bonus:* Because $+3 \not\equiv -3 \pmod 7$, $S_0 \sqcup S_3$ is **isomorphic to the Cartesian product $G_\triangle \mathbin{\square} K_2$**, with exact Lovász number $\vartheta(S_0 \sqcup S_3) = 2\,\vartheta(G_\triangle) = \mathbf{30.35175478}$ (optimal matching weight $b^* = 0$, $\alpha = 28$, rate $28^{1/3} = 3.0366 \ll 3.25884$). **Do NOT waste time rebuilding 1-sheet (`14`) or 2-sheet (`28`) $d=3$ layers!**
3. **7-Coordinate Global Sum-Layer Ceilings & Coset Packing (`SUM_LAYERS.md`, `COSET_PACKING.md`, `WINDING.md`):**
   - [SUM_LAYERS.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle3_wrappers/SUM_LAYERS.md) & [COSET_PACKING.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle3_wrappers/COSET_PACKING.md): In $C_7^{\boxtimes 7}$, 1 fixed sum $\le 3,097$ ($\vartheta = 3,097.995$, rate $3.1530$), dist-1 two-sum $\le 3,284$, dist-2 / 3-consecutive $\le 3,794$, dist-3 $\{0,3\}$ $\le 4,327$ (coset-packing exact max `3,430`, insertion-maximal across 3-layer extensions). Global 1-sum on $n$ coords preserves $\Theta(C_7)$ ($\alpha_n/7 \le A_n \le \alpha_n$), with per-block Lovász excluding fixed-sum widths $n = 1..10$ (`n=10: 3.2523`, first open `n=11: 3.2690`).
   - [WINDING.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle3_wrappers/WINDING.md): Identified the zero-sum torus $A_{n-1}/7A_{n-1}$ and the exact cyclic-winding transfer matrix $T_w(a,b) = \binom{m}{b}\binom{m-b}{a-w}$ (`31` confusable words on $S_7$ balanced packets).
4. **3D Octahedral 7-Bubble Model (`BUBBLE_GEOMETRY.md`):** [BUBBLE_GEOMETRY.md](file:///home/callard/shannon/research/stage26_theta_c7/dual/cycle3_energy/BUBBLE_GEOMETRY.md) realized $\{0, \pm e_1, \pm e_2, \pm e_3\}$ in $d=3$ via 6 spheres + central $(\sqrt{2}-1)R$ sphere (Euclidean separation fails at $d=4$ via `(1,1,1,1)` vs `(2,0,0,0)`).
5. **2D Diagonal $x \pm y$ Fourier Bounds & `MARGINAL_DILUTION` (`cycle3_feedback`):** [README.md](file:///home/callard/shannon/research/stage26_theta_c7/primal/cycle3_feedback/README.md) proved $\alpha(C_5^{\boxtimes 2} \boxtimes C_7^{\boxtimes 2}) \le 54$, **AND proved `MARGINAL_DILUTION` (§5)**: under strong powers $H^{\boxtimes r}$, 49 guard-word translates flatten ALL 1-block axis/diagonal marginals to exact uniform while preserving limiting rate! *(Note also Stage 37's [p2_2_c7_cubed_exact.cpp](file:///home/callard/shannon/research/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact.cpp) sliced $C_7^{\boxtimes 3}$ by axis coordinate $x_3 \in \mathbb{Z}_7$, NEVER by diagonal sum $x_1+x_2+x_3$!)*

### 3.2 Exact Structural Facts & What IS Genuinely Virgin for Move 3!
Partitioning $\mathbb{Z}_7^3 = \bigsqcup_{s=0}^6 S_s$ by $s(x) = x_1 + x_2 + x_3 \bmod 7$, the 26 neighbors of $0 \in C_7^{\boxtimes 3}$ split cleanly by $\Delta s \in \{-3,-2,-1,0,+1,+2,+3\}$ — yielding an **exact $C_7$-vs-$C_5$ topological separation at $d = 3$**:

| Sheet Jump $\Delta s$ | $C_7^{\boxtimes 3}$ (`mod 7`) Edge Count & Directions | $C_5^{\boxtimes 3}$ (`mod 5`) Edge Count (`Gate G1`) |
|:---:|---|:---:|
| $\Delta s = 0$ | **`6`** (`A_2/7A_2` hex ring: perms of `(±1, ∓1, 0)`) | `6` (`A_2/5A_2`) |
| $\Delta s = \pm 1$ | **`6` each** (`±e_i` + `±(-1,1,1), ±(1,-1,1), ±(1,1,-1)`) | `6` each |
| $\Delta s = \pm 2$ | **`3` each** (`±(0,1,1), ±(1,0,1), ±(1,1,0)`) | **`4` each (`±3 ≡ ∓2` COLLIDES!)** |
| $\Delta s = \pm 3$ | **`1` each — ISOLATED `+(1,1,1)` / `-(1,1,1)` SPOKE!** | *(merged into $\Delta s = \mp 2$!)* |

**Critical Discrete vs. Continuous Geometry Distinction (Phase-0 Warning for Move 3!):**
- On the **discrete half-integer grid** $\frac{1}{2}\mathbb{Z}_7^3 \subset \mathbb{T}_{3.5}^3$, conflict is $|\Delta x_i| \le 0.5$, so $|\Delta s_{\mathrm{cont}}| \le 1.5 < 1.75 = 3.5/2$ — **ZERO wrap-around overlap** (`+1.5` and `-1.5` never collide mod `3.5`).
- On the **continuous torus** $\mathbb{T}_{3.5}^3 = (\mathbb{R}/3.5\mathbb{Z})^3$, the open conflict cube $(-1,1)^3$ has $|\Delta s_{\mathrm{cont}}| < 3.0$, so **forward $+\Delta s$ AND wrapped $\Delta s - 3.5$ BOTH cast oppositely oriented triangular cross-sections whenever $|\Delta s| \in (0.5, 3.0)$** (forming an inverted hexagram / Star-of-David pair at $\Delta s = 1.75$!). Continuous cross-section area tapers smoothly as $3\sqrt{3} - \sqrt{3}s^2$ ($|s| \in [0,1]$) and $\frac{\sqrt{3}}{2}(3 - |s|)^2$ ($|s| \in [1,3]$).

**Three 100% Virgin Move 3 Directions (Zero Prior Attempts in Stages 1–39):**
1. **All-7-Sheet Multi-Block Helical Coupling on $C_7^{\boxtimes 3m}$:** Coupling the full $m$-block sheet-sum vector $\vec{s} = (s_1,\dots,s_m) \in \mathbb{Z}_7^m$ (using ALL 7 sheets per 3-block, NOT 1 or 2 sheets!) to $A_2/7A_2$ hexagonal sheet shifts/rotations — strictly beyond `W_6 = 3` and `28^{1/3} = 3.0366`.
2. **Continuous $(\mathbb{R}/3.5\mathbb{Z})^{3m}$ Fractional-Sheet Helical Diagonal-Tucking:** Explicit torus packings exploiting fractional $\Delta s \notin \frac{1}{2}\mathbb{Z}$ and the continuous $(3-|s|)^2$ triangular cross-section taper across $m$ coupled 3D blocks, explicitly calibrated on $\mathbb{T}_{2.5}^{2m} = \sqrt{5}$ (`Gate G1`) and size-matched random-MIS null!
3. **Multi-Block Diagonal-Slice / `(1,1,1)`-Spoke Dual Obstruction:** Testing whether the $C_7$-exclusive isolated $\Delta s = \pm 3$ spoke (absent on $C_5^{\boxtimes 3}$!) induces a non-marginal (escaping `MARGINAL_DILUTION`!) joint $m$-block or `Las_2`/3-word dual cut below $\vartheta(C_7)^{3m}$.

---

## 4. Move 4 — `Open Lemma T4-DenseV` & Exact Phase-0 Resolution of the `S26-C13-1` Recheck!

### 4.1 Exact Phase-0 Resolution of the Audit A `F10` / `S26-C13-1` Recheck (`[RESOLVED IN PHASE 0!]`)
In Stage 39 Audit A §4.1 (`F10`, [AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L151-L162)), Opus refuted `T4-1(2)`'s side-claim $\min_{P,\Sigma}\mathrm{rk}_{\mathbb{F}_7}(M - P\Sigma) \ge \lceil r\log_7 3\rceil = 0.5646 r$ using edge-free $M = \bigl(\begin{smallmatrix}0&2\\2&2\end{smallmatrix}\bigr) \in \mathrm{GL}_2(\mathbb{F}_7)$ (`rk = 1 < 2`), established the true Lovász bound $\ge r(1 - \log_7\vartheta(C_7)) = 0.383701\, r$, and flagged `S26-C13-1`'s `88.24%` $\Delta_2$ coverage for recheck.

**Audited Verdict Directly from [CYCLE13_DUAL_REPORT.md](file:///home/callard/shannon/research/stage26_theta_c7/dual/cycle13_quorum/CYCLE13_DUAL_REPORT.md#L38-L76) & [CYCLE13_AUDIT_SYNTHESIS.md](file:///home/callard/shannon/research/stage26_theta_c7/synth/cycle13_quorum/CYCLE13_AUDIT_SYNTHESIS.md#L50-L53):**
1. **`Thm S26-C13-1` itself is 100.000% UNTOUCHED!** Its three lemmas (4-line 2-Disjoint-Bases Cauchy–Schwarz Lemma 1, 10-line Inclusion-Maximal Schur-Complement `8r` Lemma 2, and 6-line Signed-Permutation Scale Dichotomy Lemma 3) hold unconditionally for **every** $M \in \mathrm{GL}_r(\mathbb{F}_7)$ with **ZERO** dependency on `T4-1(2)`'s rank estimate:
   $$F_{q_5}(M) \;\le\; \exp\!\left(-c_{\mathrm{univ}}^{(8r)} \cdot \min_{P \in S_r,\; \Sigma \in \{\pm 1\}^r} \mathrm{rk}_{\mathbb{F}_7}(M - P\Sigma)\right), \qquad c_{\mathrm{univ}}^{(8r)} = \mathbf{1.77450662058 \times 10^{-5}}.$$
2. **The `88.24%` $\Delta_2$ coverage bridge SURVIVES 100% UNCONDITIONALLY with updated decay exponent!** For any edge-free $M \in \mathrm{GL}_r(\mathbb{F}_7)$ and any signed permutation $P\Sigma$, $x \in \ker(M - P\Sigma) \cap T_1^r \implies M x = P\Sigma x \in T_1^r \implies x = 0$, so $\ker(M - P\Sigma)$ is a linear independent set in $C_7^{\boxtimes r}$; hence $7^{r - \mathrm{rk}(M - P\Sigma)} \le \alpha(C_7^{\boxtimes r}) \le \vartheta(C_7)^r$, giving the exact 3-line bound
   $$\min_{P \in S_r,\; \Sigma \in \{\pm 1\}^r} \mathrm{rk}_{\mathbb{F}_7}(M - P\Sigma) \;\ge\; \bigl\lceil r\,(1 - \log_7 \vartheta(C_7))\bigr\rceil \;=\; \bigl\lceil \mathbf{0.38370130\, r} \bigr\rceil \qquad (\text{at } r=2:\; \lceil 0.767\rceil = 1\text{, tight!}).$$
   Substituting into `Thm S26-C13-1` (and identically into all `867/867` strictly positive 3-face tilted kernels of `Thm S26-C13-3`) yields **unconditional exponential decay across ALL $s$ and ALL edge-free $M \in \mathrm{GL}_r(\mathbb{F}_7)$ on `88.24%` of $\Delta_2$**:
   $$F_{q_5}(M) \;\le\; \exp\!\bigl(-c_{\mathrm{univ}}^{(8r)} \cdot (1 - \log_7\vartheta(C_7))\, r\bigr) \;=\; \exp\!\bigl(\mathbf{-6.808805 \times 10^{-6}\, r}\bigr) \;<\; 1 \qquad (\text{updated from } -1.0018 \times 10^{-5}\, r).$$

### 4.2 Exact Remaining Linear Frontier (`Open Lemma T4-DenseV`) & Closed Dead Ends
With `S26-C13-1` fully re-certified, **unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ reduces cleanly to a single analytic gap** ([T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md](file:///home/callard/shannon/research/stage39_residual_frontier/phase1_targets/T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md), [STAGE31_EXACT_CAPACITY_REPORT.md](file:///home/callard/shannon/research/stage31_nonconic_linear_pfr/STAGE31_EXACT_CAPACITY_REPORT.md)):
- **Already Sealed (DO NOT REPEAT):**
  - `88.24%` of $\Delta_2$ (`Thm S26-C13-1` + `S26-C13-3`, re-certified above);
  - Every $2 \times 2$ block-diagonal $M_0 = \bigoplus_{j=1}^t M_j$ (`Thm T4-2`, `448/448` `GL_2(F_7)` 1D-projection dichotomy $\implies R \le 7^{3/5} = 3.2141$ across `100%` of $\Delta_2$);
  - Every perturbation $M = M_0 + \Delta$ leaving $\ge \delta t$ clean column-blocks (`Thm T4-4` / `Thm T4-BUT` + `Cor T4-SparseCol`, $\vartheta(G(M)) \le \bar\vartheta^{t_0} F_0^{r-2t_0} = F_0^r \cdot 0.8533555^{t_0}$, rate `3.266548` at $\delta = 1/2$, Audit A `F11`);
  - Physical-space `LP_tile` without Bochner positivity (`Thm T4-3`: collapses to $100\%$ of $F_0^r$ on $M_{H_5}^{\oplus t}$), naive scalar `Lemma CS39-RankStab` (`Thm T4-5`: flat mixture hits $7^s F_0^r$), naive $W_0$ Lovász product (`Thm T4-6`: falsified by $G_\triangle$ & $M_{H_5}$), Galois–Lovász $g_\star$ (`Prop T4-GStar`: exact constant $0.618828^r$), and `NL-1` oblivious peeling (`Thm 32-2.A`: budget `0.009194`, [S32_2_COUPLED_MDS_AND_FRONTEND.md](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/phase2_track2_expander/S32_2_COUPLED_MDS_AND_FRONTEND.md#L80-L103)).
- **The Sole Open Analytic Target (`Open Lemma T4-DenseV`):** Prove $\vartheta'(G(M)) \le (F_0 - \varepsilon)^r$ for (i) 100% dense-column low-rank shears $M = M_0 + U V^\top$ ($t_0 = 0, r \ge 22, 0 < s < 0.0993\, r$, where `Lemma S39-R` keeps $\mathcal{E}_2 \ge 1$) — e.g. via **flag-adapted / multi-coset overlapping-column `Thm T4-BUT` convolution duals** (Audit A §4.3: overcoming the fact that a basis adapted to $\operatorname{im}(U)$ does not preserve the ternary cube $T_1^r$!) — and (ii) general non-block-structured edge-free $M \in \mathrm{GL}_r(\mathbb{F}_7)$ with $\mathcal{E}_2(M) \ge 1$ inside the `11.76%` $\Delta_2$ interior island. *(Clearly framed as a landmark sub-problem alongside unrestricted Moves 1–3!)*
