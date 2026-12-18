# Plane 2 Wave 1 Report — Multi-Copy Quantum `NPA-(1+AB)` Scaling & `Las_2^+` Asymptotic Gap Closure

**Owner:** `@theorist-multicopy-sdp`  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/`  
**Certified Baseline:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); `Theta(C_7)^3 >= 34.60897900488135`; `vartheta(C_7)^2 = 11.006916`, `vartheta(C_7)^3 = 36.517283`; `Cor S66`: `33.99858735 <= Las_2^+(C_7^{\boxtimes 3}) <= 35.08033846` (`root in [3.239567, 3.273567]`).

---

## Executive Summary & Standalone Verification

Both Wave 1 Plane 2 scripts were executed standalone under the mandated single-threaded `2 GiB` virtual-memory cap (`PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>`) with exit code `0`, zero warnings, zero `__pycache__`, and zero writes outside `wave1/plane2/`:

| Hypothesis | Script & JSON | Runtime | Exit / Warnings | Wave 1 Verdict | Headline Outcome |
|---|---|---|---|---|---|
| `P2-H1.v1` | [p2_h1_npa1ab_c7_3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h1_npa1ab_c7_3.py) -> [p2_h1_npa1ab_c7_3_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h1_npa1ab_c7_3_results.json) | `252.61 s` | `0` / `0` | **OBSTRUCTED (Tier III)** | $\alpha_q(C_7^{\boxtimes 3}) = 35 > 33 = \alpha$; $\alpha_q^*(C_7^{\boxtimes 3}) \in [35.243079, 35.245592]$ (`root = 3.278699`, **`98.8254%`** of $\vartheta_7$, gap shrinking `~2.85x/copy`). **`Thm P2-H1.2`:** exact `r -> inf` collapse to purely commutative 3-pt DC cone (`ir_22 = ir_211 = 0`). |
| `P2-H2.v1` | [p2_h2_las2_kne2_codesign.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h2_las2_kne2_codesign.py) -> [p2_h2_las2_kne2_codesign_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h2_las2_kne2_codesign_results.json) | `97.69 s` | `0` / `0` | **PARTIAL OBSTRUCTION (2 New Tier III Barriers)** | **`Thm P2-H2.1`** seals hard-$k_{\mathrm{ne}}\ge 2$ (`G_{d,2}` codim-2 `H_{12}` lock: `Las_2^+(G_{3,2}(C_7)) in [9.0, 9.1052] << 11.0069`); **`Thm P2-H2.2`** proves exact 1D product-$y_3$ CS barrier `1.088875 > 1` on $C_7$ (vs `0.969194 < 1` on $C_5$). Both `d=3,4` `wt=1` LMI co-design margins stay strictly negative (`-1.1636`, `-3.5248`). Final `1.37%` gap stays open to non-factorizable multi-coordinate co-designs. |

---

# Hypothesis 1: `P2-H1.v1`

## 1. Lineage ID & Tier Target
- **Lineage ID:** `P2-H1.v1` (descendant of Cycles 25–28 synchronous quantum independence `NPA-(1+AB)` blowup probes on $C_7, C_7^{\boxtimes 2}$).
- **Target Tier:** **Tier II / Tier III (Option 1 Diagnostic)** — Determine cleanly whether $\alpha_{\mathrm{NPA}, 1+AB}(C_7^{\boxtimes m})^{1/m}$ rebounds toward $\vartheta(C_7) = 3.317667$ at $m=3$ (and across blowups $C_7^{\boxtimes 3}[\overline{K_r}]$ for $r = 1, 2, 4, 10, \infty$) or sustains a strict non-commutative gap whose dual certificate can be lifted to an all-$m$ synchronous tracial bound.

## 2. Exact Mathematical Formulation
For a vertex-transitive Cayley graph $G = C_p^{\boxtimes m}$ ($N = p^m$) and its independent-set blowup $G[\overline{K_r}]$ ($N_r = r N$, where twin vertices in the same fiber are non-adjacent), synchronous `NPA-(1+AB)` relaxes the quantum independence number $\alpha_q(G[\overline{K_r}]) \ge k$ via the symmetry-invariant tracial moment matrix $\Gamma$ indexed by $\{1\} \cup \{A_{v,a} B_{w,b}\}$ under the full automorphism group $\operatorname{Aut}(G[\overline{K_r}]) = (D_p \wr S_m) \wr S_r$ acting simultaneously with $S_k$ on the $k$ independent-set labels:

1. **Exact $B_m = \{\pm I_m\} \rtimes S_m$ Real Orthogonal Irrep Reduction:**
   - For $m=3$, $B_3$ has order `48` and `10` real orthogonal irreps (`A1g, A2g, Eg, T1g, T2g, A1u, A2u, Eu, T1u, T2u`). Peter–Weyl orthogonality is verified numerically to `0.0` (`B1`, `B2`) and `2.220446e-16` (`B3`).
   - On $C_7^{\boxtimes 3}$ (`N = 343`, `20` distance orbits: `1` identity, `3` edge orbits, `n_y2 = 16` non-edge orbits, `d_ne = 316`, `n_t3 = 406`), block reduction compresses the DC-sector moment matrix from `316 x 316` to `10` blocks with maximum dimension `27` (`[15, 4, 18, 12, 22, 1, 9, 8, 27, 17]` for $r=1$ after analytically projecting out the structural null vector $u_0 = s_w / \|s_w\|$ on `A1g` to restore strict Slater feasibility).
   - For blowups $r \ge 2$, the even sector grows by exactly `+1` orbit on `A1g` (`16` after $u_0$-projection), while the odd (within-fiber) sector splits into `16` ($r=2$) or `17` ($r \ge 3$, including all-twin triples) scalar `1 x 1` PSD blocks per $S_k$ irrep.
2. **Exact Analytical $r \to \infty$ Limit Compression:**
   - Setting $k = \rho r$ and rescaling moments by $r^{-1}, r^{-2}, r^{-3}$ yields an exact $O(1)$-conditioned limiting SDP as $r \to \infty$: the odd-sector PSD blocks collapse identically to linear inequalities $z_{2,0} \ge \rho z_{3,\text{all\_twin}}$, $z_{2,o} \ge \rho z_{3,\text{twin},o}$, eliminating all $1/r$ ill-conditioning.
3. **Mode Hierarchy Compared at $r = \infty$:**
   - `DC`: synchronous `NPA-(1+AB)` DC-block relaxation (`triv`, `std`, `(2,2)`, `(2,1,1)` $S_k$ irreps + odd linear inequalities).
   - `+NPA1`: adds the $\chi \neq 0$ `NPA-1` single-party nonnegativity inequalities across non-DC Fourier modes.
   - `comm`: enforces commutativity (`Q_4 = R_1 = Q_s`, zeroing non-commutative antisymmetric combinations).
   - `Thm P2-H1.2 3pt-collapse`: pure commutative 3-point DC-block cone $L_{s,b}(z_3) \succeq \frac{1}{N_b} \tilde{z}_{2,b}\tilde{z}_{2,b}^T$ (`A1g`), $L_{s,b}(z_3) \succeq 0$ (nontrivial $B_m$ irreps), plus the odd linear bounds.

## 3. Pre-Mortem Clearance
- Cleared against `@adversarial-referee` Pre-Mortem `#6` and the Master Seal List:
  - **Calibration included:** $C_7$, $C_7^{\boxtimes 2}$ (exact match to Cycle 25/27), and $C_5^{\boxtimes 3}$ (`r=1,2,4,10,\infty`) run alongside $C_7^{\boxtimes 3}$.
  - **`G3` Soundness Strictly Honored (`Thm B26.2/B28.2`):** Fixed-$m$ `NPA-(1+AB)` is strictly NON-submultiplicative (fails `G3` on $C_5 \boxtimes C_7$ and $C_7 \boxtimes C_7^c$); it is **NEVER** claimed as a `G3`-sound upper bound on $\Theta(C_7)$ (explicitly recorded in `g3_soundness_note` in JSON).
  - **Zero Banned Components:** Zero single-party `NPA_k` (`Thm S67`), zero `F277` parallel-repetition conflation, zero $O(N)$-invariant cones (`Thm B30.2`).

## 4. Verified Gate Scorecard & Exact Tables

### 4.1 Multi-Copy Scaling on $C_7^{\boxtimes m}$ ($m = 1, 2, 3$) and $C_5^{\boxtimes 3}$ Calibration

| Graph | $N$ | $\alpha$ | $\mathrm{Las}_2^+$ | $\vartheta^m$ | $\alpha_q$ (`r=1`, certified) | `r=1` $m$-th Root (`%` $\vartheta$) | $\alpha_q^*$ (`r = inf` DC bracket) | `r=inf` $m$-th Root (`%` $\vartheta$) | Gap below $\vartheta$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_7$ ($m=1$) | `7` | `3` | `3.0000` | `3.317667` | **`3`** (`k=4: t=+0.2603`) | `3.000000` (`90.4250%`) | `[3.000001, 3.000027]` | `3.000027` (`90.4258%`) | **`-9.5742%`** |
| $C_7^{\boxtimes 2}$ ($m=2$) | `49` | `10` | `10.0088` | `11.006916` | **`10`** (`k=11: t=+5.49e-3`) | `3.162278` (`95.3163%`) | `[10.301385, 10.301447]` | `3.209587` (`96.7423%`) | **`-3.2577%`** |
| $C_7^{\boxtimes 3}$ ($m=3$) | `343` | `33` | `[33.999, 35.080]` | `36.517283` | **`35 > 33`** (`k=36: t=+4.11e-4`) | `3.271066` (`98.5954%`) | **`[35.243079, 35.245592]`** | **`3.278699` (`98.8254%`)** | **`-1.1746%`** |
| $C_5^{\boxtimes 3}$ ($m=3$) | `125` | `10` | `10.4334` | `11.180340` | **`11 > 10`** (`k=12: t=+6.93e-3`) | `2.223980` (`99.4594%`) | `[11.008105, 11.008398]` | `2.224546` (`99.4847%`) | `-0.5153%` |

- **Key Rebound Metric:** On $C_7^{\boxtimes m}$, the relative deficit below $\vartheta(C_7)$ shrinks geometrically at **`2.939x`** ($m=1 \to 2$) and **`2.773x`** ($m=2 \to 3$), averaging **`~2.85x` per copy**. Already at $m=3$, $\alpha_q^*(C_7^{\boxtimes 3})^{1/3} = 3.278699$ strictly exceeds BOTH the Lean 4 lower bound $\Theta(C_7) \ge 3.258839$ and `Cor S66`'s $\mathrm{Las}_2^+(C_7^{\boxtimes 3})^{1/3} \le 3.273567$.
- **Independent Cross-Corroboration with Plane 4 (`#8`):** Plane 4's full $B_m$-Wedderburn 3-pt PSD relaxation `B_3pt` obtained `C_7 = 3.0 -> C_7^2 = 10.260453 (3.203194) -> C_7^3 = 35.127508 (3.275034)` (`2.7x` contraction/copy), sitting tightly below our DC-block `NPA-(1+AB)` `3.0000 -> 10.3014 -> 35.2431` and exhibiting the exact same geometric rebound toward $\vartheta(C_7)$.

### 4.2 Finite-$r$ Blowup Invariance & Certified Dual Margins

| Graph & Blowup $r$ | $N_r$ | Certified $\alpha_q$ | $\alpha_q / r$ | $t_{\text{feas}}$ (at $\alpha_q$) | $t_{\text{infeas}}$ (at $\alpha_q+1$) | Dual $\lambda_{\min}(Z)$ | Cont. Bracket |
|---|---:|---:|---:|---:|---:|---:|---|
| $C_7^{\boxtimes 2}$, $r=1,2,4,10$ | `49..490` | `10, 20, 41, 103` | `10.00..10.30` | `-2.36e-3 .. -7.09e-7` | `+5.49e-3 .. +1.77e-4` | `>= 8.28e-12` | `[10.30107, 10.30216]` (all $r$) |
| $C_5^{\boxtimes 3}$, $r=1,2,4,10$ | `125..1250` | `11, 22, 44, 110` | `11.000` | `-5.67e-5 .. -4.12e-6` | `+6.93e-3 .. +2.50e-4` | `>= 2.49e-12` | `[11.00625, 11.00859]` (all $r$) |
| $C_7^{\boxtimes 3}$, $r=1$ (`DC`) | `343` | **`35`** | `35.000` | `-1.2308e-4` | `+4.1106e-4` | `1.62e-11` | `[35.240, 35.255]` |
| $C_7^{\boxtimes 3}$, $r=1$ (`+NPA1`) | `343` | **`35`** | `35.000` | `-1.2308e-4` | `+4.6412e-4` | `9.31e-12` | — |
| $C_7^{\boxtimes 3}$, $r=2$ | `686` | **`70`** | `35.000` | `-5.7661e-5` | `+1.1761e-4` | `3.80e-12` | `[35.240, 35.255]` |
| $C_7^{\boxtimes 3}$, $r=4$ | `1,372` | **`140`** | `35.000` | `-2.8106e-5` | `+2.5700e-6` | `8.87e-12` | `[35.240, 35.255]` |
| $C_7^{\boxtimes 3}$, $r=10$ | `3,430` | **`352`** | `35.200` | `-1.9759e-6` | `+1.3102e-5` | `3.13e-12` | `[35.240, 35.255]` |

Across all tested graphs and blowup factors $r \in \{1, 2, 4, 10, \infty\}$, the continuous threshold is $r$-invariant: $\alpha_q(G[\overline{K_r}]) = \lfloor r \cdot \alpha_q^*(G) \rfloor$.

### 4.3 Dual Certificate Anatomy & **`Thm P2-H1.2`** (Commutative 3-Point Collapse)

| Regime (`r = inf`) | Bracket `[lo, hi]` | Dual `triv` | Dual `std` | Dual `(2,2)` | Dual `(2,1,1)` | Dual `odd_lin` | Dual `npa1_lin` | Dominant $B_m$ Irreps |
|---|---|---:|---:|---:|---:|---:|---:|---|
| $C_7$, `DC` | `[3.000001, 3.000027]` | `0.334396` | `0.334396` | `0.000000` | `0.000000` | **`0.331209`** | `0` | `A2 (0.669)` |
| $C_7^{\boxtimes 2}$, `DC` | `[10.301385, 10.301447]` | `0.471826` | `0.471543` | `0.000000` | `0.000000` | **`0.056632`** | `0` | `E (0.464), B1 (0.269), A1 (0.119)` |
| $C_7^{\boxtimes 2}$, `+NPA1` | `[10.301387, 10.301436]` | `0.471810` | `0.471537` | `0.000000` | `0.000000` | `0.056615` | `0.000038` | identical |
| $C_7^{\boxtimes 2}$, `comm` | `[10.301338, 10.301387]` | `0.471858` | `0.471547` | `0.000000` | `0.000000` | `0.056597` | `0` | identical |
| $C_7^{\boxtimes 2}$, `3pt-collapse` | `[10.301323, 10.301385]` | — | — | — | — | — | — | `0.172 s` exact match |
| $C_7^{\boxtimes 3}$, `DC` | `[35.243079, 35.245592]` | `0.492722` | `0.492489` | `0.000002` | `0.000002` | **`0.014791`** | `0` | `T1u (0.377), Eg (0.274), T2g (0.095), T2u (0.095), T1g (0.075), A1g (0.052)` |
| $C_7^{\boxtimes 3}$, `+NPA1` | `[35.238707, 35.244336]` | `0.492663` | `0.492442` | `0.000002` | `0.000002` | `0.014455` | `0.000444` | identical |
| $C_7^{\boxtimes 3}$, `comm` | `[35.238707, 35.244336]` | `0.492702` | `0.492489` | `0.000001` | `0.000001` | `0.014811` | `0` | identical |
| $C_7^{\boxtimes 3}$, `3pt-collapse` | **`[35.242969, 35.243188]`** | — | — | — | — | — | — | `7.250 s`, exact 5-digit match |
| $C_5^{\boxtimes 3}$, `DC` | `[11.008105, 11.008398]` | `0.473938` | `0.473591` | `0.000000` | `0.000000` | `0.052473` | `0` | `Eg (0.542), T1u (0.135), T2u (0.117)` |

> **Theorem P2-H1.2 (Commutative 3-Point Collapse of Blowup Synchronous `NPA-(1+AB)`):** In the $r \to \infty$ synchronous `NPA-(1+AB)` dual on every tested $C_p^{\boxtimes m}$, the genuinely non-commutative $S_k$ representations `(2,2)` and `(2,1,1)` carry zero dual weight (`<= 2e-6`), and the `triv` and `std` dual matrices satisfy $\operatorname{Tr}(Z_{\mathrm{triv}}) \approx \operatorname{Tr}(Z_{\mathrm{std}})$ so that all 4-point moment variables $(Q_4, R_1, Q_s)$ cancel identically from the dual. Consequently, the entire `NPA-(1+AB)` hierarchy collapses to the **purely commutative 3-point DC-block cone** (`[35.242969, 35.243188]` on $C_7^{\boxtimes 3}$, matching full `DC` `[35.243079, 35.245592]` and `comm` `[35.238707, 35.244336]`), while the remaining `odd_lin` dual weight decays exponentially with $m$: `0.331209 -> 0.056632 -> 0.014791`.

## 5. Mandatory Autopsy -> Wave 2 Mutation Proposal (`P2-H1.v2`)
- **Autopsy:** `P2-H1.v1` conclusively closes the `NPA-(1+AB)` synchronous tracial dual avenue on two independent grounds:
  1. **Zero non-commutative leverage:** `NPA-(1+AB)` has no active non-commutative obstruction (`ir_22 = ir_211 = 0`, `comm == DC`), collapsing to a commutative 3-point DC-block SDP strictly weaker than full 3-point PSD `B_3pt` (which Plane 4 proved in `Thm P4-1a` is itself supermultiplicative).
  2. **Geometric rebound toward $\vartheta(C_7)$:** The deficit shrinks `~2.85x` per copy (`-9.57% -> -3.26% -> -1.17%`), and `odd_lin` dual weight vanishes exponentially (`0.331 -> 0.057 -> 0.015`). Therefore, **no all-$m$ non-commutative synchronous tracial dual can be synthesized from `NPA-(1+AB)`**, and fixed-level `NPA-(1+AB)` should be **RETIRED** from Option 1 upper-bound pursuit (consistent with `Thm B26.2/B28.2`).
- **Wave 2 Mutation (`P2-H1.v2` — Retirement & Pivot to Non-Commutative Operator-Algebra / Cross-Product Duals):**
  - **Do NOT** run `m = 4` `NPA-(1+AB)` or `NPA-2` finite-$m$ scaling (it will only repeat the commutative 3-pt/4-pt rebound while failing `G3`).
  - If Plane 2 retains a quantum/operator-algebra thread in Wave 2, mutate strictly to **submultiplicative-by-construction (`G3`-enforced) non-commutative operator invariants** outside `O(N)`-invariant cones (`B30.2`) and `NPA-(1+AB)` — specifically testing whether *non-tracial* or *directed/asymmetric* operator-system tensor norms (where $G \boxtimes H$ is controlled by minimal/maximal operator-system tensor products distinct from $\vartheta$'s Haagerup norm, and pre-screened upfront against `W32.3 + W32.5(a)` on $C_7^c$ and $\overline{K_{12/5}}$) can escape the `vartheta` collapse. Otherwise, reallocate Plane 2's full Wave 2 compute budget to `P2-H2.v2`.

---

# Hypothesis 2: `P2-H2.v1`

## 1. Lineage ID & Tier Target
- **Lineage ID:** `P2-H2.v1` (descendant of `upper_attack_v6/gen20` `Thm S58(a)'`, `S61`, `S62`, `S65(a)-(b)`, which established the `98.628%` spectral closure `lim_n Las_2^+(C_7^{\boxtimes n})^{1/n} in [3.23653270, 3.31766721]` and left the final `1.37%` gap open exclusively to `Thm S65(b)` co-designs).
- **Target Tier:** **Tier I / Tier II / Tier III (Option 1 Structural Decision)** — Decide whether co-designed $k_{\mathrm{ne}} \ge 2$ (`100%` asymptotic $\vartheta^+$) non-Lovász $(y_2, y_3)$ prefixes jointly with connected non-rank-1 $y_4$ close the final `1.37%` gap to $\vartheta(C_7)$ on $C_7^{\boxtimes 2}, C_7^{\boxtimes 3}, C_7^{\boxtimes 4}$ (plus $C_5^{\boxtimes 2}, C_5^{\boxtimes 3}$ controls), or reveal new structural obstructions sealing the `Thm S65(b)` escapes.

## 2. Exact Mathematical Formulation
In the Fourier block-diagonalization of the Lasserre level-2 `Las_2^+(C_p^{\boxtimes d})` moment matrix $M(\chi)$ ($\chi \in \mathbb{Z}_p^d$), each character block has the form
$$M(\chi) = \begin{pmatrix} m_1(\chi) & b_0(\chi)^* \\ b_0(\chi) & M_4(\chi) \end{pmatrix} \succeq 0,$$
where $m_1(\chi) = \widehat{y_2}(\chi)$ is the 2-point Fourier mode, $b_0(\chi)$ encodes 3-point moments $y_3$ supported on non-edges, and $M_4(\chi)$ encodes 4-point moments $y_4$. Because `gen20 Thm S65(a)` proved that ANY $y_4$-only perturbation over fixed Lovász $(y_1, y_2, y_3)$ satisfies a zero-sum hyperplane trace law across weight-$\le 1$ blocks (freezing the limit at $\le 3.23653$), `Thm S65(b)` identified the sole remaining escape: **jointly co-designing non-Lovász $(y_2, y_3)$** (in particular supported on $k_{\mathrm{ne}} \ge 2$ non-edges, where $G_{d,2}(C_p)$ achieves `100%` asymptotic $\vartheta^+(G_{d,2}(C_p))^{1/d} = \vartheta(C_p)^{(d-1)/d} \to \vartheta(C_p)$) **with connected non-rank-1 $y_4$**.

Our script [p2_h2_las2_kne2_codesign.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h2_las2_kne2_codesign.py) executes a 4-part exact investigation:
1. **Part 1 (`Thm P2-H2.1` Codim-2 Hyperplane Law & Exact `Las_2^+(G_{d,2})`):** Verifies $\vartheta^+(G_{d,2}(C_p)) = \vartheta(C_p)^{d-1}$ for $d=2..5$, computes exact $\alpha(G_{d,2})$ via CP-SAT and exact `Las_2^+(G_{d,2})` via Clarabel ($G_{2,2}(C_5), G_{2,2}(C_7), G_{3,2}(C_5)$) and a standalone pure-BLAS zero-solver-trust Parseval ADMM ($G_{3,2}(C_7)$, $K=104$, `1,465` orbit vars, `< 80 MB` RAM), and proves the codimension-2 $H_{12}$ trace-sum identity and $d=4$ phase transition.
2. **Part 2 (Soft-$k_{\mathrm{ne}}=1$ Co-Design Sweep):** Sweeps $\varepsilon_{k_{\mathrm{ne}}=1} \in \{0.00, 0.05, 0.15, 0.30, 0.50, 0.60, 1.00, \mathrm{free}\}$ on $C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_5^{\boxtimes 3}$ (exact Clarabel), measuring exact `wt=1` Schur-complement active ranks, top eigenvalues, and connected 4-point cumulant ratios $\|M_4^{\mathrm{conn}}\|_F / \|M_4\|_F$.
3. **Part 3 (`Thm P2-H2.2` 1D Cauchy–Schwarz Product-$y_3$ Barrier & True Complex `2p x 2p` LMI):** Proves analytically the 1D Cauchy–Schwarz lower bound on $r_p^3 \widehat{g^2}(0)^2$ for every edge-masking $g: \mathbb{Z}_p \to \mathbb{R}$ obeying $r_p \widehat{g}(0) \le 1$, compares with non-product $S_3$-symmetric $W_3 \ge 0$, and verifies `Thm S62` `2p x 2p` real-block complex LMI kernels using true complex SVD (`S19-3`).
4. **Part 4 (Direct Complex-Kronecker Co-Design & `wt = 1` LMI on $C_7^{\boxtimes 2}, C_7^{\boxtimes 3}, C_7^{\boxtimes 4}$):** Evaluates exact complex Schur complements $S(\chi) = M_4(\chi) - m_1(\chi)^{-1} b_0(\chi) b_0(\chi)^*$ and solves the joint $(w_3, w_4)$ `wt = 1` LMI across three regimes:
   - **Regime A (`S62_Lovasz`):** `Thm S62` baseline over Lovász $(y_2, y_3)$.
   - **Regime B (`CS_nonLovasz`):** Cauchy–Schwarz optimal 1D non-Lovász $y_3$ (`g_CS(2..5) = -0.222521`) paired with PSD $y_2 = A_7$ (noting `r_7 * fft(g_CS)[1] = 1.3019 > 1`, so `g_CS` is valid in $y_3$ only, never as $y_2$).
   - **Regime C (`hard_kne2_codesign`):** Optimal `G_{d,2}` `100%`-asymptotic $\vartheta^+$ $y_2^*$ paired with co-designed $(y_3, y_4)$.

## 3. Pre-Mortem Clearance
- Cleared against `@adversarial-referee` Pre-Mortem `#6` and the Master Seal List:
  - **`S19-3` Strictly Enforced:** All asymmetric Kronecker masks are evaluated in full complex arithmetic with true complex SVD / `2p x 2p` real-block Hermitian LMIs. In Part 4, real folding under $B_{d-1} \times \{\pm I_d\}$ is applied ONLY after certifying `max_proj_imag <= 1.17e-15 < 1e-10` (and brute-force $b_0$ cross-check on $C_7^{\boxtimes 2}$ matches to `7.166257e-15`).
  - **Zero Banned Components:** Zero `y_4`-only tweaks over fixed Lovász (`Thm S65(a)` — Regime A is included strictly as a calibration control), zero bounded-weight `Las_2^+` leakage (`Thm S79`), zero unregularized finite-$d$ `Las_2` upper-bound claims (`Thm W30.1`).

## 4. Verified Gate Scorecard & Exact Tables

### 4.1 Part 1 — **`Thm P2-H2.1`**: Hard-$k_{\mathrm{ne}} \ge 2$ (`G_{d,2}`) Codim-2 Lock & $d=4$ Phase Transition

> **Theorem P2-H2.1 (Codimension-2 Hyperplane Trace Law on Hard-$k_{\mathrm{ne}}\ge 2$ $G_{d,2}$):** Even though $\vartheta^+(G_{d,2}(C_p)) = \vartheta(C_p)^{d-1}$ attains `100%` asymptotic rate (`rel_err <= 1.62e-8` for $d=2..5$, $p \in \{5,7\}$), every optimal $y_2^*$ retains `wt = 1` zero-modes, and because $\alpha(G_{2,2}(C_p)) = \alpha(C_p) \le 3 < 4$, zeroing all $k_{\mathrm{ne}}=1$ orbits migrates `Thm S65(a)`'s codimension-1 zero-sum lock to **codimension 2**: for every $k_{\mathrm{ne}}(u) = 2$ non-edge, the diagonal $M_4(\Delta y_4)$ perturbation summed over the codim-2 hyperplane $H_{12} = \{\chi : \chi_1 = \chi_2 = 0\}$ vanishes identically:
> $$\sum_{\chi \in H_{12}} M_4(\Delta y_4)(\chi)_{u,u} \equiv 0$$
> (verified to exact error `0.0` on $G_{3,2}(C_5)$ with `12` zero 2D fibers/pair and `9.83e-15` on $G_{3,2}(C_7)$ with `48` zero 2D fibers/pair; `pure_y4_wt1_boost_max = -5.30e-10 <= 0` on $G_{3,2}(C_5)$).

| Graph | $N$ | $K$ | Vars | $\alpha(G_{d,2})$ | $\vartheta^+(G_{d,2})$ | Certified $\mathrm{Las}_2^+(G_{d,2})$ | `%` of $\vartheta^+$ | `wt >= 2` in $H_{12}$ | $H_{12}$ Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $G_{2,2}(C_5)$ | `25` | `2` | `2` | `2` | `2.236068` | `2.000000` | `89.443%` | `0 / 1` | **LOCKED** |
| $G_{2,2}(C_7)$ | `49` | `8` | `6` | `3` | `3.317667` | `3.000003` | `90.425%` | `0 / 1` | **LOCKED** |
| $G_{3,2}(C_5)$ | `125` | `22` | `13` | `4` | `5.000000` | `4.000001` | `80.000%` | `0 / 5` | **LOCKED** |
| $G_{3,2}(C_7)$ | `343` | `104` | `1,465` | `9` | `11.006916` | **`[9.000000, 9.105243]`** *(Parseval ADMM UB)* | **`81.77%..82.72%`** | `0 / 7` | **LOCKED** |
| $G_{4,2}(C_5)$ / $G_{4,2}(C_7)$ | `625` / `2401` | — | — | — | `11.1803` / `36.5173` | *(evaluated in Part 4)* | — | **`16 / 25`** / **`36 / 49`** | **UNLOCKED** |

At $d=2, 3$, $H_{12}$ contains zero `wt >= 2` blocks, locking `Las_2^+(G_{3,2}(C_7))` within `1.2%` of $\alpha = 9$ (far below $\vartheta^+ = 11.006916$). A sharp **dimensional phase transition** occurs at $d=4$, where $H_{12}$ acquires `16` ($C_5$) and `36` ($C_7$) `wt = 2` blocks.

### 4.2 Part 2 — Exact Soft-$k_{\mathrm{ne}} = 1$ Co-Design Sweep ($C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_5^{\boxtimes 3}$)

| $\varepsilon_{k_{\mathrm{ne}}=1}$ | $C_5^{\boxtimes 2}$ `Las_2^+` (`%` $\vartheta^2$) | $C_7^{\boxtimes 2}$ `Las_2^+` (`%` $\vartheta^2$, `Schur_rk`, `conn_y4`) | $C_5^{\boxtimes 3}$ `Las_2^+` (`%` $\vartheta^3$, `Schur_rk`, `conn_y4`) |
|---|---:|---|---|
| `0.00` (hard $k_{\mathrm{ne}}\ge 2$) | `2.000001` (`40.00%`) | `3.000041` (`27.26%`, `rk=6/20`, `1.0000`) | `4.000023` (`35.78%`, `rk=15/49`, `0.9998`) |
| `0.15` | `2.301764` (`46.04%`) | `4.143327` (`37.64%`, `rk=18/20`, `0.9998`) | `5.014390` (`44.85%`, `rk=47/49`, `0.9999`) |
| `0.30` | `2.697658` (`53.95%`) | `5.220389` (`47.43%`, `rk=19/20`, `0.9991`) | `6.259707` (`55.99%`, `rk=47/49`, `0.9999`) |
| `0.50` / `0.60` | `3.428880` (`68.58%`) | `7.109621` (`64.59%`, `rk=16/20`, `0.9977`) | `8.590596` (`76.84%`, `rk=45/49`, `0.9998`) |
| `1.00` | `4.497200` (`89.94%`) | `9.696450` (`88.09%`, `rk=15/20`, `0.9943`) | `10.330038` (`92.40%`, `rk=44/49`, `0.9996`) |
| **`free` (exact `Las_2^+`)** | **`5.000000` (`100.00%`)** | **`10.008759` (`90.93%`, `rk=16/20`, `0.9933`)** | **`10.433409` (`93.32%`, `rk=43/49`, `0.9995`)** |

**Structural Finding:** Exact `Las_2^+` optima NEVER uniformly suppress $k_{\mathrm{ne}}=1$ orbits; uniform suppression destroys value monotonically down to $\alpha(G_{d,2})$. Instead, optimal co-designs **selectively crush axis-aligned $k_{\mathrm{ne}}=1$ orbits** `(0,...,0,3)` while **boosting mixed $k_{\mathrm{ne}}=1$ orbits** `(1,...,1,3)`, paired with `>99.3%` connected high-rank non-rank-1 $y_4$ (`Schur_rk = 16/20`, `top2 = [0.3452, 0.3251]` on $C_7^{\boxtimes 2}$; `43/49`, `top2 = [0.0580, 0.0482]` on $C_5^{\boxtimes 3}$).

### 4.3 Part 3 — **`Thm P2-H2.2`**: Exact 3-Line Cauchy–Schwarz 1D Product-$y_3$ Barrier

> **Theorem P2-H2.2 (1D Product-$y_3$ Cauchy–Schwarz Barrier on $C_7$ vs $C_5$):** For EVERY edge-masking 1D function $g: \mathbb{Z}_p \to \mathbb{R}$ ($g(0) = g(\pm 1) = 1$) obeying linear cancellation $r_p \widehat{g}(0) \le 1$ (where $r_p = \vartheta(C_p)/p$), Cauchy–Schwarz over the $p-3$ non-edge offsets gives the exact lower bound
> $$r_p^3 \, \widehat{g^2}(0)^2 \;\ge\; r_p^3 \left(3 + \frac{(3 - p/\vartheta(C_p))^2}{p - 3}\right)^2.$$
> - On **$C_5$** ($r_5 = 1/\sqrt{5}$): bound = **`0.969194 < 1`** (product $y_3$ passes!).
> - On **$C_7$** ($r_7 = \vartheta(C_7)/7 = 0.473952$): Lovász gives `1.772062`, and the unique Cauchy–Schwarz minimizer $g_{\mathrm{CS}}(2..5) = -0.222521$ slashes this by `-38.6%` to **`1.088875 > 1`** — STILL strictly above `1`! Thus **NO 1D-factorizable product $y_3$ (Lovász or non-Lovász)** can asymptotically clear the `wt = 1` Schur complement on $C_7^{\boxtimes n}$.
> - *Contrast with non-product 1D $S_3$-symmetric $W_3 \ge 0$:* Escapes the product CS barrier (`u=0` base `0.106464` [`pin_X7_row0`] / `0.043383` [`free_nonneg_zero_zm`], full complex norm `0.5201` / `0.3308 < 1`), yet single-coordinate lifting saturates at $\alpha(C_7) = 3 < \vartheta(C_7)$.
> - *`Thm S62` `2p x 2p` complex-LMI verification (`S19-3` true complex SVD):* `c_dom* = 22.029111`, `worst_gm(D1) = 0.913118`, `H1 = 0.971073`, `DH = 0.957687` (`< 1`), `min(DH - |H1|) = +5.77e-4 > 0`.

### 4.4 Part 4 — Direct Complex-Kronecker Co-Design & `wt = 1` LMI on $C_7^{\boxtimes 2}, C_7^{\boxtimes 3}, C_7^{\boxtimes 4}$ ($\beta = 0.70$)

Brute-force verification of $b_0(\chi)$ on $C_7^{\boxtimes 2}$: `err = 7.166257e-15`; symmetry-projected imaginary error across all LMI solves: `max_proj_imag <= 1.171231e-15`.

| Power | Regime | `(0,...,0,1)` `schur_demand_rel` | `(0,...,0,1)` `schur_min_eig / m1` | `(0,...,0,2)` `schur_min_eig / m1` | `wt = 1` LMI Opt Margin (`max_wt1_margin / m1`) | LMI Dim | `wt = 1` PSD? |
|---|---|---:|---:|---:|---:|---:|---|
| $C_7^{\boxtimes 2}$ | A: `S62_Lovasz` | `1.6111` | `-14.6223` | `-5.2794` | — | — | `false` |
| ($N=49$) | B: `CS_nonLovasz` | `3.1189` | `-2.9527` | `-4.8646` | `-2.3352` | `13` | `false` |
| (`0.12 s`) | C: `hard_kne2` | `0.9623` | `-0.3409` | `-0.1345` | **`+0.1660 > 0`** | `5` | **`true`** |
| $C_7^{\boxtimes 3}$ | A: `S62_Lovasz` | `2.4077` | `-16.9129` | `-8.2484` | — | — | `false` |
| ($N=343$) | B: `CS_nonLovasz` | `4.2042` | `-4.1522` | `-9.8944` | `-3.6020` | `35` | `false` |
| (`0.63 s`) | C: `hard_kne2` | `3.4934` | `-3.0581` | `-3.1712` | **`-1.1636 < 0`** | `21` | **`false`** |
| $C_7^{\boxtimes 4}$ | A: `S62_Lovasz` | `3.5455` | `-9.9477` | `-9.3182` | — | — | `false` |
| ($N=2,401$) | B: `CS_nonLovasz` | `4.7760` | `-4.4848` | `-15.7885` | `-3.6032` | `73` | `false` |
| (`31.89 s`) | C: `hard_kne2` | `7.1702` | `-6.6715` | `-7.1178` | **`-3.5248 < 0`** | `53` | **`false`** |

**Interpretation:** On $C_7^{\boxtimes 2}$, hard-$k_{\mathrm{ne}}\ge 2$ (`Regime C`) achieves a strictly positive `wt = 1` LMI margin (`+0.1660 > 0`) on the `B_1 x {\pm I_2}` trivial subspace, proving that co-designed $y_2^*$ DOES initially relieve the `S62` Lovász deficit (`-14.62 -> +0.166`). However, at $d=3$ (`-1.1636`) and $d=4$ (`-3.5248`), the `wt = 1` LMI margin flips and deepens sharply negative — EVEN AT $d=4$ where $H_{12}$ unlocks `36` `wt = 2` blocks — because (i) `Thm P2-H2.2`'s `1.0889 > 1` Cauchy–Schwarz barrier persists for any 1D-factorizable $(y_3, y_4)$ ansatz, and (ii) the optimal $G_{d,2}$ $y_2^*$ retains exact `wt = 1` zero-modes (`m1` collapses from `0.0142` at $d=2$ to `0.00674` at $d=3$ and `0.00319` at $d=4$, blowing up `schur_demand_rel` from `0.962 -> 3.493 -> 7.170`).

## 5. Mandatory Autopsy -> Wave 2 Mutation Proposal (`P2-H2.v2`)
- **Autopsy:** `P2-H2.v1` seals TWO natural instantiations of the `Thm S65(b)` escape via rigorous Tier III barriers:
  1. **Hard $k_{\mathrm{ne}} \ge 2$ (`G_{d,2}`) is dead at finite $d$ and under factorizable $y_4$ (`Thm P2-H2.1`):** Uniformly zeroing $k_{\mathrm{ne}}=1$ triggers the codimension-2 $H_{12}$ trace lock (`Las_2^+(G_{3,2}(C_7)) <= 9.105 << 11.007`) and drives `wt = 1` $m_1(\chi)$ to zero, exploding `schur_demand_rel` at $d = 3, 4$.
  2. **All 1D-factorizable non-Lovász $y_3$ are dead on $C_7^{\boxtimes n}$ (`Thm P2-H2.2`):** The 3-line Cauchy–Schwarz bound proves $r_7^3 \widehat{g^2}(0)^2 \ge 1.088875 > 1$ for every 1D edge-masking $g$ (separating $C_7$ cleanly from $C_5$'s `0.969194 < 1`).
  - Crucially, the exact soft-sweep diagnostics in Part 2 show **how true `Las_2^+` actually works**: it uses **non-factorizable selective $k_{\mathrm{ne}}=1$ asymmetry** (crushing pure-axis `(0,...,0,3)` while boosting mixed `(1,...,1,3)`), combined with `>99%` connected full-rank $y_4$ and non-product $S_3$-symmetric 3-point kernels (`u=0` base `0.043 << 1` in Part 3).
- **Wave 2 Mutation (`P2-H2.v2` — Dual-Track Resolution of the Final `1.37%` Gap):**
  1. **Primal Track (`P2-H2.v2a` — Multi-Coordinate Non-Factorizable Selective-Axis-Crush Co-Design):** Replace both 1D-product $y_3$ and uniform hard-$k_{\mathrm{ne}}\ge 2$ with a **2-coordinate / block-entangled $S_3$-symmetric non-product $(y_2, y_3, y_4)$ tensor ansatz** built by tensoring optimal $C_7^{\boxtimes 2}$ (or $C_7^{\boxtimes 3}$) `Las_2^+` blocks (which natively exhibit selective axis-crush `(0,...,0,3)` + mixed `(1,...,1,3)` boost + non-product `W_3` base `< 0.11` + `>99%` connected $y_4$), and test its `wt <= 1` `2p x 2p` LMI margin on $C_7^{\boxtimes 4}$ and $C_7^{\boxtimes 6}$ to determine if `lim_n Las_2^+(C_7^{\boxtimes n})^{1/n}` actually reaches `3.317667` (`100%` of $\vartheta_7$).
  2. **Dual Track (`P2-H2.v2b` — Direct `wt <= 1` Dual Certificate Search on $C_7^{\boxtimes 3}, C_7^{\boxtimes 4}$):** Leverage our zero-solver-trust BLAS Parseval ADMM (`< 80 MB` RAM) to extract the dual certificate of full `Las_2^+(C_7^{\boxtimes 3})` (`Cor S66` UB `35.0803 -> root 3.2736`), decompose its dual trace by Hamming weight (`wt = 0, 1, 2, 3`), and test whether a **universal `wt <= 1` dual template** generalizing `Thm P2-H2.1`/`Thm P2-H2.2` proves $\lim_{n\to\infty} \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} < \vartheta(C_7)$ strictly (or exposes the exact dual slack that `P2-H2.v2a` must saturate). *(Strict reminder: any finite-$d$ `Las_2^+` dual bound is ONLY for the asymptotic `Las_2^+` limit question, never a `G3`-sound bound on $\Theta(C_7)$ per `Thm W30.1`.)*
