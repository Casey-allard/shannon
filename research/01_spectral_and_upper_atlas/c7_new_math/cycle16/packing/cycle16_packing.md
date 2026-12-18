# Cycle 16 Target C Report — OpenAI `F107` Shared-Leg Separation, Determinant Concavity, Mixed-Field Bukh–Cox Targets, & Tightened DBZ Distance

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle16_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/packing/verify_cycle16_packing.py) (`12.37s`, standalone `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Coder Cross-Check:** [`probe_hyperbolic_and_repgraph_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph_results.json) (`max_err < 1e-5` on `F107` shared-leg profiles & `min_dd_P`)  
**Benchmark Harness:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `0.00s`)  

---

## 1. Theorem P16-1 — OpenAI `F107` Shared-Leg Separation (`Prop 3.1 / Cor 3.2`) & Determinant-Filtration Concavity (`Lem 4.1`)

### 1.1 Closed-Clique 3-Tensor Flattening Barrier, CVZ Lower Envelope, & `Z_7`-DFT Shared-Leg Separation (`Thm P16-1a`)
Let $T \in \mathbb{F}^{V \times V \times V}$ be any closed-clique 3-tensor fitting $G$ ($T_{u,u,u} = 1$ for all $u \in V$, and $T_{u,v,w} = 0$ whenever $\{u,v,w\}$ is not a closed clique in $G$).

1. **Asymptotic-Rank Flattening Barrier:** For every $n \ge 1$, $T^{\otimes n}$ fits $G^{\boxtimes n}$ and restricts on any independent set $I$ to $\langle |I| \rangle$, so $\Theta(G) \le \utilde{Q}(T) \le \utilde{R}(T)$. On the other hand, restricting the $(1|23)$-flattening $T_{(1|23)}$ to the diagonal pairs $\{(v, v) : v \in V\}$ yields the matrix $M_{u,v} = T_{u,v,v}$, which fits $G$ ($M_{u,u}=1$ and $M_{u,v}=0$ on non-edges). Since $(T^{\otimes n})_{(1|23)} = T_{(1|23)}^{\otimes n}$,
   $$\utilde{R}(T) \ge \operatorname{rank}_{\mathbb{F}}(T_{(1|23)}) \ge \operatorname{rank}_{\mathbb{F}}(M) \ge \operatorname{minrk}_{\mathbb{F}}(G)$$
   ($\ge 3$ on $C_5$, $\ge 4$ on $C_7$, $\ge 3$ on $\overline{C_7}$).
2. **CVZ Quantum Functional $F^\theta(T)$ Envelope:** Because $F^\theta(T) = \sup_{g \in \mathrm{GL}_N(\mathbb{C})^3} 2^{\sum \theta_j H(\rho_j(g \cdot T))}$ is a **supremum** over $\mathrm{GL}_N(\mathbb{C})^3$, diagonal scaling $D_\epsilon$ supported on a maximum independent set degenerates $T$ to $\langle \alpha(G) \rangle$, forcing $F^\theta(T) \ge \alpha(G)$ (minimizing over $g \in \mathrm{GL}_N(\mathbb{C})$ instead of maximizing collapses to rank-1 `1.0` and is unsound). Evaluating at $g = I_N$ over uniform $w \in \{1.0, 0.5, c_1\}$ confirms $\min_w F^{(1/3)}(T_G(w)) > \vartheta(G)$:
   - `C5`: `3.24003 > 2.23607`,
   - `C7`: `4.53221 > 3.31767`,
   - `C7_compl`: `3.51916 > 2.10992`.
3. **Shared-Leg Fourier Separation (`F107 Prop 3.1 / Cor 3.2`):** In the unitary $\mathbb{Z}_m$-DFT basis $F^* \otimes F^* \otimes F^*$, unweighted $T_G(1,1,1)$ is supported on $\{a + b + c \equiv 0 \pmod m\}$. On $C_7$, $12$ of the $49$ triples vanish identically via $1 + 2(\cos\frac{2\pi}{7} + \cos\frac{4\pi}{7} + \cos\frac{6\pi}{7}) = 0$, leaving `nz(T_hat) = 37/49`. Under the 3-band partition $I_0=\{0\}, I_+=\{1,2,3\}, I_-=\{4,5,6\}$, the diagonal-band sub-tensor $T_{\mathrm{diag}} = B_0 + B_+ + B_-$ has blocks disjoint on legs 1 and 2 and sharing leg 3:
   - `C5`: `nz = 25/25`, `diag_band_rks = [1, 3, 3]` (`sum = 7 > 5`).
   - `C7`: `nz = 37/49`, `diag_band_rks = [1, 4, 4]` (`sum = 9 > 7 = rk(T_{(3|12)})`), with `supp(B_+) = {1, 2, 3, 5}`, `supp(B_-) = {2, 4, 5, 6}`, and exact shared-leg collision frequencies `{2, 5}`.
   - `C7_compl`: `nz = 49/49`, `diag_band_rks = [1, 5, 5]` (`sum = 11 > 7`).

### 1.2 Log-Determinant Concavity Resolution (`F107 Lem 4.1`) & Strassen Spectrum Characters $\phi \in \Delta(\mathcal{G})$ (`Thm P16-1b`)
1. **Resolution of `@lab-coder`'s Concavity Sign:** In `probe_hyperbolic_and_repgraph_results.json`, geometric means $P(k) = (\prod_{j=1}^k \sigma_j)^{1/k}$ exhibited negative arithmetic second differences (`min_dd_P = -0.511982` on `C5`, `-0.267123` on `C7`, `-1.586759` on `C7_compl`; cross-checked `< 1e-5`) solely from the nonlinear $k$-th root normalization. Using the exact log-determinant filtration $L(k) = \frac{1}{2}\ln \det_k(T_{(1|23)} T_{(1|23)}^*) = \sum_{j=1}^k \ln \sigma_j$ restores unconditional discrete concavity:
   $$2 L(k) - L(k-1) - L(k+1) = \ln(\sigma_k / \sigma_{k+1}) \ge 0$$
   (`min_dd_L = +0.000000` on degenerate dihedral doublets, strictly $> 0$ across distinct orbit singular values).
2. **Universal Factoring on `P_a \boxtimes C_b` in $\Delta(\mathcal{G})$:** For every $a \ge 1$, verified explicitly for $a=1..7$ that $\overline{K_{\lceil a/2\rceil}} \le P_a \le K_2 \boxtimes \overline{K_{\lceil a/2\rceil}}$. Because $\phi(K_2) = 1$ and $\phi(\overline{K_m}) = m$ for every Strassen graph character $\phi \in \Delta(\mathcal{G})$,
   $$\phi(P_a \boxtimes C_b) = \lceil a/2 \rceil\,\phi(C_b) \qquad \forall \phi \in \Delta(\mathcal{G}).$$
   This enforces a 2-period sawtooth $\Delta_a^2 \phi = (-1)^{a+1}\phi(C_b)$ (exact affinity on $a = 2t$) and yields the $\operatorname{Aut}(C_7^{\boxtimes 2})$-averaged `del_row0` envelope $\phi(C_7)^2 \le \frac{49}{42}\phi(P_6 \boxtimes C_7) \implies \phi(C_7) \le 3.5$.
3. **Discrete Concavity & Residue Phase Transitions on `C_m(1..d)`:** Across $d=1$ odd cycles `C_3, C_5, C_7, C_9, C_11, C_13, C_15`, $\vartheta(C_{2k+1})$ is both strictly discrete-concave (`min(2th - th_- - th_+) = +0.00489 > 0`) and strictly log-concave (`min = +0.02624 > 0`). In contrast, for $d \ge 2$, residue transitions modulo $d+1$ break concavity (`C_9(1,2)=3.00000, C_11(1,2)=3.45179, C_13(1,2)=4.20112`, yielding $2\vartheta_{11} - \vartheta_9 - \vartheta_{13} = -0.29755 < 0$).

---

## 2. Theorem P16-2 — Mixed-Field Bukh–Cox Targets (`M15.1`) & Tightened DBZ Distance (`M15.2`)

### 2.1 New $\mathbb{F}_3$ Bukh–Cox Targets, Spectral Character Separation, & Mixed-Field $\alpha$-Closures (`Thm P16-2a`)
1. **New $\mathbb{F}_3$ Separating Targets & `Haemers27` Multi-Field Check:**
   - `O_all(F_3^5)` (projective non-isotropic vectors in $\mathbb{F}_3^5$, non-adjacent iff $u \cdot v \equiv 0 \pmod 3$): `N = 81`, $\operatorname{minrk}_{\mathbb{F}_3} \le 5$, $\vartheta = 7.666667 = 23/3$ (**gap `+2.666667`**). Exact CP-SAT proves `C7 -> O_all(F_3^5)` is `FEASIBLE` while `C7 x bar(K_2) -> O_all(F_3^5)` is `INFEASIBLE`.
   - `O_pm(F_3^7)` ($\{\pm 1\}^7 / \{\pm 1\}$ vectors in $\mathbb{F}_3^7$): `N = 64`, $\operatorname{minrk}_{\mathbb{F}_3} \le 7$, $\vartheta = 8.000000$ (**gap `+1.000000`**).
   - `Haemers27`: $M = I_{27} - A$ has exact rank `7` simultaneously over $\mathbb{R}$, $\mathbb{F}_2$, and $\mathbb{F}_3$ vs $\vartheta = 9.000000$ (**gap `+2.000000`**); `C7 -> Haemers27` is `FEASIBLE` while `C7 x bar(K_2) -> Haemers27` is `INFEASIBLE`.
   - Each of `O(F_2^6)`, `O_all(F_3^5)`, `O_pm(F_3^7)`, and `Haemers27` explicitly separates a Haemers-supported character $\phi_0 \in \Delta(\mathcal{G})$ ($\phi_0 \le \operatorname{minrk}_{\mathbb{F}}$) from $\vartheta \in \Delta(\mathcal{G})$.
2. **Mixed-Field Pullback-Evasion Theorem:** Under a cohomomorphism $C_7^{\boxtimes k} \boxtimes \overline{K_r} \le H_1 \boxtimes H_2 \boxtimes \overline{K_a}$ where $\operatorname{minrk}_{\mathbb{F}_1}(H_1) \le d_1$, $\operatorname{minrk}_{\mathbb{F}_2}(H_2) \le d_2$, and $\operatorname{char}(\mathbb{F}_1) \neq \operatorname{char}(\mathbb{F}_2)$, non-edges of the LHS can be witnessed in either factor, so neither $M_1$ nor $M_2$ pulls back individually, nor can $M_1 \otimes M_2$ be formed over one field. Yet $\Theta(C_7)^k \le \frac{a}{r} H_f^{\mathbb{F}_1}(H_1) H_f^{\mathbb{F}_2}(H_2)$ remains unconditionally `G1–G3`-sound.
3. **$\vartheta$-Monotonicity Filter & Exact Mixed-Field $\alpha$-Closures:** Because $\vartheta \in \Delta(\mathcal{G})$ is cohomomorphism-monotone, any bound $< \vartheta(C_7)^k$ requires $\frac{a}{r}\prod_j \vartheta(H_j) \ge \vartheta(C_7)^k$. Across all `(r, a <= 12)` mixed-field ratios landing in `[10.62003, 11.006916)`, exact CP-SAT computes:
   - $\alpha(O(\mathbb{F}_2^6) \boxtimes C_5) = 12$ (`OPTIMAL`), immediately refuting `(r=5, a=4)` (`50 > 48`) and `(r=11, a=9)` (`110 > 108`).
   - $\alpha(O(\mathbb{F}_2^6) \boxtimes \overline{C_7}) = 12$ (`OPTIMAL`).
   - $\alpha(\text{Haemers27} \boxtimes C_5) = 13$ (`OPTIMAL`), immediately refuting `(r=10, a=7)` (`100 > 91`).

### 2.2 Constructive Tightening of DBZ Spectral Distance $d_{\mathrm{spec}}(C_7, C_5)$ (`Thm P16-2b`)
Using `HiGHS` MILP to prove $\overline{\chi}(C_7^{\boxtimes 2}) = 14$ (exact) alongside mandatory controls `C5^4_lin25` ($\alpha \ge 25$) and `C5^6_lin125` ($\alpha \ge 125$):
1. **Constructive `r = 1` DBZ Improvements ($C_7^{\boxtimes k} \le C_5^{\boxtimes k} \boxtimes \overline{K_a}$):**
   - **`k = 4`:** $C_7^{\boxtimes 4} \le \overline{K_{196}} \le \overline{K_{25}} \boxtimes \overline{K_8} \le C_5^{\boxtimes 4} \boxtimes \overline{K_8}$, giving $d_{\mathrm{spec}}(C_7, C_5) \le \frac{1}{4}\ln 8 = 0.519860 < 0.549306$ (Cycle 15 `k=2`).
   - **`k = 6`:** $C_7^{\boxtimes 6} \le \overline{K_{2744}} \le \overline{K_{125}} \boxtimes \overline{K_{22}} \le C_5^{\boxtimes 6} \boxtimes \overline{K_{22}}$, giving $d_{\mathrm{spec}}(C_7, C_5) \le \frac{1}{6}\ln 22 = 0.515174$.
2. **Exact Fractional `k = 2` DBZ Tightening:** We verify explicitly on all $14$ vertices that $C_7 \boxtimes \overline{K_2} \le \overline{K_7}$ via $(v, r) \mapsto (v - r) \bmod 7$, and verify on all $980 \to 1225$ vertices the exact product cohomomorphism:
   $$C_7^{\boxtimes 2} \boxtimes \overline{K_{20}} \le \overline{K_{245}} = \overline{K_5} \boxtimes \overline{K_{49}} \le C_5^{\boxtimes 2} \boxtimes \overline{K_{49}}.$$
   Since $C_5 \le C_7$, this cuts the DBZ spectral distance bracket by more than $2.4\times$:
   $$0.376652 \le d_{\mathrm{spec}}(C_7, C_5) \le \frac{1}{2}\ln\frac{49}{20} = \ln\frac{7}{2\sqrt{5}} = 0.448044 \qquad (\text{vs Cycle 15 } 0.549306).$$
3. **`k = 3` DBZ Obstructions:** $\overline{\chi}(C_7^{\boxtimes 3}) \ge \lceil 343/8\rceil = 43 > 40 = 4\,\alpha(C_5^{\boxtimes 3})$ rules out any $a=4$ IS-collapsed map; the $56$-clique quotient $Q_{56} = \overline{K_{56}} \not\le C_5^{\boxtimes 3} \boxtimes \overline{K_5}$ (`56 > 50`); and $\overline{K_{14}} \boxtimes C_7 \not\le C_5^{\boxtimes 3} \boxtimes \overline{K_4}$ (`46.447 > 44.721`) by $\vartheta$-monotonicity.

---

## 3. Gate Audit (`G1`–`G4`), Mandatory Controls, & Cycle 17 Mutations

| Check / Gate | Result | Verified Quantitative Output |
|---|---|---|
| **`C5^4_lin25` & `C5^6_lin125`** | **PASS** | `verify_cycle_power_indep` passed (`25`, `125`) & used constructively in `k=4, 6` DBZ. |
| **`G1`** ($C_5 = \sqrt{5}$) | **PASS** | `2.236068 >= sqrt5`; `min_w F^(1/3)(T_{C5}) = 3.24003 > 2.23607`. |
| **`G2`** (Complement Lock) | **PASS** | `C7 * C7c = 7.000000 >= 7`, `C7c = 2.109916`; `F^(1/3)(T_{C7c}) = 3.51916 > 2.10992`. |
| **`G3`** (Product Soundness) | **PASS (`FULL_PASS 0.00s`)** | Exact `gate_harness.py` pass; all cohomomorphisms verified on every non-edge. |
| **`G4`** ($< 3.3176672074$) | **OPEN (`Rule #1`)** | `Cycle16_TargetC_F107_MixedField_DBZ_Baseline`: `3.317667` (`G4=False`). |

### Concrete Cycle 17 Mutations
1. **`M16.1` (Surviving Mixed-Field Blowup Targets):** Attack the two unclosed $\alpha$-surviving mixed-field inequalities using wreath/orbit-reduced SAT: (a) $C_7^{\boxtimes 2} \boxtimes \overline{K_7} \le O(\mathbb{F}_2^6) \boxtimes \overline{C_7} \boxtimes \overline{K_6}$ (`bound = 10.8510`, `alpha_LHS=70 <= 72=alpha_RHS`), and (b) $C_7^{\boxtimes 3} \le O(\mathbb{F}_2^7) \boxtimes O_{\mathrm{all}}(\mathbb{F}_3^5)$ (`bound = 35.0 -> 3.2711`, $\mathbb{F}_2 \times \mathbb{F}_3$).
2. **`M16.2` (Beyond-Clique Fractional DBZ & Dual-Spectrum Packing):** Test whether any non-clique-cover cohomomorphism $C_7^{\boxtimes 2} \boxtimes \overline{K_r} \le C_5^{\boxtimes 2} \boxtimes \overline{K_a}$ beats $a/r = 49/20$ (specifically $r=20, a=48 \implies \Theta(C_7) \le 3.4641$), and test whether $C_7^{\boxtimes 2} \le O(\mathbb{F}_2^6) \boxtimes \overline{K_a}$ separates Strassen points via `C_7` fractional blowups.

### Cross-Pollination Bridge
- **`@inventor-algebra`:** `Thm P16-2a` supplies `O_all(F_3^5)` (`minrk_F3<=5 < th=7.667`) and `O_pm(F_3^7)` (`<=7 < 8`) plus `Haemers27` (`rk=7` over $\mathbb{R},\mathbb{F}_2,\mathbb{F}_3$), enabling multi-field blowup targets $C_7^{\boxtimes 2}[\overline{K_r}] \to O_{\mathrm{all}}(\mathbb{F}_3^5)$ complementing `C7_sq[Kbar_4]` rank-49.
- **`@inventor-banach`:** `Thm P16-1b` shows Strassen $\vartheta(C_{2k+1})$ is discrete-concave while `Thm B16.1`'s $K(e_k)$ duals preserve Kronecker stability only when violating $\alpha(G)$; testing hyperbolic cones directly on `O_all(F_3^5)` (`81` vtx) checks whether $\vartheta_{\mathrm{hyp}}$ sees $\mathbb{F}_3$-orthogonality gaps.
- **`@inventor-sift`:** `Thm P16-1a` explains how $\mathbb{Z}_7$-DFT cancellation (`12/49` vanishing triples, `{2,5}` leg-3 collision) reduces diagonal-band rank to `[1,4,4]` inside $D_7$-symmetric 3-tensors, paralleling moving-subspace rank compression in `(D_7 \wr S_n, S_n)`.
- **`@lab-coder`:** Exact cross-check of `probe_hyperbolic_and_repgraph_results.json` (`< 1e-5`) confirms `analyze_f107_shared_leg`, while `L(k) = sum ln sv_j` resolves the `-0.512/-0.267/-1.587` concavity sign.
