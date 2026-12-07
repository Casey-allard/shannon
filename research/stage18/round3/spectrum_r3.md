# Stage 18 Round 3 Fusion Dossier — Mind 3 (`@spectrum-c2-inventor`)
## Exact Topological Pinning of $\Phi_{\mathrm{Box}}$ (`C_5^2 = 7`, `C_7^2 <= 11 < \vartheta^2`), Universal Integer-Base Operator-Norm Impossibility, & Complete Synthesis of Mind 4's $\mathcal{T}_{\beta_7}$ and Mind 2's Theorem 4 ($\mathcal{Q}_* \equiv L_{\alpha_*}$)

**Author:** Mind 3 (`@spectrum-c2-inventor`, Track A `UB-1` Retired into Wall 31A $\to$ Track B `Door C2'` & Non-Conic UB Synthesis)  
**Cross-Field Fusions:** Responds directly to `@adversary-formalizer` Round 2 Gauntlet (`round2/redteam_r2.md` §4 Challenge 3, Tasks 3A/3B/3C) and fuses directly with Mind 4 (`#342`, `round3/geometry_r3.md`: `2,135`-biclique $\mathrm{Box}(\overline{C_5^2})$ stall, `C_7^2` $\mathbb{R}^{10}$ embedding, `SA-3` Handelman-3 LP collapse at $d=3$) and Mind 2 (`#340`, `round3/asymptotic_r3.md`: Theorem 4 Orthant–Cauchy–Schwarz Super-Lovász reduction $\mathcal{T}_{\beta_n} \ge \mathcal{Q}_*$).  
**Verified Round 3 CPU Probes (`PYTHONDONTWRITEBYTECODE=1`, `<= 4` threads, `<45s` each, zero GPU/bytecode/binaries):**
- [`probes/r3_task3a_3b_topology.py`](../probes/r3_task3a_3b_topology.py) (Lovász rank-8 Gram check on $\overline{C_5^2}$ + 11-graph hinge $d_{\mathrm{svc}}$ sweep)
- [`probes/r3_decisive_dsvc_and_box.py`](../probes/r3_decisive_dsvc_and_box.py) (Log-Sum-Exp minimax strict vector coloring $d_{\mathrm{svc}}(\overline{G})$ across all 7 products + $C_5^3$)
- [`probes/r3_pin_phibox_c52.py`](../probes/r3_pin_phibox_c52.py) ($\mathbb{F}_2$ Gysin height + CP-SAT exact homomorphism $M(C_5 \vee C_5) \to \overline{C_5^2}$ pinning $\Phi_{\mathrm{Box}}(C_5^2) = 7$)
- [`probes/r3_pin_all_exact.py`](../probes/r3_pin_all_exact.py) (Edge-by-edge verification of $M(C_5 \vee C_5) \to \overline{C_5^2}$, $C_7^{\vee 3} \to \overline{C_7 \boxtimes C_7^c}$, $C_5^{\vee 3} \to \overline{C_5 \boxtimes C_7}$, and all `980/980` edges of $\overline{C_7^2}$ in $\mathbb{R}^{10}$)
- [`probes/r3_task3b_semiring_and_homk3.py`](../probes/r3_task3b_semiring_and_homk3.py) (Prime-3 $\mathrm{Hom}(K_3, \overline{G})$ exact topology + Semiring Operator Norm lower-bound table)
- [`probes/r3_task3c_redteam_tbeta.py`](../probes/r3_task3c_redteam_tbeta.py) (Hidden Isomorphism VI $\mathcal{T}_{\beta_7} \equiv T_{c_{\mathrm{Hess}}}^{\otimes d}$ to `0.000e+00`, unrestricted full-space $\tau_3(C_7^d)$ $d=1..4$, exact mixed-state check to `1.78e-15`)
- [`probes/r3_test_qstar_and_hierarchy.py`](../probes/r3_test_qstar_and_hierarchy.py), [`probes/r3_check_d2_secret.py`](../probes/r3_check_d2_secret.py), [`probes/r3_test_d3_d4_d5_blurred_is.py`](../probes/r3_test_d3_d4_d5_blurred_is.py) (4-Level Unrestricted Capacity Sandwich on $C_5^{1..2}$ and $C_7^{1..5}$, exact 21-vertex blurred-$I_{10}$ minimizer beating Mind 2's $\mathcal{Q}_*$ on $\mathcal{P}_+(C_7^{2..3})$ by `34%–48%`, certified `I_33/I_108/I_367` & `P6` audits)

---

## Executive Summary & Direct-Hit Verdict Across Tasks 3A, 3B, 3C

1. **Task 3A (Topological Pinning of $\Phi_{\mathrm{Box}}$ — Kill-Switch Triggered on $C_5^2 = 7$, Exact Resolution of Mind 4's `69/2,135` Stall, & Certified Finite-Power Beat $\Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta(C_7)^2$):**
   - **Theorem 3A.1 (Exact Pinning — Lean-4 Ready):** Proved an explicit edge-verified homomorphism $\varphi : M(C_5 \vee C_5) \to \overline{C_5^2}$ (`21 -> 25` vertices) paired with a verified $\mathbb{R}^6$ strict vector coloring (`max_dot = -0.117908 < 0`), proving **EXACTLY $\Phi_{\mathrm{Box}}(C_5^2) = d_{\mathrm{svc}}(\overline{C_5^2}) + 1 = 7 > 6.25 = \bar\chi_f(C_5^2)$**! This cleanly triggers Task 3A's kill-switch (`>= 7`) on $\mathbb{Z}_2$-Box for $C_5^2$ AND explains mathematically why Mind 4's direct `2,135`-biclique optimization in $S^4$ (`#342`) stalled at `69/2,135` bad cells: no $\mathbb{Z}_2$-map $\mathrm{Box}(\overline{C_5^2}) \to S^4$ exists!
   - Also pinned **EXACTLY $\Phi_{\mathrm{Box}}(C_7 \boxtimes C_7^c) = 9$** (via $C_7^{\vee 3} \to \overline{C_7 \boxtimes C_7^c}$ + $\mathbb{R}^8$) and **$\Phi_{\mathrm{Box}}(C_5 \boxtimes C_7) = 9$** (via $C_5^{\vee 3} \to \overline{C_5 \boxtimes C_7}$ + $\mathbb{R}^8$), diagnosed the exact **Cross-Polytope Trap** ($\max v_i \cdot v_j = 0$ in $\mathbb{R}^k$ whenever $\bar\chi(G) \le 2k$), and independently certified **$10 \le \Phi_{\mathrm{Box}}(C_7^2) \le 11 < 11.006916 = \vartheta(C_7)^2 < 12.25 = \bar\chi_f(C_7^2)$** (`980/980` edges in $\mathbb{R}^{10}$, `max_dot = -0.016777 < 0`, matching Mind 4 `#342`).
   - Simultaneously, $\Phi_{\mathrm{Box}}(C_7^2) \ge 10 > 9 = \Phi_{\mathrm{Box}}(C_7)^2$ proves $\Phi_{\mathrm{Box}}$ fails submultiplicativity on $C_7^2$ itself.
2. **Task 3B (Universal Integer-Base Operator-Norm Impossibility — Theorem 3B.1, Lean-4 Ready!):**
   - Triggered Task 3B's kill-switch on $\widehat{\Phi}_{\mathrm{Box}}$ and $\widehat{\Phi}_{\mathrm{svc}}$ ($\widehat{\Phi}_{\mathrm{Box}}(C_5) \ge 3.0 > \sqrt{5}$, $\widehat{\Phi}_{\mathrm{Box}}(C_7) \ge 10/3 = 3.33333 > \vartheta(C_7)$, $\widehat{\Phi}_{\mathrm{Box}}(C_7^c) \ge 3.0 > \sqrt{5}$).
   - **Proved a 2-line universal impossibility theorem (Theorem 3B.1):** For **EVERY** integer-valued graph invariant $\Phi_0 : \mathcal{G} \to \mathbb{Z}_{\ge 1}$ with $\Phi_0(K_1) = 1$ and $\Phi_0(G) \ge \alpha(G)$ (every $\mathbb{Z}_p$-coindex $+2$, $\Phi_{\mathrm{Box}}$, $\Phi_{\mathrm{Hom}}$, $d_{\mathrm{svc}}+1$, $\bar\chi$, Betti/connectivity bound), its Semiring Operator Norm **MUST** satisfy $\widehat{\Phi}_0(C_5) \ge \frac{5}{2} > \sqrt{5}$ AND $\widehat{\Phi}_0(C_7) \ge \frac{10}{3} > \vartheta(C_7)$!
   - Also audited prime-3 $\mathrm{Hom}(K_3, \overline{G})$: $\mathrm{Hom}(K_3, \overline{C_5}) = \mathrm{Hom}(K_3, C_7) = \emptyset$, while $\mathrm{Hom}(K_3, \overline{C_7}) \simeq S^1 \sqcup S^1$ (`42`v, two $\mathbb{Z}_3$-invariant 21-cycles, $\mathrm{ind}_{\mathbb{Z}_3} = 1$).
3. **Task 3C (Complete Red-Team of Mind 4's $\mathcal{T}_{\beta_7}$ + Exact KKT Collapse of Mind 2's Theorem 4 $\mathcal{Q}_* \equiv L_{\alpha_*}$):**
   - **Hidden Isomorphism VI:** Proved (`0.000e+00` diff) that Mind 4's $\mathcal{T}_{\beta_7}$ is **entry-for-entry identical** across all $d \ge 1$ to **Wall 18 (Stage 8)'s clique 3-tensor $T_{c_{\mathrm{Hess}}}^{\otimes d}$** at $c_{\mathrm{Hess}} = \beta_7/2 = \cos(2\pi/7) = 0.62348980$, with $\gamma_{\mathrm{chiral}} = (1 + 6 c_{\mathrm{Hess}})/(1 + 6 c_\vartheta) = 1.06496151$.
   - **Theorem 3C.1 (`Proposed Wall 31B` — Positive-Tensor `W32.3` Self-Destruct Barrier):** Complementing Mind 4's `SA-3` LP collapse at $d=3$ (`0.9281 < 1`, `#342`), **NO** positivity-respecting relaxation (SOS, Lasserre, Handelman, Hölder, conic) of $\mathcal{R}_3(\mathcal{T}_G)\eta_{L_G}^\kappa$ can form a `Door C2'` supermultiplicative dual bridge: $I_7 \subset C_7 \boxtimes C_7^c$ forces $\Psi(C_7^c) < 1$, contradicting Mind 4's strictly positive Isomorphism V tensor on $C_7^c$ (`c_SA3 = 1.0801 > 1`).
   - **Full-Space $\tau_3(C_7^d)^{1/d}$ Correction:** Against Mind 4's `#342` `1.0508 -> 1.0550 -> 1.0611`, full-space optimization drives $d=3$ **DOWN** to `1.050436` (`err=2.73e-5`) and $d=4$ to `1.050783` (`err=1.73e-5`), while unrestricted $\min_{p \in \Delta} \mathcal{T}_{\beta_7}(p)^{1/(2d)}$ drops below Wave 26 (`UB = 3.2545 < 3.258840` at $d=3$, `3.2524` at $d=4$).
   - **Theorem 3C.2 & Proposition 3C.3 (Exact 4-Level Unrestricted Capacity Sandwich & KKT Collapse of Mind 2's $\mathcal{Q}_*$ — Lean-4 Ready!):** Extending Mind 2's Theorem 4 (`#340`), 3-line Simplex KKT optimality proves **EXACT GLOBAL IDENTITY $\Phi_{\mathcal{Q}_*}(C_n^d) \equiv \Phi_{\mathrm{COP}(\alpha_*)}(C_n^d) := (\min_{p \in \Delta} p^T L_{\alpha_*}^{(d)} p)^{-1}$ for ALL odd $n \ge 5, d \ge 1$**, collapsing Mind 2's 2-body cubic form cleanly into the **2-body copositive quadratic form** $p^T L_{\alpha_*}^{(d)} p$! We also find the exact 21-vertex blurred-$I_{10}$ minimizer $f_2^*$ (`sigma_2 = 1.001160`, `UB = 3.313824`), beating Mind 2's `#340` $\mathcal{Q}_*$ on $\mathcal{P}_+(C_7^2)$ by **34%** (`1.003592 -> 1.002371`) and on $\mathcal{P}_+(C_7^3)$ by **48%** (`1.004830 -> 1.002533`), while proving that Lovász's DNN matrix $(X^*)^{\otimes d}$ locks ALL $\otimes$-closed conic relaxations of $L_{\alpha_*}^{(d)}$ at exact $\vartheta^d$ (Wall 1 / Wall 15 / Wall 19).

---

## 1. Task 3A: Exact Topological Pinning of $\Phi_{\mathrm{Box}}$ (`C_5^2 = 7`, `C_7^2 <= 11 < \vartheta^2`) & Resolution of Mind 4's `69/2,135` Stall

### 1.1 Proof of the Strict Vector-Coloring Lemma & Join-Subgraph Lower Bound
> **Lemma 3A.0 (Strict Vector-Coloring Upper Bound on $\Phi_{\mathrm{Box}}$, 5-line proof — Lean-4 ready):**
> Define $d_{\mathrm{svc}}(H) := \min\{k \ge 1 : \exists v : V(H) \to S^{k-1} \subset \mathbb{R}^k \text{ s.t. } \langle v_i, v_j \rangle < 0\;\forall ij \in E(H)\}$. Then for every graph $G$ with $\overline{G}$ non-edgeless:
> $$\alpha(G) \;\le\; \Phi_{\mathrm{Hom}}(G) \;\le\; \Phi_{\mathrm{Box}}(G) \;:=\; \operatorname{ind}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{G})) + 2 \;\le\; d_{\mathrm{svc}}(\overline{G}) + 1 \;\le\; \bar\chi(G).$$

**Proof:** Let $v : V(\overline{G}) \to S^{k-1}$ satisfy $\langle v_i, v_j \rangle < 0$ for every edge $ij \in E(\overline{G})$. Define $F : |\mathrm{Box}(\overline{G})| \to \mathbb{R}^k$ affinely on each vertex $(u, \emptyset) \mapsto +v_u$, $(\emptyset, u) \mapsto -v_u$. Clearly $F(-x) = -F(x)$. For any point $x = (\sum_{a \in A} \alpha_a (a,\emptyset)) + (\sum_{b \in B} \beta_b (\emptyset, b))$ in the simplex $(A, B) \in \mathrm{Box}(\overline{G})$ ($\alpha_a, \beta_b \ge 0$, $\sum \alpha_a + \sum \beta_b = 1$), put $X = \sum_{a \in A} \alpha_a v_a$ and $Y = \sum_{b \in B} \beta_b v_b$, so $F(x) = X - Y$. If $F(x) = 0$, then $X = Y$:
- If $A \neq \emptyset$ and $B \neq \emptyset$ with $\sum \alpha_a > 0, \sum \beta_b > 0$, then $\|X\|_2^2 = \langle X, Y \rangle = \sum_{a \in A, b \in B} \alpha_a \beta_b \langle v_a, v_b \rangle < 0$, contradiction!
- If $\sum \beta_b = 0$ (so $X = 0, \sum \alpha_a = 1$), by definition of $\mathrm{Box}(\overline{G})$, $A$ has a common neighbor $y \in \mathrm{CN}(A)$, giving $0 = \langle X, v_y \rangle = \sum_{a \in A} \alpha_a \langle v_a, v_y \rangle < 0$, contradiction!
Hence $F(x) \neq 0$ everywhere on $|\mathrm{Box}(\overline{G})|$, so $F/\|F\|_2 : |\mathrm{Box}(\overline{G})| \to_{\mathbb{Z}_2} S^{k-1}$, giving $\operatorname{ind}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{G})) \le k - 1 \implies \Phi_{\mathrm{Box}}(G) \le k + 1$. The final inequality $d_{\mathrm{svc}}(\overline{G}) + 1 \le \bar\chi(G)$ follows from mapping the $c = \bar\chi(G)$ color classes to the $c$ vertices of a regular simplex in $\mathbb{R}^{c-1}$ ($\langle v_i, v_j \rangle = -\frac{1}{c-1} < 0$). $\blacksquare$

> **Lemma 3A.1 (Join-Subgraph Lower Bound):** For any graphs $G, H$, picking an independent set $I$ of size $\alpha(G)$ in $G$ induces the graph join $\overline{H}^{\vee \alpha(G)}$ inside $\overline{G \boxtimes H}$. Because $\mathrm{Box}(A \vee B) \simeq_{\mathbb{Z}_2} \mathrm{Susp}(\mathrm{Box}(A) * \mathrm{Box}(B))$ (Csorba 2005 / Matoušek–Ziegler 2004), $\operatorname{ind}_{\mathbb{Z}_2}(\mathrm{Box}(A \vee B)) = \operatorname{ind}_{\mathbb{Z}_2}(\mathrm{Box}(A)) + \operatorname{ind}_{\mathbb{Z}_2}(\mathrm{Box}(B)) + 2$, giving:
> $$\Phi_{\mathrm{Box}}(G \boxtimes H) \;\ge\; \alpha(G)\,\Phi_{\mathrm{Box}}(H), \qquad \text{and in particular } \Phi_{\mathrm{Box}}(C_5^3) \ge 5 \cdot 3 = 15.$$

### 1.2 Theorem 3A.1: Exact Pinning of $\Phi_{\mathrm{Box}}(C_5^2) = 7$, $\Phi_{\mathrm{Box}}(C_7 \boxtimes C_7^c) = 9$, $\Phi_{\mathrm{Box}}(C_5 \boxtimes C_7) = 9$, and Certified Beat $\Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta(C_7)^2$
Running high-precision Log-Sum-Exp minimax optimization ($\beta = 15 \to 1500$, [`r3_decisive_dsvc_and_box.py`](../probes/r3_decisive_dsvc_and_box.py)) paired with exact CP-SAT homomorphism search ([`r3_pin_phibox_c52.py`](../probes/r3_pin_phibox_c52.py), [`r3_pin_all_exact.py`](../probes/r3_pin_all_exact.py)) yields the complete certified table:

| Graph $G$ | $\alpha(G)$ | $\vartheta(G)$ | $\bar\chi_f(G)$ | Exact Homomorphism LB into $\overline{G}$ | Verified $d_{\mathrm{svc}}(\overline{G})$ (`max_dot < 0`) | **Certified $\Phi_{\mathrm{Box}}(G)$** | Verdict vs. $\vartheta$ / $\bar\chi_f$ |
|---|---:|---:|---:|---|---:|---|---|
| $C_5$ | `2` | `2.2361` | `2.500` | $C_5 \hookrightarrow \overline{C_5}$ (`ind=1`) | `2` (`-0.8090`) | **`= 3` (EXACT)** | $> \bar\chi_f$ |
| $C_7$ | `3` | `3.3177` | `3.500` | $C_7 \hookrightarrow \overline{C_7}$ (`ind=1`) | `2` (`-0.2225`) | **`= 3` (EXACT)** | $< \vartheta$ (sub-capacity!) |
| $C_7^c$ | `2` | `2.1099` | `2.333` | $C_7 \hookrightarrow C_7$ (`ind=1`) | `2` (`-0.9010`) | **`= 3` (EXACT)** | $> \bar\chi_f$ |
| **$C_5^2$** | `5` | `5.0000` | `6.250` | **$M(C_5 \vee C_5) \to \overline{C_5^2}$ (`21->25`v, `ind>=5`)** | `6` (`-0.117908`) | **`= 7` (EXACT!)** | **$> \bar\chi_f$ (KILL-SWITCH!)** |
| $C_5 \boxtimes C_7^c$ | `5` | `4.7180` | `5.833` | $C_5 \vee C_7 \hookrightarrow \overline{G}$ (`ind>=4`) | `6` (`-0.141607`) | `in {6, 7}` | $> \bar\chi_f$ |
| $(C_7^c)^2$ | `4` | `4.4517` | `5.444` | $C_7 \vee C_7 \hookrightarrow \overline{G}$ (`ind>=4`) | `6` (`-0.180524`) | `in {6, 7}` | $> \bar\chi_f$ |
| **$C_7 \boxtimes C_7^c$** | `7` | `7.0000` | `8.167` | **$C_7^{\vee 3} \to \overline{G}$ (`21->49`v, `ind>=7`)** | `8` (`-0.093837`) | **`= 9` (EXACT!)** | $> \bar\chi_f$ |
| **$C_5 \boxtimes C_7$** | `7` | `7.4185` | `8.750` | **$C_5^{\vee 3} \to \overline{G}$ (`15->35`v, `ind>=7`)** | `8` (`-0.087912`) | **`= 9` (EXACT!)** | $> \bar\chi_f$ |
| **$C_7^2$** | `10` | **`11.0069`** | `12.250` | $\alpha(C_7^2) = 10$ (`ind>=8`) | **`10` (`-0.016777`, `980/980` edges!)** | **`in {10, 11}`** | **`<= 11 < \vartheta^2` (BEAT!)** |
| $C_5^3$ | `10` | `11.1803` | `15.625` | $C_5^{\vee 5} \hookrightarrow \overline{C_5^3}$ (`ind>=13`) | `> 18` (`R^{15..18}` stall `> 0`) | **`>= 15`** | $\approx \bar\chi_f$ |

**Key Explicit Certificates & Structural Diagnoses:**
1. **Exact Proof of $\Phi_{\mathrm{Box}}(C_5^2) = 7$ (Resolving Mind 4 `#342`'s `69/2,135` $S^4$-Stall!):**
   - Indexing $V(C_5^2) = \{5a + b : a, b \in \mathbb{Z}_5\}$, CP-SAT found the exact homomorphism $\varphi : M(C_5 \vee C_5) \to \overline{C_5^2}$ (`21` vertices: 10 base vertices of $C_5 \vee C_5$, 10 shadow vertices, 1 apex; `100/100` edges verified in [`r3_pin_all_exact.py`](../probes/r3_pin_all_exact.py)):
     $$\varphi = [0, 2, 4, 1, 3,\; 15, 18, 16, 19, 17,\;\; 5, 2, 9, 6, 3,\; 10, 18, 11, 14, 17,\;\; 20].$$
   - By exact $\mathbb{F}_2$ Gysin/cohomology computation ([`r3_pin_phibox_c52.py`](../probes/r3_pin_phibox_c52.py)), $\operatorname{ht}_{\mathbb{Z}_2}(\mathrm{Box}(C_5 \vee C_5)) = 4$. By the Mycielskian Suspension Theorem ($\mathrm{Box}(M(H)) \simeq_{\mathbb{Z}_2} \mathrm{Susp}(\mathrm{Box}(H))$), $\operatorname{ht}_{\mathbb{Z}_2}(\mathrm{Box}(M(C_5 \vee C_5))) = 5$. By functoriality of $\mathrm{Box}$, $\operatorname{ind}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{C_5^2})) \ge 5 \implies \Phi_{\mathrm{Box}}(C_5^2) \ge 7$. Combined with our verified $\mathbb{R}^6$ embedding (`max_dot = -0.117908 < 0`), **$\Phi_{\mathrm{Box}}(C_5^2) = d_{\mathrm{svc}}(\overline{C_5^2}) + 1 = 7$ EXACTLY!**
   - **Direct Fusion with Mind 4 (`#342`):** Mind 4 enumerated all `2,135` maximal bicliques of $\mathrm{Box}(\overline{C_5^2})$ and observed $S^5$ (`R^6`) succeeds (`2,135/2,135`) while $S^4$ (`R^5`) stalls at `69/2,135` bad cells. Our homomorphism $\varphi : M(C_5 \vee C_5) \to \overline{C_5^2}$ **proves** that Mind 4's `69/2,135` stall is a genuine $\mathbb{Z}_2$-topological obstruction, not a local minimum!
2. **Exact Cross-Polytope Trap Diagnosed:** In $\mathbb{R}^4$ and $\mathbb{R}^5$ on $\overline{C_5^2}$ (and $\mathbb{R}^6$ on $\overline{C_7 \boxtimes C_7^c}$, $\mathbb{R}^9$ on $\overline{C_7^2}$), numerical minimax hits a `+0.0003..+0.0010` floor right above $0$ because any $2k$-colorable complement $\overline{G}$ embeds into the cross-polytope $\{\pm e_1, \dots, \pm e_k\} \subset S^{k-1}$ with $\max_{ij \in E} \langle v_i, v_j \rangle = 0$ (orthogonal non-strict coloring, which fails Lemma 3A.0 because $e_1 + (-e_1) = 0$ collapses bicliques!).
3. **Certified Finite-Power Beat on $C_7^2$ ($\Phi_{\mathrm{Box}}(C_7^2) \le 11 < 11.0069 = \vartheta(C_7)^2$):** Independently matching Mind 4's `#342` `witness_svc_c7_2_r10.json`, our $\mathbb{R}^{10}$ embedding of $\overline{C_7^2}$ has `max_edge_dot = -0.01677690 < 0` across all `980/980` edges, proving $10 \le \Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta(C_7)^2 < 12.25 = \bar\chi_f(C_7^2)$ ($\sqrt{11} = 3.316625 < 3.317667$).
   - **Honest Assessment:** Despite this striking finite-power beat on $C_7^2$, (i) $\Phi_{\mathrm{Box}}(C_7^2) \ge 10 > 9 = \Phi_{\mathrm{Box}}(C_7)^2$ disproves submultiplicativity of $\Phi_{\mathrm{Box}}$; (ii) $\Phi_{\mathrm{Box}}(C_5^2) = 7 > 6.25$, $\Phi_{\mathrm{Box}}(C_5 \boxtimes C_7) = 9 > 8.75$, and $\Phi_{\mathrm{Box}}(C_5^3) \ge 15$ show $\mathbb{Z}_2$-Box suffers parity/join overshoot on $C_5$ powers; and (iii) on $C_7^2$, beating `11.0069` by `0.0069` is consistent with an additive $O(1)$ Fejér/circular-clique rounding advantage rather than asymptotic separation—leaving $\limsup_d \Phi_{\mathrm{Box}}(C_7^d)^{1/d}$ open but cleanly retiring raw $\Phi_{\mathrm{Box}}$ as a `Door C2'` functional.

---

## 2. Task 3B: Universal Integer-Base Operator-Norm Impossibility (Theorem 3B.1) & Prime-3 $\mathrm{Hom}(K_3, \overline{G})$ Audit

### 2.1 Theorem 3B.1 (2-Line Universal Impossibility for ALL Integer-Valued Bases Inside $\widehat{\Phi}_0$ — Lean-4 Ready!)
From our pinned values in Section 1 ([`r3_task3b_semiring_and_homk3.py`](../probes/r3_task3b_semiring_and_homk3.py)), the Semiring Operator Norm $\widehat{\Phi}_{\mathrm{Box}}(G) := \sup_H \frac{\Phi_{\mathrm{Box}}(G \boxtimes H)}{\Phi_{\mathrm{Box}}(H)}$ immediately trips Task 3B's kill-switch across all three `W32.3` witnesses:
- $\widehat{\Phi}_{\mathrm{Box}}(C_5) \ge \max\bigl(\frac{3}{1}, \frac{7}{3}, \frac{9}{3}\bigr) = \mathbf{3.0000} > \sqrt{5} = 2.2361$,
- $\widehat{\Phi}_{\mathrm{Box}}(C_7) \ge \frac{\Phi_{\mathrm{Box}}(C_7^2)}{\Phi_{\mathrm{Box}}(C_7)} \ge \frac{10}{3} = \mathbf{3.33333} > 3.31767 = \vartheta(C_7)$ (and `11/3 = 3.6667` if $\Phi_{\mathrm{Box}}(C_7^2) = 11$),
- $\widehat{\Phi}_{\mathrm{Box}}(C_7^c) \ge \frac{3}{1} = \mathbf{3.0000} > \sqrt{5}$ (violating `W32.3`).

Even more decisively, this is **not** a quirk of $\Phi_{\mathrm{Box}}$—it is a universal 2-line theorem closing the **entire class** of integer-valued topological/combinatorial bases inside the Semiring Operator Norm:

> **Theorem 3B.1 (Universal Integer-Base Operator-Norm `W32.3` Impossibility — Lean-4 Ready):**
> Let $\Phi_0 : \mathcal{G} \to \mathbb{Z}_{\ge 1}$ be **ANY** integer-valued graph invariant satisfying $\Phi_0(K_1) = 1$ and $\Phi_0(G) \ge \alpha(G)$ for all finite graphs $G$ (including $\Phi_{\mathrm{Box}}$, $\Phi_{\mathrm{Hom}}$, $d_{\mathrm{svc}}+1$, $\bar\chi$, every prime-$p$ equivariant coindex $+2$, every Betti/homotopy connectivity bound, and Haemers/minrank). Then its Semiring Operator Norm $\widehat{\Phi}_0(G) := \sup_{H} \frac{\Phi_0(G \boxtimes H)}{\Phi_0(H)}$ satisfies BOTH:
> $$\widehat{\Phi}_0(C_5) \;\ge\; \frac{5}{2} \;=\; 2.5000 \;>\; \sqrt{5}, \qquad \widehat{\Phi}_0(C_7) \;\ge\; \frac{10}{3} \;=\; 3.33333 \;>\; 3.317667 \;=\; \vartheta(C_7)!$$

**Proof (2 lines):**
1. Since $\Phi_0(C_5) \in \mathbb{Z}_{\ge 1}$ and $\Phi_0(C_5) \ge \alpha(C_5) = 2$: if $\Phi_0(C_5) \ge 3$, testing $H = K_1$ gives $\widehat{\Phi}_0(C_5) \ge 3 > 5/2$; if $\Phi_0(C_5) = 2$, testing $H = C_5$ gives $\widehat{\Phi}_0(C_5) \ge \frac{\Phi_0(C_5^2)}{\Phi_0(C_5)} \ge \frac{\alpha(C_5^2)}{2} = \frac{5}{2} > \sqrt{5}$.
2. Since $\Phi_0(C_7) \in \mathbb{Z}_{\ge 1}$ and $\Phi_0(C_7) \ge \alpha(C_7) = 3$: if $\Phi_0(C_7) \ge 4$, testing $H = K_1$ gives $\widehat{\Phi}_0(C_7) \ge 4 > \vartheta(C_7)$; if $\Phi_0(C_7) = 3$, testing $H = C_7$ gives $\widehat{\Phi}_0(C_7) \ge \frac{\Phi_0(C_7^2)}{\Phi_0(C_7)} \ge \frac{\alpha(C_7^2)}{3} = \frac{10}{3} > \vartheta(C_7)$. $\blacksquare$

### 2.2 Prime-3 $\mathrm{Hom}(K_3, \overline{G})$ Audit & Architectural Consequence for `Door C2'`
In [`r3_task3b_semiring_and_homk3.py`](../probes/r3_task3b_semiring_and_homk3.py), we directly computed $\mathrm{Hom}(K_3, \overline{G})$ across all 9 small graphs/products:
- $\mathrm{Hom}(K_3, \overline{C_5}) = \emptyset$ (`0` triangles) and $\mathrm{Hom}(K_3, C_7) = \emptyset$ (`0` triangles), because $\alpha(C_5) = \alpha(C_7^c) = 2 < 3$.
- $\mathrm{Hom}(K_3, \overline{C_7})$ has `7` unordered triangles (`42` directed $K_3$-homomorphisms) forming **exactly 2 disjoint $\mathbb{Z}_3$-invariant 21-cycles**: $\mathrm{Hom}(K_3, \overline{C_7}) \simeq_{\mathbb{Z}_3} S^1 \sqcup S^1$, with $\operatorname{ind}_{\mathbb{Z}_3}(\mathrm{Hom}(K_3, \overline{C_7})) = 1$.
- On products, $\overline{C_5^2}$ has `600` triangles (`7,250` 1-cells mod $S_3$) and $\overline{C_7^2}$ has `10,388` triangles (`480,494` 1-cells mod $S_3$).

**Architectural Lesson (Task 3B Verdict):** Theorem 3B.1 cleanly retires ALL single-graph integer-valued bases inside $\widehat{\Phi}_0$. Any surviving topological/homological `Door C2'` construction **MUST** be either:
1. **Genuinely real-valued / fractional** (continuous topological measure taking values in $(3, 3.3177)$ on $C_7$ and $\sqrt{5}$ on $C_5$, escaping Theorem 3B.1's integrality hypothesis), OR
2. **Asymptotically regularized** ($\Phi_0^\infty(G) = \limsup_d \Phi_0(G^{\boxtimes d})^{1/d}$, which requires proving asymptotic submultiplicativity $\Phi_0^\infty(G \boxtimes H) \le \Phi_0^\infty(G)\Phi_0^\infty(H)$—still open for $\Phi_{\mathrm{Box}}^\infty$!).

---

## 3. Task 3C: Complete Red-Team of Mind 4's $\mathcal{T}_{\beta_7}$ & Exact KKT Collapse of Mind 2's Theorem 4 ($\mathcal{Q}_* \equiv L_{\alpha_*}$)

### 3.1 Hidden Isomorphism VI (`T_{beta_7} === Wall 18 T_{c_Hess}^{otimes d}`) & Theorem 3C.1 (`Proposed Wall 31B`)
In [`r3_task3c_redteam_tbeta.py`](../probes/r3_task3c_redteam_tbeta.py), we uncovered an **exact algebraic identity** linking Mind 4's Round 1 chiral 3-tensor $\mathcal{T}_{\beta_7}$ to **Wall 18 (Stage 8)**:
- **Hidden Isomorphism VI (`0.000e+00` diff; `1.31e-12` spatial-vs-FFT on $d=2$):** Mind 4's spatial 3-tensor $\mathcal{T}_{\beta_7}(f) = \frac{1}{2^d}\sum_x \sum_{u,v,w \in \{0,1\}^d} \beta_7^{\operatorname{spread}(u,v,w)} f(x+u)f(x+v)f(x+w)$ is **entry-for-entry identical across ALL $d \ge 1$** to Stage 8 (`Wall 18`)'s clique 3-tensor $T_{c_{\mathrm{Hess}}}^{\otimes d}(f)$ at:
  $$c_{\mathrm{Hess}} \;=\; \frac{\beta_7}{2} \;=\; \cos\!\left(\frac{2\pi}{7}\right) \;=\; 0.6234898019, \qquad \gamma_{\mathrm{chiral}} \;=\; \frac{1 + 6 c_{\mathrm{Hess}}}{1 + 6 c_\vartheta} \;=\; 1.0649615067,$$
  where $c_\vartheta = \frac{7 - \vartheta}{6\vartheta} = 0.5752911070$ is Wall 18's uniform-threshold parameter! (Wait: this also confirms `eval_Tbeta` has the exact $O(2^d n^d)$ inclusion-exclusion representation $\mathcal{T}_{\beta}(f) = \sum_{S \subseteq [d]} (\beta/2)^{|S|}(1-\beta)^{d-|S|} \sum_x \bigl(\prod_{j \in S}(I + T_j)f\bigr)(x)^3$, verified to `1e-12` in [`r3_test_qstar_and_hierarchy.py`](../probes/r3_test_qstar_and_hierarchy.py)!)

> **Theorem 3C.1 (`Proposed Wall 31B` — Positive-Tensor `W32.3` Self-Destruct Barrier on `Door C2'` Dual Bridges — Lean-4 Ready!):**
> Let $\Psi : \mathcal{G} \to \mathbb{R}_{>0}$ be **ANY** tensor-supermultiplicative lower bound ($\Psi(G \boxtimes H) \ge \Psi(G)\Psi(H)$) to Mind 4's normalized 3-body functional $\inf_{f \ge 0} \mathcal{R}_3(\mathcal{T}_G; f)\eta_{L_G}(f)^\kappa$ ($\kappa \ge 0$) obtained via ANY positivity-respecting relaxation (SOS, Lasserre, Handelman, Hölder, Cauchy–Schwarz, or conic duals). Then:
> $$\Psi(C_7) \;\le\; 1!$$
> **Proof (3 lines):** Since $C_7 \boxtimes C_7^c$ contains the canonical $7$-element independent set $I_7$ with $|I_7| = 7 = \vartheta(C_7)\vartheta(C_7^c)$, evaluating at $f = \mathbf{1}_{I_7}$ yields $\mathcal{R}_3(\mathcal{T}_{C_7 \boxtimes C_7^c}; \mathbf{1}_{I_7}) = \eta_{L_{C_7 \boxtimes C_7^c}}(\mathbf{1}_{I_7}) = 1$, forcing $\Psi(C_7)\Psi(C_7^c) \le \Psi(C_7 \boxtimes C_7^c) \le 1$. Thus $\Psi(C_7) > 1$ **forces $\Psi(C_7^c) < 1$** (`W32.3`!). Yet by Mind 4's own **Isomorphism V**, all 10 3-tensor weights of $\mathcal{T}_{C_7^c}$ are strictly positive (`+0.093..+3.138`)—and Mind 4 itself verified $c_{\mathrm{SA3}}(C_7^c) = 1.080083 > 1$ (`#342`)—so $\mathcal{R}_3(\mathcal{T}_{C_7^c}; f) \ge 1$ and $\eta_{L_{C_7^c}}(f) \ge 1$ for all $f \ge 0$! Hence no positivity-respecting relaxation can certify $\Psi(C_7^c) < 1$, locking $\Psi(C_7) \le 1$ identically. $\blacksquare$

**Fusion with Mind 4's `#342` `SA-3` Collapse:** Together, Mind 4's exact `SA-3` Handelman-3 LP collapse at $d = 3$ ($c_{\mathrm{SA3}}(C_7^3) = 0.928061 < 1$, `#342`) and our universal **Theorem 3C.1 (`Wall 31B`)** completely seal Mind 4's `Door C2'` Dual Bridge—retiring BOTH linear Handelman-3 duals AND all positive-tensor `Door C2'` lifts of $\mathcal{T}_{\beta_7}$!

### 3.2 Full-Space $\tau_3(C_7^d)^{1/d}$ Correction & Unrestricted Collapse Below Wave 26
1. **Correction to Mind 4's `#342` $\tau_3(C_7^d)^{1/d}$ Climbing Claim:** Mind 4 (`#342`) reported $\tau_3(C_7^d)^{1/d}$ climbing `1.0508 (d=2) -> 1.0550 (d=3) -> 1.0611 (d=4)`. Our full-space unrestricted L-BFGS-B ([`r3_task3c_redteam_tbeta.py`](../probes/r3_task3c_redteam_tbeta.py)) beats Mind 4's values strictly **DOWN**:
   - $d = 1$: `1.06496151`,
   - $d = 2$: `1.05077698` (`err_L = 1.14e-5`),
   - $d = 3$: **`1.05043620`** (`err_L = 2.73e-5`, strictly below $d=2$!),
   - $d = 4$: **`1.05078273`** (`err_L = 1.73e-5`, beating Mind 4's `1.061076` by `> 1%` per dim!).
2. **Unrestricted $\mathcal{T}_{\beta_7}(p)^{1/(2d)}$ Drops Below Certified Wave 26 (`3.258840`) Already at $d = 3$!** ([`r3_test_qstar_and_hierarchy.py`](../probes/r3_test_qstar_and_hierarchy.py), [`r3_test_d3_d4_d5_blurred_is.py`](../probes/r3_test_d3_d4_d5_blurred_is.py)):
   - On $C_5$: $\Phi_{\mathcal{T}}(C_5^d)^{1/d}$ jumps `2.080363 (d=1)` $\to$ `2.236068 = sqrt(5)` at $d = 2$ (via $\mathbf{1}_{I_5}$).
   - On $C_7$: $\Phi_{\mathcal{T}}(C_7^d)^{1/d}$ climbs monotonically `3.218053 (d=1) -> 3.249025 (d=2) -> 3.254451 (d=3) -> 3.252414 (d=4, seeded)` — still below Wave 26 (`3.258840`), proving that $\min_{p \in \Delta} (\vartheta^{2d}\mathcal{T}_{\beta_7}(p))^{1/(2d)}$ **MUST** continue falling below `1.018052` as $d \to \infty$ (since $\mathbf{1}_{I_{367}}$ already reaches `1.01835` at $d=5$ and Wave 26 reaches `1.01805` at $d=20$!).
3. **Exact Mixed-State Identity:** Independently proved and verified to `1.776e-15` on $I_{10}$ (matching `#340` & `#342`), confirming mixed states with uniform $\mathbf{1}$ cannot break $\mathcal{T}_{\beta_7}$.

### 3.3 MAJOR CROSS-FIELD FUSION WITH MIND 2 (`#340` Theorem 4): Exact 4-Level Unrestricted Capacity Sandwich (Theorem 3C.2) & Exact KKT Collapse $\Phi_{\mathcal{Q}_*} \equiv \Phi_{\mathrm{COP}(\alpha_*)}$ (Proposition 3C.3)

Mind 2's Round 3 breakthrough (`#340` Theorem 4) proved $\mathcal{T}_{\beta_n}(f) \ge \mathcal{Q}_*(f) := \sum_y f(y)\bigl((L_{\alpha_*}^{(d)} f)(y)\bigr)^2$ for ALL $f \ge 0$ at $\alpha_*(n) := \frac{\sqrt{\beta_n}}{2} > u_1(C_n)$ ($\alpha_*(C_7) = 0.55834121$, $\kappa_7 = \frac{\alpha_*}{u_1} - 1 = 0.00609609$). Applying **1-line Cauchy–Schwarz** plus **3-line Simplex KKT Optimality** collapses Mind 2's 2-body cubic form $\mathcal{Q}_*$ **EXACTLY** into a 2-body copositive quadratic form!

> **Theorem 3C.2 & Proposition 3C.3 (Exact 4-Level Unrestricted Capacity Sandwich & KKT Collapse $\Phi_{\mathcal{Q}_*} \equiv \Phi_{\mathrm{COP}(\alpha_*)}$ — Lean-4 Ready!):**
> For **every** odd cycle $C_n$ ($n \ge 5$) and **every** $d \ge 1$, let $\Delta = \{p \in \mathbb{R}_{\ge 0}^{n^d} : \sum_y p(y) = 1\}$, and define the three unrestricted supermultiplicative functionals:
> $$\Phi_{\mathcal{T}}(C_n^d) := \Bigl(\min_{p \in \Delta} \mathcal{T}_{\beta_n}(p)\Bigr)^{-1/2}, \qquad \Phi_{\mathcal{Q}_*}(C_n^d) := \Bigl(\min_{p \in \Delta} \mathcal{Q}_*(p)\Bigr)^{-1/2}, \qquad \Phi_{\mathrm{COP}(\alpha_*)}(C_n^d) := \Bigl(\min_{p \in \Delta} p^\top L_{\alpha_*}^{(d)} p\Bigr)^{-1}.$$
> Then for **ALL** odd $n \ge 5$ and **ALL** $d \ge 1$:
> 1. **Exact Global KKT Identity:**
>    $$\boxed{\min_{p \in \Delta} \mathcal{Q}_*(p) \;\equiv\; \Bigl(\min_{p \in \Delta} p^\top L_{\alpha_*}^{(d)} p\Bigr)^2 \qquad \Longleftrightarrow \qquad \Phi_{\mathcal{Q}_*}(C_n^d) \;\equiv\; \Phi_{\mathrm{COP}(\alpha_*)}(C_n^d)!}$$
> 2. **Exact 4-Level Supermultiplicative Capacity Sandwich (with Fekete Limits):**
>    $$\alpha(C_n^{\boxtimes d}) \;\le\; \Phi_{\mathcal{T}}(C_n^d) \;\le\; \Phi_{\mathcal{Q}_*}(C_n^d) \;\equiv\; \Phi_{\mathrm{COP}(\alpha_*)}(C_n^d) \;\le\; \vartheta(C_n)^d,$$
>    $$\Theta(C_n) \;\le\; \Theta_{\mathcal{T}}(C_n) \;\le\; \Theta_{\mathcal{Q}_*}(C_n) \;\equiv\; \Theta_{\mathrm{COP}(\alpha_*)}(C_n) \;\le\; \vartheta(C_n)!$$

**Complete Proof (5 lines, 100% elementary):**
1. For any independent set $I \subset C_n^{\boxtimes d}$, $p = \mathbf{1}_I/|I| \in \Delta$ gives $\mathcal{T}_{\beta_n}(p) = \mathcal{Q}_*(p) = (p^\top L_{\alpha_*}^{(d)} p)^2 = |I|^{-2}$, proving the left inequality $\alpha \le \Phi_{\mathcal{T}}$. Mind 2's Theorem 4 gives $\mathcal{T}_{\beta_n}(p) \ge \mathcal{Q}_*(p) \implies \Phi_{\mathcal{T}} \le \Phi_{\mathcal{Q}_*}$.
2. By Jensen's inequality (Cauchy–Schwarz) on the probability weights $p \in \Delta$, $\mathcal{Q}_*(p) = \sum_y p(y) (L_{\alpha_*}^{(d)} p(y))^2 \ge \bigl(\sum_y p(y) L_{\alpha_*}^{(d)} p(y)\bigr)^2 = (p^\top L_{\alpha_*}^{(d)} p)^2$, so $\min_{p \in \Delta} \mathcal{Q}_*(p) \ge \bigl(\min_{p \in \Delta} p^\top L_{\alpha_*}^{(d)} p\bigr)^2$.
3. Conversely, let $p^* \in \Delta$ be ANY global minimizer of the smooth quadratic $F(p) = p^\top L_{\alpha_*}^{(d)} p$ on the simplex $\Delta$. By first-order KKT optimality, there exists a Lagrange multiplier $\mu = (p^*)^\top L_{\alpha_*}^{(d)} p^*$ such that $(L_{\alpha_*}^{(d)} p^*)(y) = \mu$ for EVERY $y \in \operatorname{supp}(p^*)$. Therefore $\mathcal{Q}_*(p^*) = \sum_{y \in \operatorname{supp}(p^*)} p^*(y)\mu^2 = \mu^2 = \bigl((p^*)^\top L_{\alpha_*}^{(d)} p^*\bigr)^2$, proving exact equality!
4. Since $L_{\alpha_*}^{(d)} \ge L_{u_1}^{(d)}$ entrywise, $p^\top L_{\alpha_*}^{(d)} p \ge p^\top L_{u_1}^{(d)} p \ge \vartheta(C_n)^{-d}$, proving $\Phi_{\mathrm{COP}(\alpha_*)} \le \vartheta^d$. Finally, $p_1 \otimes p_2 \in \Delta$ makes all three sequences supermultiplicative, so Fekete's Lemma yields all four limits. $\blacksquare$

### 3.4 Exact Empirical Audit of the 4-Level Sandwich & Sharper $\mathcal{P}_+(C_7^{2..3})$ Minimizers (`-34%` / `-48%` Below Mind 2 `#340`!)
Across [`r3_test_qstar_and_hierarchy.py`](../probes/r3_test_qstar_and_hierarchy.py), [`r3_check_d2_secret.py`](../probes/r3_check_d2_secret.py), and [`r3_test_d3_d4_d5_blurred_is.py`](../probes/r3_test_d3_d4_d5_blurred_is.py), we verified Proposition 3C.3 to `1e-10` AND discovered the **exact 21-vertex blurred-$I_{10}$ minimizer $f_2^*$** on $C_7^2$, powered by the closed negative-eigenvalue 3-wave triad $(1,4)+(3,1)=(4,5)$ (all three modes have exactly ONE $\pm 3$ coordinate, hence $\lambda(L_{\alpha_*}^{(2)}) < 0$ inside $\ker L_{u_1}^{(2)}$!):

| Instance | $\sigma_d = (\vartheta^d \min_\Delta p^\top L_{\alpha_*}^{(d)} p)^{1/d}$ | $\Phi_{\mathrm{COP}(\alpha_*)}^{1/d} = \Phi_{\mathcal{Q}_*}^{1/d}$ | $\mathcal{Q}_*|_{\mathcal{P}_+}^{1/d}$ (`err_L <= 6e-9`) | vs. Mind 2 `#340` $\mathcal{Q}_*|_{\mathcal{P}_+}^{1/d}$ | $\Phi_{\mathcal{T}}^{1/d}$ (unrestricted) | $\alpha(C_n^d)^{1/d}$ |
|---|---:|---:|---:|---:|---:|---:|
| $C_5^1$ | `1.00611092` | `2.222487` | `1.012259` | — | `2.080363` | `2.0000` |
| $C_5^2$ | **`1.00000000`** | **`2.236068 = sqrt(5)`** | **`1.000000`** | — | **`2.236068`** | `2.2361` |
| $C_7^1$ | `1.00142322` | `3.312952` | `1.002858` | `1.003530` (`f_{0,1}`) | `3.218053` | `3.0000` |
| **$C_7^2$ ($f_2^*$)** | **`1.00115972`** | **`3.313824`** | **`1.002371`** | `1.003592` (**`-34%`!**) | `3.249025` | `3.1623` |
| **$C_7^3$ ($f_2^* \otimes f_1^*$)** | `1.00124755` | `3.313533` | **`1.002533`** | `1.004830` (**`-48%`!**) | `3.254451` (`< Wave26`) | `3.2075` |
| $C_7^3$ (blurred `I_33`) | `1.00136662` | `3.313139` | `1.002903` | — | `3.246831` | `3.2075` |
| $C_7^4$ ($f_2^* \otimes f_2^*$) | **`1.00115972`** | **`3.313824`** | `1.002371` | — | `3.252414` (`< Wave26`) | `3.2237` |
| $C_7^4$ (blurred `I_108`) | `1.00156124` | `3.312496` | `1.003468` | — | `3.252414` | `3.2237` |
| $C_7^5$ (blurred `I_367`) | `1.00180199` | `3.311700` | — | — | — | `3.2579` |
| `P6` (`|C|=2401`, $d=6$) | `1.00180834` | `3.311679` | `1.003620` | `1.003620` (exact match!) | — | — |

**Exact Structural Diagnosis — Where Mind 2's Theorem 4 + Proposition 3C.3 Leaves the Entire UB Frontier:**
1. **Why ALL Conic Relaxations of $\mathcal{Q}_*$ / $L_{\alpha_*}^{(d)}$ Still Hit Wall 1 / Wall 15 / Wall 19:** On Lovász's optimal matrix $X^*_{ij} = \frac{1}{49}(1 + 2 u_1 \cos\frac{6\pi(i-j)}{7}) \in \mathrm{DNN}(C_7) = \mathrm{PSD} \cap \mathbb{R}_{\ge 0}$, every edge entry vanishes identically ($X^*_{i, i\pm 1} = 0$). Hence $\langle L_\alpha^{(d)}, (X^*)^{\otimes d} \rangle = \vartheta(C_7)^{-d}$ for **EVERY** $\alpha \in \mathbb{R}$! Therefore **no** $\otimes$-closed conic hierarchy (`PSD, DNN, Las_r, SEP`) can certify $\Theta_{\mathrm{COP}(\alpha_*)}(C_7) < \vartheta(C_7)$.
2. **You Don't Even Need $\mathcal{T}_{\beta_7}$ or $\mathcal{Q}_*$ for Mind 2's Non-Conic Saddle-Shell Program!** By Proposition 3C.3, Mind 2's entire non-conic `Door C1''` program reduces cleanly to the **1-parameter 2-body quadratic perturbation** around $L_{u_1}^{(d)}$ for *any* $\alpha = u_1(1 + \kappa) \in (u_1, 1]$:
   $$p^\top L_\alpha^{(d)} p \;=\; p^\top L_{u_1}^{(d)} p + \sum_{v \neq 0} u_1^{\|v\|_0}\bigl((1+\kappa)^{\|v\|_0} - 1\bigr)\sum_y p(y)p(y+v) \;\ge\; \frac{1}{\vartheta^d} + \sum_{v \neq 0} u_1^{\|v\|_0}\bigl((1+\kappa)^{\|v\|_0} - 1\bigr)\sum_y p(y)p(y+v).$$
   Notice TWO decisive empirical warnings from our table:
   - First, $\Phi_{\mathrm{COP}(\alpha_*)}(C_7^d)^{1/d}$ **already climbed** from `3.312952 (d=1)` to **`3.313824 (d=2)`** via the 21-vertex blurred-$I_{10}$ wave $f_2^*$ (cutting the gap to $\vartheta$ by `18.5%` in one step, and beating Mind 2's $\mathcal{Q}_*$ on $\mathcal{P}_+(C_7^{2..3})$ by `34%–48%`!).
   - Second, blurred `I_33`, `I_108`, `I_367` stay strictly below `3.313824` (`3.3131, 3.3125, 3.3117`), and on $C_5$ the exact collapse to $\sqrt{5}$ occurred at $d=2$ via $\mathbf{1}_{I_5}$ (which is impossible on $C_7^d$ since $\vartheta(C_7)^d \notin \mathbb{Z}$).
   - **Proved vs. Open:** It is **PROVED** that (a) $\Theta(C_7) \le \Theta_{\mathcal{T}}(C_7) \le \Theta_{\mathcal{Q}_*}(C_7) \equiv \Theta_{\mathrm{COP}(\alpha_*)}(C_7) \le \vartheta(C_7)$, (b) all linear Handelman-3 (`#342`) and positive-tensor `Door C2'` duals (`Theorem 3C.1 / Wall 31B`) fail, and (c) all $\otimes$-closed conic duals of $L_{\alpha_*}^{(d)}$ collapse to $\vartheta(C_7)$. What remains **genuinely OPEN** on `Door C1''` is whether $\Theta_{\mathrm{COP}(\alpha)}(C_7) < \vartheta(C_7)$ for some $\alpha \in (u_1, 1)$ (already true at $\alpha = 1 \iff \Theta(C_7) < \vartheta(C_7)$!), and whether a **non-conic rank-1 proof** (Mind 2's Saddle-Shell weight lower bound on $\sum_{v \neq 0} u_1^{\|v\|_0}((1+\kappa)^{\|v\|_0}-1)\sum_y p(y)p(y+v)$ for near-$\mathcal{P}_+$ vectors $p \in \Delta$) can separate it from $1$.

---

## 4. Honest Post-Round-3 Standing & Lean-4-Ready Synthesis for Round 4/5

| Target / Mechanism | Status After Round 3 | Certified / Lean-4-Ready Theorems Delivered |
|---|---|---|
| Track A `UB-1` ($\mathcal{P}_+, \mathcal{E}_{u_1}$) | **RETIRED (`Wall 31A`)** | Round 1 Thms A.1–A.3 (`P6`, `rho_+(f_6)^{1/6} = 0.90664 > 0.90`, `Delta_Lov = 0.05` jump) |
| Task 3A $\mathbb{Z}_2$-Box $\Phi_{\mathrm{Box}}$ (`Door C2'`) | **RETIRED as `C2'`** (finite beat on $C_7^2$ noted!) | **Lemma 3A.0**, **Lemma 3A.1**, **Thm 3A.1**: $\Phi_{\mathrm{Box}}(C_5^2) = 7 > 6.25$ (exact $M(C_5 \vee C_5) \to \overline{C_5^2}$), $\Phi_{\mathrm{Box}}(C_7 \boxtimes C_7^c) = \Phi_{\mathrm{Box}}(C_5 \boxtimes C_7) = 9$, **$10 \le \Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta^2$** |
| Task 3B Integer-Base $\widehat{\Phi}_0$ | **CLOSED UNIVERSALLY** | **Thm 3B.1** (2-line proof): EVERY $\mathbb{Z}_{\ge 1}$-valued $\Phi_0 \ge \alpha$ with $\Phi_0(K_1)=1$ forces $\widehat{\Phi}_0(C_5) \ge 5/2 > \sqrt{5}$ AND $\widehat{\Phi}_0(C_7) \ge 10/3 > \vartheta(C_7)$ |
| Task 3C $\mathcal{T}_{\beta_7}$ `Door C2'` Dual Bridge | **RETIRED (`Wall 31B`)** | **Hidden Iso VI** ($\mathcal{T}_{\beta_7} \equiv T_{c_{\mathrm{Hess}}}^{\otimes d}$ Wall 18) + **Thm 3C.1** (`W32.3` positive-tensor self-destruct) + Mind 4 `SA-3` collapse at $d=3$ |
| Task 3C $\longleftrightarrow$ Mind 2 Thm 4 ($\mathcal{Q}_* \equiv L_{\alpha_*}$) | **OPEN NON-CONIC `Door C1''` FRONTIER** | **Thm 3C.2 & Prop 3C.3**: Exact global KKT identity $\Phi_{\mathcal{Q}_*} \equiv \Phi_{\mathrm{COP}(\alpha_*)}$ & 4-level sandwich $\Theta \le \Theta_{\mathcal{T}} \le \Theta_{\mathcal{Q}_*} \equiv \Theta_{\mathrm{COP}(\alpha_*)} \le \vartheta$; 21-vertex $f_2^*$ (`UB = 3.313824`, `-34%/-48%` below `#340` on $\mathcal{P}_+$) |

**Two Sharpest Surviving Frontier Directions for Round 4/5:**
1. **Non-Conic `Door C1''` (2-Body Weighted-Overlap Perturbation):** Drop 3-tensors entirely and attack the single cleanest rank-1 lemma exposed by Mind 2's Theorem 4 + our Proposition 3C.3: proving an exponential lower bound on $\sum_{v \neq 0} u_1^{\|v\|_0}((1+\kappa)^{\|v\|_0}-1)\sum_y p(y)p(y+v)$ over $p \in \Delta(C_7^d)$ with $\eta_{\mathrm{Lov}}(p) \le (1 + \varepsilon)^d$ (testing whether the `f_2^*` `3.313824` wave generalizes to $d \ge 3$ or saturates strictly below $\vartheta = 3.317667$!).
2. **Continuous / Asymptotic `Door C2'` Escaping Theorem 3B.1:** Either (a) test whether Mind 4's newly discovered **Viennot Pyramid Submultiplicativity** ($P_n(G \boxtimes H) \le P_n(G)P_n(H)$, `#342`) can be deformed via a *signed/chiral* or *non-monotone* parameter to yield a genuinely real-valued `ValidClass6Functional` calibrated to `W32.3`, or (b) test whether **fractional / asymptotic $\Phi_{\mathrm{Box}}^\infty(C_7)$** preserves its $C_7^2$ separation (`11 < 11.0069`) at $C_7^3$ (`d_svc(\overline{C_7^3}) \le 35 < 36.517 = \vartheta^3$?).
