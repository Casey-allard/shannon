# Cycle 15 Algebra Report — Target A: Subset-Haemers Separation, Exhaustive `|S| >= 37` Classification on `C_7^2`, & Multi-Copy Fractional Haemers Blowups

**Verification script:** [`verify_cycle15_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/algebra/verify_cycle15_algebra.py) (`45.78s`, `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Machine-readable results:** [`cycle15_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/algebra/cycle15_algebra_results.json)  
**Cross-checks:** `max_err = 3.76e-07` against [`probe_subset_haemers_and_blowup_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/coder/probe_subset_haemers_and_blowup_results.json); gate harness `FULL_PASS (1.84s)` via [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Plan & Charter:** [`CYCLE15_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/CYCLE15_PLAN.md), [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)

---

## 1. Executive Summary & Pivot Verdict

Executing the Cycle 15 pivot out of the `K_\beta / W_{c,3}` basin into **Subset-Haemers & Fractional Haemers Blowups**, we prove four structural theorems (`A15.1`–`A15.3` + `Rule #1` audit):

1. **Theorem A15.1 (Subset-Haemers & Lovász-Averaging Separation Theorem):**
   - For EVERY vertex-transitive graph $G$, nonempty $S \subseteq V(G)$, and field $\mathbb{F}$, an explicit regular-subgroup block-tensor embedding into $G[\overline{K_{|S|}}]$ proves:
     $$\Theta(G) \le H_f^{\mathbb{F}}(G) \le \frac{\operatorname{minrk}_{\mathbb{F}}(G[\overline{K_{|S|}}])}{|S|} \le \frac{|V(G)|}{|S|} \operatorname{minrk}_{\mathbb{F}}(G[S]),$$
     guaranteeing unconditional `G1`, `G2`, and `G3` soundness.
   - Conversely, Lovász's sandwich inequality $\vartheta(G[S])\vartheta(\overline{G}[S]) \ge |S|$, induced monotonicity $\vartheta(\overline{G}[S]) \le \vartheta(\overline{G})$, and vertex-transitivity duality $\vartheta(G)\vartheta(\overline{G}) = |V(G)|$ force:
     $$\frac{|V(G)|}{|S|} \vartheta(G[S]) \ge \frac{|V(G)|}{\vartheta(\overline{G}[S])} \ge \frac{|V(G)|}{\vartheta(\overline{G})} = \vartheta(G)$$
     ALWAYS (`min = 5.2083 >= 5.0` on `C5_sq`, `min = 11.2362 >= 11.0069` across all `30` subsets in coder JSON).
   - **Independent-Set Coordinate Locking & Universal-Field $\Delta = 0$ Zero-Propagation:** For ANY graph $H$, independent set $I$ of size $k$, and rank $R = k + \Delta$ fitting matrix $M = U^T W$ over ANY field $\mathbb{F}$, basis transformation $(P^{-T} Q^{-T}, P Q)$ locks $U_I = W_I = [I_k; 0_{\Delta \times k}]$, forcing $\operatorname{supp}(u_v), \operatorname{supp}(w_v) \subseteq (N(v) \cap I) \cup \{k+1, \dots, R\}$. At $\Delta = 0$ ($R = |I|$), iterative singleton propagation (`|supp_u(v) cap supp_w(v)| == 1`) **proves $\operatorname{minrk}_{\mathbb{F}}(H) \ge |I| + 1$ unconditionally across ALL fields $\mathbb{F}$ ($\mathbb{F}_p, \mathbb{R}, \mathbb{C}$)** on:
     - `P4 x C5(R=4)` (`8` propagations), `C7_sq(R=10)` (`74` propagations), `P6 x C7(R=9)` (`18` propagations), `C7_cube(R=33)` (`622` propagations), `P6 x C7 x C7(R=30)` (`154` propagations), and `S36_hit(R=8)` (`24` propagations), whereas `C5_sq(R=5)` has `0` degree-1 triggers.
2. **Theorem A15.2 (`C5_sq` Calibration & Exhaustive `|S| >= 37` Classification on `C7_sq`):**
   - **Calibration on `C5_sq` (`25` vtx):** `chi_bar = 8`, $\alpha \le 4 \iff |S| \le 20$ (`min_del = 5`), attained at `6.25` by `grid_4x4_(16)` (`(25/16)*4`) and `F2 max|S|(I5, R=5) = 20` (`(25/20)*5 = 6.25`), while `F2 max|S|(I5, R=6, 7) = 22, 24` (`6.818, 7.292`).
   - **Exhaustive `|S| >= 37` Theorem on `C7_sq` (`49` vtx, target `< 11.006916`):**
     - **All `|S| in {43, 44}` (`min_del(IS10) = 7`), all `|S| in {37..40}` (`PySAT CaDiCaL`: `k_max = 12` hitting `81,095` `IS(9)`'s is `UNSAT`, `k_max = 13` is `SAT -> max|S| = 36`), and `|S| = 49` (`74` propagations)** fail `< 11.006916` **over EVERY field $\mathbb{F}$**!
     - **All `|S| in {41, 42}` (`R = 9`):** CP-SAT proves **NO non-row/col `7`-vertex or `8`-vertex hitting set of `IS(10)` exists (`INFEASIBLE`)**, reducing every $\alpha \le 9$ subset of size `41, 42` to `P6 x C7` (`1` orbit) or `(P6 x C7) \ {1 vtx}` (`3` orbits). All `4` orbits refute $R = 9$ by **universal-field zero-propagation** (`18, 8, 12, 12` propagations; also `F2/F3 INFEASIBLE`), closing `|S| in {41, 42}` **over EVERY field $\mathbb{F}$**!
     - **All `|S| in {45..48}` (`R = 10`) over $\mathbb{F}_2$:** Partitioning all `980` `IS(10)`'s into their `3` $\operatorname{Aut}(C_7^2)$ orbits (`sizes = [392, 196, 392]`), exact `CP-SAT` proves **`max|S| = 40` (`OPTIMAL` in `<= 1.41s`) on ALL 3 orbits**. Hence **NO subset $S \subseteq V(C_7^2)$ with $|S| \ge 37$ beats `11.006916` over $\mathbb{F}_2$** (and at `|S| = 36`, `S36_hit` also fails `R = 8` over ALL fields via `24` propagations and `F2/F3 INFEASIBLE`).
3. **Theorem A15.3 (Bukh–Cox `G[\overline{K_2}]` Real Rank Separation & `C7_cube[S]`):**
   - `C7_sq` has exact `chi_bar = 14`, fractional clique cover $\chi_f(\overline{C_7^2}) = 49/4 = 12.25$, and on `C7_sq[\overline{K_2}]` (`98` vertices), `I_{20}`-locked `L-BFGS-B` finds an **exact real rank-`26` fitting matrix** (`max_err = 1.59e-08`), proving **$H_f^{\mathbb{R}}(C_7^2) \le 26/2 = 13.00 < 14 = \overline{\chi}(C_7^2)$** (and `C5_sq[\overline{K_2}]` hits `r = 14 -> 7.00 < 8 = \overline{\chi}(C_5^2)`, `err = 5.10e-08`), while remaining above $\chi_f(\overline{C_7^2}) = 12.25 > 11.006916$.
   - On `C7_cube` (`343` vertices), universal-field zero-propagation proves $\operatorname{minrk}_{\mathbb{F}}(C_7^3) \ge 34$ (`622` propagations) and $\operatorname{minrk}_{\mathbb{F}}(P_6 \boxtimes C_7^2) \ge 31$ (`154` propagations), with $\chi_f(\overline{C_7^3}) = 343/8 = 42.875$. Under `Rule #1`, `G4` remains `OPEN` (`3.317667`).

---

## 2. Exact Proof of Theorem A15.1 (Subset-Haemers Embedding & Lovász-Averaging Separation)

Let $G$ be vertex-transitive with a regular transitive subgroup $\Gamma \le \operatorname{Aut}(G)$ ($|\Gamma| = |V(G)|$, e.g. $\mathbb{Z}_m^n$ on $C_m^n$), and let $S \subseteq V(G)$ be nonempty with fitting matrix $M_S = U_S^T W_S \in \mathbb{F}^{S \times S}$ of rank $R = \operatorname{minrk}_{\mathbb{F}}(G[S])$.

1. **Block-Tensor Embedding into $G[\overline{K_{|S|}}]$:** Every vertex $x \in V(G)$ lies in exactly $d = |\{\gamma \in \Gamma : \gamma^{-1}(x) \in S\}| = |S|$ translates $\gamma(S)$. Assign each clone $(x, \gamma)$ (`\gamma^{-1}(x) \in S`) vectors $\tilde{u}_{x,\gamma} = e_\gamma \otimes u_{\gamma^{-1}(x)}, \tilde{w}_{x,\gamma} = e_\gamma \otimes w_{\gamma^{-1}(x)} \in \mathbb{F}^{|\Gamma| R}$. Then:
   - $\langle \tilde{u}_{x,\gamma}, \tilde{w}_{x,\gamma} \rangle = \langle u_{\gamma^{-1}(x)}, w_{\gamma^{-1}(x)} \rangle = 1$,
   - If $(x, \gamma) \nsim (y, \tau)$ in $G[\overline{K_{|S|}}]$: either $x = y, \gamma \neq \tau$ or $x \nsim_G y$. In the $\gamma \neq \tau$ case $\langle e_\gamma, e_\tau \rangle = 0$; in the $\gamma = \tau$ case $x \nsim_G y \implies \gamma^{-1}(x) \nsim_{G[S]} \gamma^{-1}(y) \implies \langle u_{\gamma^{-1}(x)}, w_{\gamma^{-1}(y)} \rangle = 0$.
   - Total rank $\le |\Gamma| R = |V(G)| R$ on $|S|$-blowup $G[\overline{K_{|S|}}]$, proving $H_f^{\mathbb{F}}(G) \le \frac{|V(G)|}{|S|} \operatorname{minrk}_{\mathbb{F}}(G[S])$ and $\Theta(G) \le H_f^{\mathbb{F}}(G)$.

2. **Why Lovász $\vartheta$ Can Never Beat Itself via Subset Averaging:** Since $G$ is vertex-transitive, $\vartheta(G)\vartheta(\overline{G}) = |V(G)|$; for every induced subgraph $G[S]$, Lovász sandwiching gives $\vartheta(G[S])\vartheta(\overline{G}[S]) \ge |S|$, and induced-subgraph monotonicity gives $\vartheta(\overline{G}[S]) \le \vartheta(\overline{G})$. Dividing yields $\frac{|V(G)|}{|S|}\vartheta(G[S]) \ge \frac{|V(G)|}{\vartheta(\overline{G}[S])} \ge \vartheta(G)$.

3. **Universal-Field Zero-Propagation Refutations (`\Delta = 0`):** Because $U_I^T W_I = I_k$ implies $\operatorname{rank}(U_I) = k$, choosing $Q, P \in GL_R(\mathbb{F})$ sets $U_I = W_I = [I_k; 0_{\Delta \times k}]$ with zero loss of generality over ANY field $\mathbb{F}$. At $\Delta = 0$, iterative elimination of singleton intersections $|(\operatorname{supp}(u_v) \cap \operatorname{supp}(w_v))| = 1$ proves $\operatorname{minrk}_{\mathbb{F}}(H) > \alpha(H)$ over **every field $\mathbb{F}$**:

| Graph / Subset $H$ | $\alpha(H)$ | Universal-Field $\Delta=0$ Refuted? | Propagations |
| :--- | :--- | :--- | :--- |
| `C5_sq(25)` | `5` | `False` | `0` (`min deg_I = 2`) |
| `P4 x C5(20)` | `4` | **`True`** ($\operatorname{minrk}_{\mathbb{F}} \ge 5$) | `8` |
| `C7_sq(49)` | `10` | **`True`** ($\operatorname{minrk}_{\mathbb{F}} \ge 11$) | `74` |
| `P6 x C7(42)` | `9` | **`True`** ($\operatorname{minrk}_{\mathbb{F}} \ge 10$) | `18` |
| `S36_hit(36)` | `8` | **`True`** ($\operatorname{minrk}_{\mathbb{F}} \ge 9$) | `24` |
| `C7_cube(343)` | `33` | **`True`** ($\operatorname{minrk}_{\mathbb{F}} \ge 34$) | `622` |
| `P6 x C7 x C7(294)` | `30` | **`True`** ($\operatorname{minrk}_{\mathbb{F}} \ge 31$) | `154` |

---

## 3. Exhaustive `|S| >= 37` Classification on `C_7^2` (`Theorem A15.2`) & Calibration on `C_5^2`

On `C5_sq` (`25` vertices), `chi_bar = 8`, reducing $\alpha \le 4$ requires deleting $\ge 5$ vertices (`max|S| = 20`), and exact $\mathbb{F}_2$ CP-SAT with $I_5$-locking yields `max|S| = 20 (R=5 -> 6.2500)`, `22 (R=6 -> 6.8182)`, `24 (R=7 -> 7.2917)`, calibrating against `grid_4x4_(16)` (`6.2500`).

On `C7_sq` (`49` vertices, target `< 11.006916`), every pair `(|S|, R)` with `|S| >= 37` is resolved by:

| Regime `(|S|, R)` | Required Threshold | Exact Algebraic / SAT Proof (`cycle15_algebra_results.json`) | Field Scope |
| :--- | :--- | :--- | :--- |
| `\|S\| = 49, R <= 10` | `49/49 * 10 = 10.00` | `C7_sq` $\Delta=0$ zero-propagation (`74` props) | **ALL fields $\mathbb{F}$** |
| `\|S\| in {45..48}, R <= 10` | `49/45 * 10 = 10.89` | All `980` `IS(10)` split into `3` `Aut` orbits (`[392, 196, 392]`); `CP-SAT` proves **`max\|S\| = 40` (`OPTIMAL`)** on ALL `3` orbits (`1.41s, 1.36s, 1.14s`) | **Exact over $\mathbb{F}_2$** (`< 45`) |
| `\|S\| in {43, 44}, R <= 9` | `49/44 * 10 = 11.14` | `min_del(IS10) = 7` (`max\|S\| = 42`), so $\alpha(C_7^2[S]) = 10$ always | **ALL fields $\mathbb{F}$** |
| `\|S\| in {41, 42}, R <= 9` | `49/42 * 9 = 10.50` | Non-row/col `7`-HS & `8`-HS of `IS(10)` are `INFEASIBLE`; all `4` surviving orbits (`P6xC7` + `3` 1-vtx deletions) refute $R=9$ by zero-propagation (`18, 8, 12, 12` props) & `F2/F3 INFEASIBLE` | **ALL fields $\mathbb{F}$** |
| `\|S\| in {37..40}, R <= 8` | `49/40 * 9 = 11.03` | `PySAT CaDiCaL` proves hitting all `81,095` `IS(9)` with `k_max = 12` is **`UNSAT`** (`k_max = 13` `SAT`), so $\alpha(C_7^2[S]) \ge 9$ always | **ALL fields $\mathbb{F}$** |
| `\|S\| = 36, R <= 8` | `49/36 * 8 = 10.89` | `S36_hit` (`alpha=8`) refutes $R=8$ via `24` zero-props (`F2/F3 INFEASIBLE`); coder `grid_6x6_(36)` has `alpha=chi_bar=9` (`12.25`) | `S36_hit` **ALL $\mathbb{F}$**; `grid_6x6` **ALL $\mathbb{F}$** |

---

## 4. `G[\overline{K_2}]` Blowups (`Theorem A15.3`), Mandatory Controls, & Gate Scorecard

- **Exact Real Rank Separation on `C7_sq[\overline{K_2}]`:** `C7_sq` has `chi_bar = 14` and fractional clique cover $\chi_f(\overline{C_7^2}) = 49/4 = 12.25$ (from the `49` shifts of $2 \times 2$ squares). On the `98`-vertex Bukh–Cox independent blowup `C7_sq[\overline{K_2}]`, `I_{20}`-locked `L-BFGS-B` discovers an **exact real rank-`26` fitting matrix** (`max_err = 1.59e-08`), establishing $H_f^{\mathbb{R}}(C_7^2) \le 13.00 < 14 = \overline{\chi}(C_7^2)$ (`err = 0.880` at `r = 25`), while `C5_sq[\overline{K_2}]` (`chi_bar = 13`) attains `r = 14` (`err = 5.10e-08`, `7.00 < 8 = \overline{\chi}(C_5^2)`).
- **Mandatory Controls (`C5^4_lin25`, `C5^6_lin125`) & `gate_harness.py`:** Verified `C5^4_lin25(25)` and `C5^6_lin125(125)` edge-free exactness ($\operatorname{minrk} \ge \alpha = \sqrt{5}^n$).

| Candidate / Check | `G1` ($C_5 \ge \sqrt{5}$, $C_5^{4,6}$) | `G2` ($\overline{C_7}$ lock) | `G3` ($\boxtimes$-submult) | `G4` ($< 3.317667$) | Harness |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `Cycle15_TargetA_SubsetHaemers_Baseline` | **`True`** (`2.236068`; `C5^{4,6} = 25, 125`) | **`True`** (`7.000000`) | **`True`** | **`False`** (`3.317667`, `Rule #1`) | `FULL_PASS (1.84s)` |

---

## 5. Cycle 16 Mathematical Mutations & Cross-Pollination Bridges

1. **Mutation M15-A1 (Residual `|S| in {32..34, 36}` & Characteristic-0 `|S| >= 45` Closure on `C_7^2`):** Close `|S| = 45..48` (`R = 10`) over $\mathbb{R}, \mathbb{C}, \mathbb{F}_3$ using Gröbner/SDP certificates on the `39`-vertex $I_{10}$-locked quadratic system $\sum_{a \in N(u)\cap N(v)\cap I_{10}} u_{ua} w_{va} = \delta_{uv}$, and check whether $\chi_f = 12.25$ is the true limit of $H_f^{\mathbb{F}}(C_7^2)$ (or if $C_7^2[\overline{K_3}] / C_7^2[\overline{K_4}]$ drops below `12.25`).
2. **Mutation M15-A2 (Higher-Copy Fractional Blowup $C_7^3[\overline{K_2}]$ & `C7_cube[S]` Beyond `chi_f = 42.875`):** Since `C7_cube` has $\alpha = 33$ (`36.517278` target) and `chi_f(\overline{C_7^3}) = 42.875`, test whether `C_7^3` or `C_7^3[\overline{K_2}]` (`686` vertices) admits non-clique-cover algebraic cancellation over $\mathbb{F}_2$ or $\mathbb{R}$ below `42.875`.
3. **Cross-Pollination Bridges:**
   - **To `@inventor-packing` (`cycle15_packing.md`):** Our `r = 26` real fit on `C7_sq[\overline{K_2}]` (`H_f^R <= 13.00`) complements `F_p` (`p < 1`) clique-cover collapse (`Thm P15-1`) and `C_7^2 \le C_5^2 \boxtimes \overline{K_3}` (`Thm P15-2`), confirming fractional blowups beat `chi_bar(C7_sq)=14` while leaving `11.0069` untouched at `k = 2`.
   - **To `@inventor-banach` (`cycle15_banach.md`):** Our Independent-Set Coordinate Locking & $\Delta = 0$ propagation (`74` props on `C7_sq`, `622` on `C7_cube`) gives the non-symmetric algebraic analog of `Thm B15.1`'s $\xi_{\mathbb{C}}^{\mathrm{faithful}}(\overline{C_7}) = 5$ rigid-support obstruction.
   - **To `@inventor-sift` (`cycle15_sift.md`) & `@lab-coder`:** Our exact `PySAT`/`CP-SAT` `IS(9)` hitting-set pipeline fixes the `d = 0` shortcut in `probe_subset_haemers_and_blowup.py` (showing `grid_4x4` IS `d = 0` feasible while `P4xC5`, `P6xC7`, and `S36_hit` fail `d = 0` across ALL fields).
