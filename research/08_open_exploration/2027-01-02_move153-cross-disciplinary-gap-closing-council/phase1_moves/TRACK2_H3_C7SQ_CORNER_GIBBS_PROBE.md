# Move 153 Phase 1 — Track 2 (`H3` $C_7^{\boxtimes 2}$ Corner Closure & Exact Interval Gibbs-Dual Probe)

> **Chair:** `additive-harmonic` (Chair 2) · **Base commit:** `94fbbf814` (post-Move 152) · **Corridor (UNCHANGED):**
> $3.25885888404125\text{ [Ocean]} < \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (Lean 4: `3.258840066218353`).
> *(Track `2B` Hauptman–Karle quartets was killed as a separate primitive by Opus 5.5 `Lemma 2B.1`; zero compute was spent on `2B`.)*
>
> **DECISION VERDICT: BOTH TARGETED `H3` $C_7^{\boxtimes 2}$ WINDOWS ARE UNCONDITIONALLY CLOSED BY PROOF — RECOMMEND PERMANENTLY RETIRING $m = 2$ `Class U` 4-TENSORS ON $C_7^{\boxtimes 2}$!**
> 1. **Theorem 2.1 — Complete Analytical Closure of the Move 152 Open Corner $\theta_0 \in (0.813831, 1]$ (`proved`, 10-line pure algebra):** For **every** clique-fitting 4-tensor $T \in (\mathbb{C}^{49})^{\otimes 4}$ on $C_7^{\boxtimes 2}$ (arbitrary rank $\ge 13$, arbitrary unstable modes `1–3`, arbitrary filtrations) and **every** $\theta \in \Delta_3$ ordered $\theta_0 \ge \theta_1 \ge \theta_2 \ge \theta_3 \ge 0$,
>    $$F^\theta(T) \;\ge\; 3 \cdot \min\!\big(2 + 2^{\theta_0 + \theta_3},\; 6^{\theta_0 + \theta_3}\big).$$
>    This exceeds $\vartheta(C_7)^2 = 11.00691570$ for **all** $\theta \in \Delta_3$ with $\theta_0 + \theta_3 \ge \mathbf{0.7389596644}$ — hence for **all** symmetric-tail $\theta = (\theta_0, t, t, t)$ with $\theta_0 \ge \mathbf{0.6084394966}$ (at $\theta_0 = 0.82$: `>= 11.521126`; at `5/6`: `>= 11.555248`; at `0.85`: `>= 11.598198`; at `0.88`: `>= 11.676346`) and **even at $\theta_3 = 0$** across the entire Haemers-lift corner $\theta_0 > 0.813831$ (`>= 11.273620`). Embedding $\alpha(C_7^{\boxtimes(n-1)}) \cdot C_7 \subseteq_{\mathrm{ind}} C_7^{\boxtimes n}$ extends closure of the symmetric-tail corner $\theta_0 > 0.813831$ unconditionally through **$n = 1, 2, 3, 4, 5, 6$**.
> 2. **Theorem 2.2 — Unconditional Closure at $\theta_{\mathrm{unif}} = (1/4,1/4,1/4,1/4)$ (`computer-assisted (exact)`, 316-clause MUS + triple-solver UNSAT):** For **every** clique-fitting 4-tensor $T$ on $C_7^{\boxtimes 2}$ (including **all** distinct-flag, $\ge 3$-step, non-symmetric, complex, and Move 111 `28-BLUE-edge` Windmill tensors) and **every** $\theta \in \Delta_3$ with $\theta_2 + \theta_3 > \log_2((\vartheta_7^2 - 4)/5) = \mathbf{0.48685144}$ (including $\theta_{\mathrm{unif}}$ and all symmetric-tail $\theta_0 < 0.26972284$),
>    $$F^\theta(T) \;\ge\; 4 + 5 \cdot 2^{\theta_2 + \theta_3} \;>\; \vartheta(C_7)^2 \qquad \big(F^{\theta_{\mathrm{unif}}}(T) \ge 4 + 5\sqrt{2} = \mathbf{11.07106781}\big).$$
>    Certified by a compact **316-clause Minimal Unsatisfiable Subset (MUS)** with explicit vertex-level induced direct-sum witnesses ([`t2_unif_mus_certificate.json`](../data/t2_unif_mus_certificate.json), `100%` zero-trust verified) confirmed `UNSAT` independently by **CaDiCaL 1.9.5**, **Glucose4**, and **OR-Tools CP-SAT**.
> 3. **Exact `mpmath.iv` 50-Digit Interval Gibbs-Dual Probe & Mandatory Bug-Flag Suite (`computer-assisted (exact)`):** Built a zero-float-support `Fraction` + 50-digit `mpmath.iv` finite-max Gibbs-dual certifier obeying every clause of Opus 5.5 `Lemma 2A.2`. Passed all 3 mandatory controls ($C_5 = 3.0 \ge \sqrt{5}$, $C_5^{\boxtimes 2} = 9.0 \ge 5.0$, exact $\bar\chi(\overline{C_7^{\boxtimes 2}}) = 5$ complement product $\ge 70.0 \ge 49.0$, live-window guard $\ge 10.620161$) across 9 exact $C_7^{\boxtimes 2}$ families (covering Stratum A, Stratum B, and the sole remaining intermediate band $\theta_0 \in [0.269723, 0.608439)$); best certified upper bound is the exact minimum clique cover $\bar\chi(C_7^{\boxtimes 2}) = \mathbf{14.000000}$ (`7 K_4 + 7 K_3`).

---

## 1. Theorem 2.1 — Exact Pure-Algebraic Closure of the Asymmetric Corner on $C_7^{\boxtimes 2}$ (`proved`)

### Statement (`Theorem 2.1`)
Let $T \in (\mathbb{C}^{49})^{\otimes 4}$ be **any** clique-fitting 4-tensor on $C_7^{\boxtimes 2}$ ($T_{v,v,v,v} \neq 0\ \forall v \in [49]$; $T_{x_0,x_1,x_2,x_3} = 0$ on non-cliques), and let $\theta = (\theta_0, \theta_1, \theta_2, \theta_3) \in \Delta_3$ be ordered $\theta_0 \ge \theta_1 \ge \theta_2 \ge \theta_3 \ge 0$. Set $s := \theta_0 + \theta_3$. Then:
$$F^\theta(T) \;\ge\; 3 \cdot \min\!\big(2 + 2^s,\; 6^s\big).$$
In particular, $\Phi_\theta(C_7^{\boxtimes 2}) > \vartheta(C_7)^2 = 11.0069156990$ unconditionally whenever
$$s \;=\; \theta_0 + \theta_3 \;\ge\; \log_2\!\left(\frac{\vartheta(C_7)^2}{3} - 2\right) \;=\; \mathbf{0.7389596644\ldots}$$
(for symmetric-tail $\theta = (\theta_0, t, t, t)$ where $s = \frac{1+2\theta_0}{3}$: whenever **$\theta_0 \ge \mathbf{0.6084394966\ldots}$**; and for arbitrary $\theta \in \Delta_3$ even at $\theta_3 = 0$: whenever **$\max_m \theta_m \ge \mathbf{0.7389596644\ldots}$**).

### Complete Proof (10 lines, zero gaps)
1. **Induced $C_7 \sqcup C_7 \sqcup C_7 \subseteq C_7^{\boxtimes 2}$:** Take the three horizontal rows $R_0 = \mathbb{Z}_7 \times \{0\}$, $R_2 = \mathbb{Z}_7 \times \{2\}$, $R_4 = \mathbb{Z}_7 \times \{4\}$. Each $R_y$ induces $C_7$, and pairwise $y$-differences mod $7$ lie in $\{2, 3, 4, 5\}$ (disjoint from $\{-1, 0, 1\}$), so no edge joins distinct rows. Because $T$ vanishes on non-cliques, restricting $T$ to $R_0 \cup R_2 \cup R_4$ yields the exact direct sum $T|_{R_0} \oplus T|_{R_2} \oplus T|_{R_4}$. By restriction monotonicity and direct-sum additivity of $F^\theta \in \Delta(\mathcal{T}_4)$ (valid for every $\theta \in \Delta_3$),
   $$F^\theta(T) \;\ge\; F^\theta(T|_{R_0}) + F^\theta(T|_{R_2}) + F^\theta(T|_{R_4}).$$
2. **Pure-state whitening + subadditivity inequality:** For any nonzero 4-tensor $S$ with mode-0 flattening rank $R_0(S) = r$, choose $g_0 \in \mathrm{GL}_{n_0}(\mathbb{C})$ whitening the $r$ nonzero singular values of $S_{(0)}$ so that the normalized state $Y := (g_0 \otimes I \otimes I \otimes I) \cdot S / \|\cdot\|_2$ has $\rho_0(Y) = \frac{1}{r} I_r \oplus 0$, hence $S_2(\rho_0(Y)) = \log_2 r$. Because $Y$ is a pure 4-partite state, Schmidt equality and von Neumann subadditivity give
   $$S_2(\rho_1(Y)) + S_2(\rho_2(Y)) + S_2(\rho_3(Y)) \;\ge\; S_2(\rho_{123}(Y)) \;=\; S_2(\rho_0(Y)) \;=\; \log_2 r.$$
   Since $\theta_1, \theta_2 \ge \theta_3 \ge 0$ and $S_2(\rho_m(Y)) \ge 0$, we obtain
   $$F^\theta(S) \;\ge\; 2^{\theta_0 S_2(\rho_0(Y)) + \theta_3(S_2(\rho_1(Y))+S_2(\rho_2(Y))+S_2(\rho_3(Y)))} \;\ge\; r^{\theta_0 + \theta_3} \;=\; R_0(S)^s. \tag{$\dagger$}$$
3. **Single-$C_7$ Dichotomy:** Let $S \in (\mathbb{C}^7)^{\otimes 4}$ be any clique-fitting 4-tensor on $C_7$. For each edge $e = \{i, i+1\} \in E(C_7)$, let $\widetilde{S}_e := S|_{\{i,i+1\}^4} \in (\mathbb{C}^2)^{\otimes 4}$ and $r_0(\widetilde{S}_e) := \operatorname{rank}((\widetilde{S}_e)_{(0)}) \in \{1, 2\}$.
   - **Case 1 ($\exists e \in E(C_7)$ with $r_0(\widetilde{S}_e) = 2$):** Restrict $S$ to $\{i, i+1, i+3, i+5\} \cong K_2 \sqcup \overline{K_2}$. Direct-sum additivity and ($\dagger$) applied to $\widetilde{S}_e$ ($R_0 = 2$) yield
     $$F^\theta(S) \;\ge\; 2 + F^\theta(\widetilde{S}_e) \;\ge\; 2 + 2^s.$$
   - **Case 2 ($r_0(\widetilde{S}_e) = 1$ for every $e \in E(C_7)$):** Let $A_{x,y} := S_{x,y,y,y}$ ($x, y \in \mathbb{Z}_7$) be the $7 \times 7$ diagonal-slice submatrix of $S_{(0)}$, so $R_0(S) \ge \operatorname{rank}(A)$. Since $S$ is clique-fitting, $A_{i,i} \neq 0$ for all $i$ and $A_{x,y} = 0$ for $|x-y|_7 \ge 2$. For each $i \in \mathbb{Z}_7$, the $2 \times 2$ principal minor $A|_{\{i,i+1\}^2}$ sits inside the rank-1 matrix $(\widetilde{S}_{\{i,i+1\}})_{(0)}$, forcing $A_{i,i+1} A_{i+1,i} = A_{i,i} A_{i+1,i+1}$. Now restrict $A$ to the 6-vertex induced path $\{0,1,2,3,4,5\}$ ($0 \not\sim 5$ in $C_7$, so $A^{(6)}$ is strictly tridiagonal). Left-scaling by $\operatorname{diag}(A_{0,0}^{-1}, \dots, A_{5,5}^{-1})$ gives a tridiagonal matrix $B$ with $B_{i,i} = 1$ and $B_{i,i+1} B_{i+1,i} = 1$ ($0 \le i \le 4$). Its leading principal determinants obey $d_k = d_{k-1} - d_{k-2}$ ($d_0 = d_1 = 1$), yielding
     $$d_2 = 0,\quad d_3 = -1,\quad d_4 = -1,\quad d_5 = 0,\quad d_6 = +1 \;\Longrightarrow\; \det(A^{(6)}) = \prod_{i=0}^5 A_{i,i} \neq 0.$$
     Hence $R_0(S) \ge \operatorname{rank}(A) \ge 6$ (sharp over $\mathbb{C}$ when holonomy $\prod_{i=0}^6 (A_{i,i+1}/A_{i,i}) = \omega_3$), and ($\dagger$) yields $F^\theta(S) \ge 6^s$.
4. Combining both cases on each of the three rows $R_0, R_2, R_4$ yields $F^\theta(T) \ge 3\min(2+2^s, 6^s)$. Solving $3(2+2^s) = \vartheta(C_7)^2$ gives $s_{\mathrm{crit}} = 0.7389596644$ (where $3 \cdot 6^{s_{\mathrm{crit}}} = 11.274775 > \vartheta(C_7)^2$). $\blacksquare$

### Exact Target-Corner Evaluations & Finite-Power Corollary ($n = 1..6$)
Independently verified in [`t2_theorem21_and_windmill_milp.py`](../scripts/t2_theorem21_and_windmill_milp.py) $\to$ [`t2_theorem21_and_windmill.json`](../data/t2_theorem21_and_windmill.json) (including exact `Fraction` checks $d_6 = +1$, $C_5$ $d_4 = -1$, sharp $\omega_3$ rank `6` over $\mathbb{C}$, and sharp calibration at $\theta_0 = 1$: $\min(4,6)=4=\operatorname{minrk}_{\mathbb{C}}(C_7)$, $C_5$: $\min(3,4)=3=\operatorname{minrk}_{\mathbb{C}}(C_5)$):

| $\theta_0$ (Move 152–153 Corner Targets) | $s_{\mathrm{sym}} = \frac{1+2\theta_0}{3}$ | Proved LB (Sym Tail) | Margin vs. $\vartheta_7^2 = 11.006916$ | Proved LB (Zero Tail $\theta_3 = 0$) | Margin (All $\Delta_3$) |
|---:|---:|---:|---:|---:|---:|
| `0.813831` ($G_{27}$ Haemers edge) | `0.875887` | **`11.505409`** | `+0.498494` | **`11.273620`** | `+0.266704` |
| **`0.82`** (Audit A §4.7) | `0.880000` | **`11.521126`** | `+0.514210` | **`11.296218`** | `+0.289302` |
| `5/6 = 0.833333` | `0.888889` | **`11.555248`** | `+0.548333` | **`11.345392`** | `+0.338477` |
| **`0.85`** (Audit A §4.7) | `0.900000` | **`11.598198`** | `+0.591282` | **`11.407503`** | `+0.400587` |
| **`0.88`** (Audit A §4.7) | `0.920000` | **`11.676346`** | `+0.669430` | **`11.521126`** | `+0.514210` |
| `0.902` (Move 152 ceiling) | `0.934667` | **`11.734347`** | `+0.727431` | **`11.605964`** | `+0.599048` |

- **Corollary 2.1b (Finite Powers $n = 1..6$, `proved`):** Since $I \times C_7 \subseteq_{\mathrm{ind}} C_7^{\boxtimes n}$ for any independent set $I \subseteq C_7^{\boxtimes(n-1)}$, every symmetric-tail $\theta_0 > 0.813831$ obeys $F^\theta(T_n) \ge \alpha(C_7^{\boxtimes(n-1)}) \cdot 3.835136$. Using certified $\alpha(C_7^{\boxtimes(n-1)}) \ge (1, 3, 10, 33, 108, 367)$ for $n = 1..6$ gives `3.835 > 3.318`, `11.505 > 11.007`, `38.351 > 36.517`, `126.560 > 121.152`, `414.195 > 401.943`, and `1407.495 > 1333.512 = \vartheta(C_7)^6` (closing the entire symmetric-tail Haemers-lift corner unconditionally through $n = 6$; at $n = 7$, known $\alpha(C_7^{\boxtimes 6}) \ge 1120$ gives `4295.35 < 4424.15`, so $n \ge 7$ remains formally open).

---

## 2. Theorem 2.2 — Unconditional Closure of $C_7^{\boxtimes 2}$ at $\theta_{\mathrm{unif}}$ via 316-Clause Verified MUS (`computer-assisted (exact)`)

### Statement (`Theorem 2.2`)
For **every** clique-fitting 4-tensor $T \in (\mathbb{C}^{49})^{\otimes 4}$ on $C_7^{\boxtimes 2}$ (including **all** distinct-flag, $\ge 3$-step, non-symmetric, complex, and Move 111 `28-BLUE-edge` Windmill tensors) and **every** $\theta \in \Delta_3$ ordered $\theta_0 \ge \theta_1 \ge \theta_2 \ge \theta_3 \ge 0$ with
$$u \;:=\; \theta_2 + \theta_3 \;>\; \log_2\!\left(\frac{\vartheta(C_7)^2 - 4}{5}\right) \;=\; \mathbf{0.48685144\ldots}$$
(in particular $\theta_{\mathrm{unif}} = (1/4, 1/4, 1/4, 1/4)$ where $u = 0.50$, and every symmetric-tail $\theta$ with $\theta_0 < 0.26972284$), we have
$$F^\theta(T) \;\ge\; 4 + 5 \cdot 2^{\theta_2 + \theta_3} \;>\; \vartheta(C_7)^2 \qquad \Big(F^{\theta_{\mathrm{unif}}}(T) \;\ge\; 4 + 5\sqrt{2} \;=\; \mathbf{11.07106781}\Big).$$

### Proof Structure & Exact Verification Chain
Color each of the 196 edges $e \in E(C_7^{\boxtimes 2})$ by a Boolean variable $x_e \in \{0, 1\}$:
- **$x_e = 0$ (RED):** the edge block $\widetilde{T}_e$ has flattening rank $1$ in **all four** modes ($r_0 = r_1 = r_2 = r_3 = 1$).
- **$x_e = 1$ (BLUE):** $\widetilde{T}_e$ has $r_m(\widetilde{T}_e) = 2$ for at least one mode $m \in \{0,1,2,3\}$.

Three proved elementary building blocks (valid for all $\theta \in \Delta_3$):
1. **BLUE-edge EPR Floor (`proved`, Move 111 §1.2):** If $r_m(\widetilde{T}_e) = 2$, contracting two modes away from $m$ yields a rank-2 matrix in modes $(m, j)$ ($j \neq m$), forcing $F^\theta(\widetilde{T}_e) \ge \min_{i \neq j} 2^{\theta_i + \theta_j} = 2^{\theta_2 + \theta_3} = 2^u$ (at $\theta_{\mathrm{unif}}$: $\sqrt{2}$).
2. **RED-RED Induced $P_3$ Collapse (`proved`, 3 lines):** On any induced $P_3 = \{a, b, c\}$ ($a \sim b \sim c$, $a \not\sim c$) with both edges RED, diagonal rescaling normalizes $T|_{P_3} \simeq_{\mathrm{GL}_3^4} (e_a+e_b)^{\otimes 4} + (e_b+e_c)^{\otimes 4} - e_b^{\otimes 4}$. The unimodular basis change $w_0 = e_a+e_b$, $w_1 = e_b+e_c$, $w_2 = e_b$ maps $T|_{P_3} = w_0^{\otimes 4} + w_1^{\otimes 4} - w_2^{\otimes 4} \simeq_{\mathrm{GL}_3^4} \langle 3 \rangle_4$, proving **$F^\theta(T|_{P_3}) = 3.000000$ identically for all $\theta \in \Delta_3$**.
3. **Induced $C_7$ Floor (`proved`, Move 111 `Prop 1` + `Thm 1A`):** Any induced $C_7$ either contains a BLUE edge ($\implies F^\theta \ge 2 + 2^u$) or has all 7 edges RED ($\implies \mathrm{SL}_7^4$-semistable, $F^\theta = 7.0 \ge 2 + 2^u$).

Assuming for contradiction that $F^\theta(T) < 4 + 5 \cdot 2^u$, the coloring $x \in \{0, 1\}^{196}$ must avoid **every** induced direct-sum subgraph whose proved lower bound is $\ge 4 + 5 \cdot 2^u$:
- First, an exact `HiGHS` MILP (`mip_rel_gap = 0.0`, [`t2_c7sq_structure_and_cliques.py`](../scripts/t2_c7sq_structure_and_cliques.py) $\to$ [`t2_c7sq_structure.json`](../data/t2_c7sq_structure.json)) discovered that $C_7^{\boxtimes 2}$ contains induced $(K_2)^{\sqcup 5} \sqcup \overline{K_4}$ (`4 + 5\sqrt{2} = 11.071068`), $(K_2)^{\sqcup 6} \sqcup \overline{K_3}$ (`3 + 6\sqrt{2} = 11.485281`), and an 8-edge induced matching $(K_2)^{\sqcup 8}$ (`8\sqrt{2} = 11.313708`) — closing the `7 K_4 + 7 K_3` (`133`-BLUE, `0`-RED-$P_3$) survivor from Move 111!
- Dynamic cutting-plane SAT separation on `wick` ([`t2_unif_unsat_proof_wick.py`](../scripts/t2_unif_unsat_proof_wick.py), `0.7s`) proved the 196-variable CNF **`UNSAT`** in 2 rounds (adding just 2 $D_7 \wr S_2$ orbits of `K_2^6 + Kbar_3` and `K_2^5 + Kbar_4`).
- Exact deletion-based MUS extraction ([`t2_mus_certify_and_tighten_wick.py`](../scripts/t2_mus_certify_and_tighten_wick.py) $\to$ [`t2_unif_mus_certificate.json`](../data/t2_unif_mus_certificate.json), `1.81s`, `144 KB`) compressed the proof to a **316-clause Minimal Unsatisfiable Subset** with explicit vertex-level witnesses attached to every single clause:

| MUS Witness Family | Clauses in 316-MUS | Exact Proved Lower Bound (all $\theta \in \Delta_3$, $u = \theta_2 + \theta_3$) | Value at $\theta_{\mathrm{unif}}$ |
|---|---:|---|---:|
| `A_C7_C7_K2x3` ($C_7 \sqcup C_7 \sqcup (K_2^{\mathrm{B}})^{\sqcup 3}$) | `50` | $4 + 5 \cdot 2^u$ | `11.071068` |
| `E_K2x5_Kbar4` ($(K_2^{\mathrm{B}})^{\sqcup 5} \sqcup \overline{K_4}$) | `96` | $4 + 5 \cdot 2^u$ | `11.071068` |
| `E_K2x6_Kbar3` ($(K_2^{\mathrm{B}})^{\sqcup 6} \sqcup \overline{K_3}$) | `2` | $3 + 6 \cdot 2^u$ | `11.485281` |
| `B_P3_K2_Kbar7` ($P_3^{\mathrm{R}} \sqcup K_2^{\mathrm{B}} \sqcup \overline{K_7}$) | `166` | $10 + 2^u$ | `11.414214` |
| `C_P3_P3_Kbar6` ($P_3^{\mathrm{R}} \sqcup P_3^{\mathrm{R}} \sqcup \overline{K_6}$) | `2` | $12$ | `12.000000` |
| **Total Exact MUS** | **`316`** | **$\ge 4 + 5 \cdot 2^u$ (`100%` zero-trust vertex-verified)** | **`11.071068`** |

- **Triple-Solver Independent UNSAT Confirmation:** On the exact 316-clause MUS, **CaDiCaL 1.9.5**, **Glucose4**, and **OR-Tools CP-SAT** all returned `UNSAT` / `INFEASIBLE` independently (`0/316` witness errors).
- **Sharpness boundary check:** Testing `u = 0.461` and `u = 0.420` (dropping the `4 + 5 \cdot 2^u` witnesses) remained `SAT` (`max_val = 10.882` and `10.690`, attained on `K_2^5 + Kbar_4`), showing `u > 0.48685144` is sharp for this induced-subgraph basis.

---

## 3. Exact `mpmath.iv` 50-Digit Interval Gibbs-Dual Probe & Mandatory Bug-Flag Controls

Script: [`t2_exact_gibbs_engine_wick.py`](../scripts/t2_exact_gibbs_engine_wick.py) (`wick`, `3.39s`) $\to$ [`t2_exact_gibbs_results.json`](../data/t2_exact_gibbs_results.json).
Every candidate tensor $T$ and invertible basis change $g \in \mathrm{GL}_{49}(\mathbb{Q})^4$ is verified in **exact `Fraction` arithmetic** (`verify_exact_clique_fitting_fraction` + `verify_exact_invertible_fraction`), its transformed support $\operatorname{supp}(g \cdot T)$ is computed **without any floating-point thresholding**, and its Gibbs dual $U = \exp(\max_{x \in \operatorname{supp}(g \cdot T)} \sum_m \theta_m \log(1/q_m(x_m)))$ is certified as a finite max in **50-digit `mpmath.iv` interval arithmetic** over exact rational distributions $q_m$ ($\sum q_m = 1$, denominator $10^8$).

### 3.1 Mandatory Calibration & Bug-Flag Controls (`Lemma 2A.2(4)` — ALL PASS)
- **`C_5` Soundness:** 3-clique cover $\to$ exact `mpmath.iv` upper bound `3.000000 >= sqrt(5) = 2.236068` (**PASS**).
- **`C_5^{\boxtimes 2}` Soundness:** 9-clique product cover $\to$ exact `mpmath.iv` upper bound `9.000000 >= 5.000000` (**PASS**).
- **Exact Complement-Product Check ($\zeta^\theta(T) \cdot \zeta^\theta(T') \ge 49$):** Exact `HiGHS` set-cover MILP (`t2_c7sq_structure.json`) proved $\bar\chi(\overline{C_7^{\boxtimes 2}}) = \mathbf{5}$ ($\bar\chi_f = 4.9$) and $\bar\chi(C_7^{\boxtimes 2}) = \mathbf{14}$ ($\bar\chi_f = 12.25$). The explicit 5-clique cover $T'$ on $\overline{C_7^{\boxtimes 2}}$ certified $\zeta^\theta(g' \cdot T') = \mathbf{5.000000}$ across all 7 $\theta$-slices, giving complement product $\ge 14.0 \times 5.0 = \mathbf{70.0 \ge 49.0}$ on every tested $C_7^{\boxtimes 2}$ candidate (**PASS**).
- **Live-Window Bug Guard (`>= 10.620161` = `Ocean^2`):** Zero violations across all $9 \times 7 = 63$ certified evaluations (**PASS**).

### 3.2 Exact `mpmath.iv` Certified Upper Bounds Across 9 $C_7^{\boxtimes 2}$ Candidate Families
Covers Stratum A (closed by `Thm 2.1`: `c82, c85, c88`), Stratum B (closed by `Thm 2.2`: `unif`), and the sole remaining intermediate band (`b40 = (0.40,0.20,0.20,0.20)`, `b50 = (0.50,1/6,1/6,1/6)`):

| Candidate Family (`C_7^{⊠2}`, Exact `Fraction` Support) | `nnz(g·T)` | Active Dims | `unif` (`mpmath.iv`) | `b40` | `b50` | `c82` | `c85` | `c88` | Core $F_{\mathrm{KN}}$ (`unif` / `c85`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| `c7sq_14clq_7K4_7K3` (exact $\bar\chi=14$ cover) | `14` | `[14,14,14,14]` | **`14.000000`** | **`14.000000`** | **`14.000000`** | **`14.000000`** | **`14.000000`** | **`14.000000`** | `14.000` / `14.000` |
| `c7sq_16clq_prod` ($4\times 4$ product cover) | `16` | `[16,16,16,16]` | `16.000000` | `16.000000` | `16.000000` | `16.000000` | `16.000000` | `16.000000` | `16.000` / `16.000` |
| `c7sq_haemers14_asym_ijjj` (rank-14 lift) | `49` | `[14,49,49,49]` | `35.755605` | `29.614060` | `26.124425` | `17.514603` | `16.872054` | `16.253378` | — |
| `c7sq_14clq_overlap_7box_sym` | `119` | `[21,21,21,21]` | `21.000021` | `21.000021` | `21.000021` | `21.000021` | `21.000021` | `21.000021` | `20.995` / `20.825` |
| `c7sq_asym_tri_rk14_14_14_21` (upper-tri $W_4$) | `21` | `[14,14,14,21]` | `15.324457` | `15.040889` | `14.857235` | `14.297261` | `14.246855` | `14.196798` | `14.000` / `14.000` |
| `c7sq_windmill_14epr_G14` (14 BLUE EPR) | `140` | `[35,35,35,35]` | `33.801024` | `33.851136` | `33.939722` | `34.543395` | `34.632964` | `34.727957` | — |
| `c7sq_windmill_14epr_4shifts` (distinct flags) | `2,345` | `[35,42,49,49]` | `41.929603` | `39.884685` | `38.809717` | `36.283885` | `36.097132` | `35.981157` | — |
| `c7sq_17box_signed` (signed overlapping) | `59` | `[17,17,17,17]` | `17.000003` | `17.000003` | `17.000003` | `17.000003` | `17.000003` | `17.000003` | `16.595` / `16.830` |
| `c7sq_distinct_flag_box_asym` (4 distinct flags) | `42` | `[21,14,21,21]` | `18.798890` | `19.215221` | `19.502817` | `20.477494` | `20.571500` | `20.671146` | `18.536` / `20.398` |

---

## 4. Honest Scope & Gate-9 Rigor Ledger

**What remains formally open (strict boundary — zero overclaims):**
1. On $C_7^{\boxtimes 2}$, the **only** slice of symmetric-tail $\Delta_3$ not formally closed by Theorem 2.1 ($\theta_0 \ge 0.608439$) or Theorem 2.2 ($\theta_0 < 0.269723$) is the intermediate band **$\theta_0 \in [0.269723, 0.608439)$** — where Move 152 `Thm 4.2` already proved $\prod R_m^{\theta_m} \ge 9$ on $G_{27}$ (no known $G_{27} < 9$ witness exists in this band!) and our exact `mpmath.iv` probe stays $\ge 14.000000$.
2. Higher strong powers $C_7^{\boxtimes n}$ for $n \ge 3$ at $\theta_{\mathrm{unif}}$ and $n \ge 7$ in the $\theta_0 \in (0.813831, 0.935940)$ corner are not formally excluded by finite-$n$ embeddings.

| Claim ID | Rigor Tag | Verified Statement & Artifact Pointer |
|---|---|---|
| `M153.T2.1` | `proved` | **Theorem 2.1:** For every clique-fitting 4-tensor $T$ on $C_7^{\boxtimes 2}$ and $\theta \in \Delta_3$ ($\theta_0 \ge \dots \ge \theta_3$), $F^\theta(T) \ge 3\min(2+2^{\theta_0+\theta_3}, 6^{\theta_0+\theta_3})$, closing all $\theta_0 + \theta_3 \ge 0.738960$ (symmetric-tail $\theta_0 \ge 0.608439$, hence the entire Move 152 open corner $\theta_0 \in (0.813831, 1]$ with `>= 11.505..11.734`, and finite powers $n = 1..6$). Checked in [`t2_theorem21_and_windmill.json`](../data/t2_theorem21_and_windmill.json). |
| `M153.T2.2` | `computer-assisted (exact)` | **Theorem 2.2:** For every clique-fitting 4-tensor $T$ on $C_7^{\boxtimes 2}$ and $\theta \in \Delta_3$ with $\theta_2 + \theta_3 > 0.48685144$ (including $\theta_{\mathrm{unif}}$), $F^\theta(T) \ge 4 + 5 \cdot 2^{\theta_2+\theta_3} > \vartheta(C_7)^2$ (`11.071068` at $\theta_{\mathrm{unif}}$). Certified by a 316-clause exact MUS with 100% zero-trust vertex witnesses and triple-solver UNSAT (`CaDiCaL 1.9.5`, `Glucose4`, `OR-Tools CP-SAT`) in [`t2_unif_mus_certificate.json`](../data/t2_unif_mus_certificate.json). |
| `M153.T2.3` | `computer-assisted (exact)` | Exact combinatorial baselines on $C_7^{\boxtimes 2}$ (`mip_rel_gap = 0.0`): $\bar\chi(C_7^{\boxtimes 2}) = 14$ ($\bar\chi_f = 12.25$), $\bar\chi(\overline{C_7^{\boxtimes 2}}) = 5$ ($\bar\chi_f = 4.9$), `11,025` clique 4-tuples, $\nu_{\mathrm{ind}}(C_7^{\boxtimes 2}) = 8$, max induced $s + r\sqrt{2} = 3 + 6\sqrt{2} = 11.485281$ ([`t2_c7sq_structure.json`](../data/t2_c7sq_structure.json)). |
| `M153.T2.4` | `computer-assisted (exact)` | Exact `Fraction`-support + 50-digit `mpmath.iv` Gibbs-dual benchmark across 9 $C_7^{\boxtimes 2}$ families × 7 $\theta$-slices (`best = 14.000000`) passing all 3 mandatory `Lemma 2A.2` bug gates (`C_5`, `C_5^2`, `comp >= 49`, `Ocean^2 >= 10.620161`), paired with `numerical` compressed-core Kempf–Ness cross-checks ([`t2_exact_gibbs_results.json`](../data/t2_exact_gibbs_results.json)). |

### Standalone Scripts & Verified Data Index (`wick` scratch emptied; zero binaries)
- [`scripts/t2_theorem21_and_windmill_milp.py`](../scripts/t2_theorem21_and_windmill_milp.py) $\to$ [`data/t2_theorem21_and_windmill.json`](../data/t2_theorem21_and_windmill.json)
- [`scripts/t2_c7sq_structure_and_cliques.py`](../scripts/t2_c7sq_structure_and_cliques.py) $\to$ [`data/t2_c7sq_structure.json`](../data/t2_c7sq_structure.json)
- [`scripts/t2_unif_windmill_milp.py`](../scripts/t2_unif_windmill_milp.py) $\to$ [`data/t2_unif_windmill_milp.json`](../data/t2_unif_windmill_milp.json)
- [`scripts/t2_unif_windmill_cpsat_wick.py`](../scripts/t2_unif_windmill_cpsat_wick.py) $\to$ [`data/t2_unif_windmill_cpsat.json`](../data/t2_unif_windmill_cpsat.json)
- [`scripts/t2_unif_unsat_proof_wick.py`](../scripts/t2_unif_unsat_proof_wick.py) & [`scripts/t2_mus_certify_and_tighten_wick.py`](../scripts/t2_mus_certify_and_tighten_wick.py) $\to$ [`data/t2_unif_mus_certificate.json`](../data/t2_unif_mus_certificate.json)
- [`scripts/t2_exact_gibbs_engine_wick.py`](../scripts/t2_exact_gibbs_engine_wick.py) $\to$ [`data/t2_exact_gibbs_results.json`](../data/t2_exact_gibbs_results.json)
