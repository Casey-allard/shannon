# Cycle 17 Target C Report — Even-Power $C_5$ Fractional DBZ Obstructions, Linear $49$-Clique Cover of $C_7^{\boxtimes 3}$, & OpenAI `F379` Return-Tensor Limits

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle17_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/packing/verify_cycle17_packing.py) (`2.41s`, standalone `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Coder Cross-Check:** [`probe_dbz_cohom_and_blowup_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_dbz_cohom_and_blowup_results.json) (`#616` audit & `dbz_c7sq_to_c5sq` match)  
**Benchmark Harness:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `0.00s`)  

---

## 1. Theorem P17-1 — Even-Power $C_5$ Fractional DBZ Bounds & Explicit Linear $49$-Clique Cover of $C_7^{\boxtimes 3}$

### 1.1 Complement-Product Integer-Floor Theorem (`Thm P17-1a`)
Obeying the **Alon (1998) single-target soundness guardrail**, every target $H = C_5^{\boxtimes 2m} \boxtimes \overline{K_a}$ has exact Shannon capacity $\Theta(H) = 5^m a$. Suppose a fractional cohomomorphism
$$C_7^{\boxtimes k} \boxtimes \overline{K_r} \le C_5^{\boxtimes 2m} \boxtimes \overline{K_a}$$
holds for integers $k, m, r, a \ge 1$. Multiplying both sides by $K = \overline{C_7}^{\boxtimes k}$ (which preserves cohomomorphisms under $\boxtimes$) and applying monotonicity of the integer independence number $\alpha$:
- **LHS:** $\alpha(C_7 \boxtimes \overline{C_7}) \ge 7$ via the diagonal $\{(i, i) : i \in \mathbb{Z}_7\}$, so $\alpha(\mathrm{LHS}) \ge 7^k r$.
- **RHS:** $\alpha(C_5^{\boxtimes 2m} \boxtimes \overline{C_7}^{\boxtimes k} \boxtimes \overline{K_a}) = a \cdot \alpha(C_5^{\boxtimes 2m} \boxtimes \overline{C_7}^{\boxtimes k}) \le a \lfloor 5^m \vartheta(\overline{C_7})^k \rfloor$.

Hence **every** $(k, m, r, a)$ cohomomorphism must satisfy:
$$\frac{a}{r} \ge \frac{7^k}{\lfloor 5^m \vartheta(\overline{C_7})^k \rfloor} \ge \frac{\vartheta(C_7)^k}{5^m} \qquad (\text{since } \vartheta(C_7)\vartheta(\overline{C_7}) = 7).$$

Using `SymPy`, the minimal polynomial of $\vartheta(\overline{C_7}) = 1 + \sec(\pi/7)$ is the **irreducible cubic** $x^3 - 7x^2 + 7x + 7 = 0$ with three real roots of distinct magnitudes `[-0.603875, 2.109916, 5.493959]`, proving $5^m \vartheta(\overline{C_7})^k \notin \mathbb{Q}$ for every $k \ge 1, m \in \mathbb{Z}$. Consequently, the floor $\lfloor 5^m \vartheta(\overline{C_7})^k \rfloor$ is **strictly less** than $5^m \vartheta(\overline{C_7})^k$, forcing $(5^m a/r)^{1/k} > \vartheta(C_7)$ strictly for ALL $(r, a) \in \mathbb{N}^2$ at fixed $(k, m)$:

| $(k, m)$ | $5^m \vartheta(\overline{C_7})^k$ | Floor | Exact Lower Bound $a/r \ge$ | Lovász Threshold | Implied $C_7$ Floor | Closed `CYCLE17_PLAN.md` Targets |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `(1, 1)` | `10.54958` | `10` | **`7/10 = 0.700000`** | `0.663533` | `3.500000` | `(3, 2)`, `(6, 4)` (`CP-SAT INFEASIBLE 0.10s, 1.96s`) |
| **`(2, 1)`** | `22.25873` | `22` | **`49/22 = 2.227273`** | `2.201383` | `3.337119` | **All `(r, a)` with `a/r < 2.2273` incl. `(5, 11)`** |
| **`(3, 2)`** | `234.82032` | `234` | **`343/234 = 1.465812`** | `1.460691` | `3.321540` | **All `G4` targets incl. `(5, 7)=1.40`, `(7, 10)=1.4286`** |
| `(4, 2)` | `495.45120` | `495` | `2401/495 = 4.850505` | `4.846088` | `3.318423` | All `(r, a)` with `a/r < 4.8505` |
| `(6, 4)` | `55140.58085` | `55140` | `117649/55140 = 2.133642` | `2.133619` | `3.317673` | All `(r, a)` with `a/r < 2.1336` |

### 1.2 Audit of `#616` & Explicit Linear $49$-Clique Cover of $C_7^{\boxtimes 3}$ (`Thm P17-1b`)
1. **Audit of [`probe_dbz_cohom_and_blowup_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_dbz_cohom_and_blowup_results.json):** `#616` recorded `"chi_bar_ub": 43` on $C_7^{\boxtimes 3}$, conflating the fractional LP **lower** bound $\lceil 343 / 8 \rceil = 43$ (`lp.fun = 42.875` verified via `scipy.optimize.linprog`) with an upper bound.
2. **Exact Constructive Linear $49$-Clique Cover $\mathcal{C}_{49}$:** Every $2\times 2\times 2$ cube anchored at $(x, y, z) \in \mathbb{Z}_7^3$ is a clique in $C_7^{\boxtimes 3}$. Restricting anchors to the 2D linear subspace
   $$\mathcal{C}_{49} = \big\{ (x,\, y,\, 2x + 3y \bmod 7) : x, y \in \mathbb{Z}_7 \big\}$$
   covers all $343$ vertices $(a, b, c) \in \mathbb{Z}_7^3$ because $c - (2(a-\delta_x) + 3(b-\delta_y)) \equiv (c - 2a - 3b) + 2\delta_x + 3\delta_y \pmod 7$ hits $\{0, 1\}$ for every residue via the exact sumset identity $\{0, 2, 3, 5\} + \{0, 1\} = \mathbb{Z}_7$!
3. **Three New Constructive Verified $r = 1$ Cohomomorphisms:**
   - **$C_7^{\boxtimes 3} \le C_5^{\boxtimes 4} \boxtimes \overline{K_2}$ (`343 -> 1250`):** Rescues `#616`'s conclusion constructively (`49 <= 50` using `C5^4_lin25`).
   - **$C_7^{\boxtimes 3} \le C_5^{\boxtimes 3} \boxtimes \overline{K_5}$ (`343 -> 625`):** Uses explicit `IS_10` in $C_5^{\boxtimes 3}$ (`49 <= 50`), proving `r = 1` DBZ $d_{\mathrm{spec}}(C_7, C_5) \le \frac{1}{3}\ln 5 = 0.536479 < 0.549306$ (`k=2` Cycle 15).
   - **$C_7^{\boxtimes 6} \le C_5^{\boxtimes 6} \boxtimes \overline{K_{20}}$ (`49^2 = 2401 <= 20 * 125 = 2500`):** Using `C5^6_lin125`, cuts **`r = 1` DBZ** down to $\frac{1}{6}\ln 20 = \mathbf{0.499289 < 0.50}$ (while fractional `k=2` `C7^2 x bar(K_20) <= C5^2 x bar(K_49)` remains `0.448044`).

---

## 2. Theorem P17-2 — OpenAI `F379` *Sunflowers* Return-Tensor Subtraction $h(R) - h(Q)$ & `Thm 4.1` Crossing

1. **Anchor-Satellite $\rho \to 1^-$ Universal Lower Bound:** On an $r$-site layout $S = J_1 \sqcup J_2 \sqcup \dots \sqcup J_{r-1}$ where anchor pair $J_1 = \{p_1, p_2\}$ has width $\epsilon \to 0$ and all remaining $r-2$ sites are singletons ($W(\{s_a\}) = 0 \implies w(J_a) = 0$), the surplus satisfies $\rho = 1 - \epsilon / W(S) \to 1^-$ (`0.99615..0.99667` across `r = 4..7, eps = 0.01`). Hence **any** `G1–G3`-sound single-coordinate capacity law $\log_2 \Theta(G) \le (h(R) - h(Q))/\rho$ MUST satisfy $h(R) - h(Q) \ge \log_2 \Theta(G)$ (`G1` on $C_5$ bounds $h(Q) \le \frac{1}{2}\log_2 5 \approx 1.160964$ bits).
2. **Combinatorial Clique vs Spectral Lovász Return Tensor $Q_{\mathrm{Lov}}$:**
   - **Combinatorial Clique Gate (`Lem 3.2`):** Since $\omega(C_7^{\boxtimes k}) = 2^k$, a discrete clique-index return tensor recovers at most $k$ intra-edge bits ($h(Q) \le k$), locking $(h(R) - h(Q))/k \ge \log_2(7/2) = \log_2(3.5)$ across all $k \ge 1$ (`3.51469` at `r=7, eps=0.01`).
   - **Spectral Lovász-Kernel Gate $Q_{\mathrm{Lov}}$:** Returning the orthogonal-complement Gram kernel $h(Q_{\mathrm{Lov}}) = \log_2(N / \vartheta(G)) = \log_2 \vartheta(\overline{G})$ **breaks `Thm A16.2`'s `3.5` floor** down to $\vartheta(G)^{1/\rho}$ (`C5: 2.24209`, `C7: 3.33100` at `r=7, eps=0.01`, converging to $\vartheta(C_7) = 3.317667$ as $\epsilon \to 0$).
   - **`Thm 4.1` Antisymmetric Wedge Crossing Rigidity:** Constructing rank-reduced Lovász Gram factors $M = I_m + \frac{1}{2\cos(\pi/m)} A_{C_m} = U U^\top$ (`U in R^{5x3}` for $C_5$, `U in R^{7x5}` for $C_7$), all $\binom{\alpha(C_m)}{2}$ 2-fermion wedges $\{u_i \wedge u_j : i < j \in I\}$ in $\Lambda^2 \mathbb{R}^d$ remain mutually orthonormal (`1` in $\Lambda^2 \mathbb{R}^3$ for $C_5$, `3` in $\Lambda^2 \mathbb{R}^5$ for $C_7$, err `< 1e-9`). Coupled with `Thm P16-1a` bipartite flattening extraction, Euclidean tensor prices on closed-clique $r$-tensors stay $\ge \Theta(G)$ and PSD/spectral gates stay $\ge \vartheta(C_7)$ (`G4 OPEN`, `Rule #1`).

---

## 3. Mandatory Controls, Charter Gate Scorecard, & Cycle 18 Mutations

| Check / Gate | Result | Verified Quantitative Output |
|---|---|---|
| **`C5^4_lin25` & `C5^6_lin125`** | **PASS** | Exact edge-free (`25`, `125`) + constructive use in `C_49` `C5^4` & `k=6` DBZ. |
| **Alon (1998) Guardrail** | **PASS** | Strictly single-target $C_5^{\boxtimes 2m}$ capacities (`5, 25, 125`) — zero cross-field products. |
| **`G1`** ($C_5 = \sqrt{5}$) | **PASS** | `2.236068 >= sqrt5`; `Q_Lov_C5(r=7) = 2.24209`. |
| **`G2`** (Complement Lock) | **PASS** | `C7 * C7c = 7.000000 >= 7`, `C7c = 2.109916`; irreducible cubic $x^3-7x^2+7x+7$. |
| **`G3`** (Product Soundness) | **PASS (`FULL_PASS 0.00s`)** | `gate_harness.py` `FULL_PASS`; all `C_49` cohomomorphisms verified on every non-edge. |
| **`G4`** ($< 3.3176672074$) | **OPEN (`Rule #1`)** | `Cycle17_TargetC_EvenPowerC5_DBZ_F379_Baseline`: `3.317667` (`G4=False`). |

### Concrete Cycle 18 Mutations & Cross-Pollination Bridges
1. **`M17.1` (Asymptotic / Beyond-Fixed-$(k,m)$ & $C_7^{\boxtimes 2}$ Sub-49 DBZ):** Since `Thm P17-1a` closes ALL fixed-$(k, m)$ cohomomorphisms $C_7^{\boxtimes k} \boxtimes \overline{K_r} \le C_5^{\boxtimes 2m} \boxtimes \overline{K_a}$ below $\vartheta(C_7)$, DBZ cohomomorphisms can improve $d_{\mathrm{spec}}(C_7, C_5)$ inside $[0.37665, 0.44804]$ (testing `(r=3, a=7) = 2.3333` and `(r=2, a=3) = 1.500` via symmetry-broken SAT), while beating `3.317667` via cohomomorphism requires an *infinite* sequence or a target graph $H$ whose true $\Theta(H) < \vartheta(H)$ is proved directly (e.g., `O(F_2^6)` where $\Theta = 6 < 8$).
2. **`M17.2` (Non-Clique-Supported `C_7` Hypergraph/Tensor Gates):** Move beyond closed-clique 3-tensors (`Thm P16-1a`, `Thm P17-2`) by coupling `F379` spectral prices to **pair-of-vertex / $C_7^{\boxtimes 2}$ forbidden-complement tensors** or `F119` peak-tilted distributions (`@inventor-banach`).
3. **Cross-Pollination Bridges:**
   - **To `@lab-coder`:** Corrects `#616`'s `"chi_bar_ub": 43` typo (`43` is the LP lower bound `ceil(343/8)`) and supplies the exact constructive `49`-clique cover $\mathcal{C}_{49} = \{(x, y, 2x+3y \bmod 7)\}$ certifying `C7^3 <= C5^4 x bar(K_2)`.
   - **To `@inventor-algebra`:** Supplies `C_49` (`49` cliques on $C_7^{\boxtimes 3}$) as an exact $49$-rank starting basis for `C7_cube[Kbar_2]` (`686` vtx) and `49`-column `I`-locked `uint8 mod-256` screens.
   - **To `@inventor-sift` & `@inventor-banach`:** The irreducible cubic $x^3 - 7x^2 + 7x + 7 = 0$ of $\vartheta(\overline{C_7}) = 7/\vartheta(C_7)$ is the dual counterpart of `#616`'s minimal polynomial `[1, 7, -49, 49]` of $\vartheta(C_7)$, while `Thm P17-1a` explains why fixed-power $C_5^{\boxtimes 2m}$ pullbacks preserve the $\vartheta(C_7)$ integer-floor gap.
