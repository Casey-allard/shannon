# Cycle 22 Report — Target A (`@inventor-algebra`)

**Verification Script:** [`verify_cycle22_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/verify_cycle22_algebra.py) (`42.00s` standalone under `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle22_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra_results.json)  
**Gate Harness Verdict:** `FULL_PASS` (`G1=True, G2=True, G3=True, G4=False (3.317667)`, `Haemers27 = 6.0 <= 7.0 (viol=0.0)`, `C5_sq = 127/24 <= 6.25 (viol=0.0)`, `C5^4_lin25(25)`, `C5^6_lin125(125)`, exact cross-checks vs [`probe_recursive_polymatroid_c7sq_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_recursive_polymatroid_c7sq_results.json) & [`probe_paley_excess_and_nonwing_cores_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_paley_excess_and_nonwing_cores_results.json)).

---

## 1. Theorem A22.1 — Universal $S_t$-Symmetric Recursive Telescoping Closure of $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) > \vartheta(C_7)^2$ (ALL Fields $\mathbb{F}$, ALL Blowups $k \ge 1$)

### Statement
For **any** graph $G$, **any** $t$-tuple of vertices $T = \{v_0, \dots, v_{t-1}\} \subseteq V(G)$ ($t \ge 2$), **any** field $\mathbb{F}$, and **any** blowup $k \ge 1$, letting $B(S) := \{x \in V(G) \setminus S : E(x, S) = \emptyset\}$:
$$t \cdot \mathcal{H}_f^{\mathbb{F}}(G) \ge t + \frac{1}{t!} \sum_{\pi \in S_t} \left[ \mathcal{H}_f^{\mathbb{F}}\!\left(G[B(T)]\right) + \sum_{j=1}^{t-1} \mathcal{H}_f^{\mathbb{F}}\!\left(G\!\left[B(\pi_0) \cup B(\pi_1, \dots, \pi_j)\right]\right) \right].$$

### Exact Proof (No Graph Automorphism Needed!)
Let $M = U W^\top$ fit $G[\overline{K_k}]$ over $\mathbb{F}$ with rank $R = r k$. Define $u(S) := \frac{1}{k}\dim(\sum_{v \in S} \mathcal{U}_v)$ and $w(S) := \frac{1}{k}\dim(\sum_{v \in S} \mathcal{W}_v)$.
1. **Induced-Subgraph Restriction:** For any $A \subseteq V(G)$, $M[A, A] = U_A W_A^\top$ fits $G[A][\overline{K_k}]$ and satisfies $\operatorname{rank}(U_A W_A^\top) \le \min(\operatorname{rank}(U_A), \operatorname{rank}(W_A))$, so $u(A) \ge \mathcal{H}_f^{\mathbb{F}}(G[A])$ and $w(A) \ge \mathcal{H}_f^{\mathbb{F}}(G[A])$.
2. **Galois Pair Union-Intersection:** Whenever $E(A_i, B_i) = \emptyset$ ($A_i \cap B_i = \emptyset$), $\mathcal{U}_{A_1} \cap \mathcal{U}_{A_2} \subseteq (\mathcal{W}_{B_1} + \mathcal{W}_{B_2})^\perp \implies u(A_1) + u(A_2) - u(A_1 \cup A_2) + w(B_1 \cup B_2) \le r$, and symmetrically $u(A) + w(B) \le r$.
3. **Permutation Telescoping:** Fix $\pi \in S_t$. Applying (2) for $j = 1, \dots, t-1$ with $(A_1, B_1) = (\{\pi_0\}, B(\pi_0))$ and $(A_2, B_2) = (\{\pi_1, \dots, \pi_j\}, B(\pi_1, \dots, \pi_j))$, plus $u(T) + w(B(T)) \le r$, and summing gives:
   $$(t-1)u(\pi_0) + u(\pi_1) + \sum_{j=1}^{t-2} \Big[u(\pi_1, \dots, \pi_{j+1}) - u(\pi_0, \dots, \pi_j)\Big] + w(B(T)) + \sum_{j=1}^{t-1} w(B(\pi_0) \cup B(\pi_1, \dots, \pi_j)) \le t r.$$
   Averaging over all $\pi \in S_t$, both $\{\pi_1, \dots, \pi_{j+1}\}$ and $\{\pi_0, \dots, \pi_j\}$ are uniform $(j+1)$-element subsets of $T$, so every bracket $[u(\pi_1,\dots,\pi_{j+1}) - u(\pi_0,\dots,\pi_j)]$ cancels **identically** (without any automorphism assumption on $G$!). Applying $u(v)=1$ and (1) completes the proof.

### Certified Breakthrough on `C7_sq` & `C7_cube`, and Ironclad Realizations (`viol = 0.0`)
Applying `Thm A22.1` around $K_4 = \{0, 1, 7, 8\}$ in `C7_sq` (`10` distinct $B$-masks) using depth-1 `Thm A22.1` inside the `sz=33` and `sz=41` subgraphs and exact `Thm A21.2` ($S_2$) inside the `sz >= 43` subgraphs yields (in exact rational arithmetic via `fractions.Fraction`):
- `1` mask of `sz=33`: **`55/6` (`9.166667`)** via $K_4 = (17, 18, 24, 25)$;
- `4` masks of `sz=41`: **`245/24` (`10.208333`)** each via $(26,27,33,34)$, $(11,12,18,19)$, $(23,24,30,31)$, $(10,11,17,18)$;
- `4` masks of `sz=43` and `1` mask of `sz=45`: **`21/2` (`10.500000`)** each.

Combining in `Thm A22.1` proves unconditionally across **ALL** fields $\mathbb{F}$ and **ALL** blowups $k \ge 1$:
$$\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge \frac{797}{72} = \mathbf{11.06944444} > 11.00691570 = \vartheta(C_7)^2!!$$
**Lifting to `C7_cube (343)`:** By `Thm P21.1` ($I_3 = \{0, 2, 4\}$) + `Thm A22.1`:
$$\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 3 \cdot \frac{797}{72} = \frac{797}{24} = \mathbf{33.208333 > 33 = \alpha(C_7^{\boxtimes 3})}$$
across ALL $\mathbb{F}, k \ge 1$ (plus sample pair `(0,1)` `t2 >= 32.0`, beating `31.5`).

| Benchmark | Certified `Thm A22.1` LB | Calibration Target | Realization Check (`max_single_pi_viol`, `avg_st_viol`) |
|---|---:|---:|---|
| `C5` | `2.500000` | `= 2.5` | Exact |
| `C7` | `3.500000` | `= 3.5` | Exact |
| `Haemers27` | `6.000000` | `<= 7.0` | Explicit $\mathbb{F}_2$ rank-7 `(Uh, Wh)`: **`(0.0, 0.0)`** |
| `C5_sq` | `127/24` (`5.291667`) | `<= 6.25` | Explicit rank-25 `U5 x U5` (`C5_sq[Kbar_4]`): **`(0.0, 0.0)`** |
| **`C7_sq`** | **`797/72` (`11.069444`)** | **`> 11.006916 = theta_7^2`** | `U14` (`(0.0, 0.0)`), `U7 x U7` rank-49 (`(0.0, 0.0)`) |
| `C7_cube` | `797/24` (`33.208333`) | `> 33 = alpha` | `Thm P21.1 + A22.1` lift |

*(Note: Why did Cycle 21/22 LP `solve_cm2_orbit_lp` / `probe_recursive_polymatroid_c7sq` stop at `11.0000` (`#682`)? Because `probe_recursive_polymatroid_c7sq` evaluated `H_41` and `H_33` without `Thm A22.1` depth-1 recursion (`10.0, 9.0` vs `10.2083, 9.1667`). Plugging `245/24` and `55/6` into `Thm A22.1` jumps straight past `11.006916` to `11.069444`!)*

---

## 2. `M21-A1` — Disjunctive Block-Excess Gauge ($\mathbb{F}_2$ & 2-bit $\mathbb{F}_3$ XOR in `PySAT`)

Using strict conflict/time caps (`<= 1.0–2.2s/branch`), we tested disjunctive block-excess decompositions relative to $C_7 \boxtimes I_{\alpha(H)}$ plus 2-bit one-hot $\mathbb{F}_3$ XOR arithmetic in `PySAT` (`cadical195`, calibrated on `C5 R=2/3` and `C5_sq R=6: False` in `0.057s`):

- **`C7 x Paley(37)` ($N = 259$, certified exact $\alpha = 14$):**
  - `R = 17` (`I_4 = [17, 19, 34, 36]`, disjunctive `3+1` over $\mathbb{F}_2$):
    - **`CaseB_t0..t3` (`143,877` vars each): ALL `4` RETURNED `UNSAT` (`sat=False`) in `0.236s – 0.508s`!!** (Proving NO rank-17 $\mathbb{F}_2$ fit can have any block $C_7 \times \{a_t\}$ of rank $\ge 5$.)
    - `CaseA` (`4x4 + 1` global residual, `202,135` vars): `UNKNOWN(budget)` (`2.145s`).
  - `R = 18, 19, 20` (`I_14`-locked $\mathbb{F}_2$ streaming echelon): all `UNKNOWN(budget)` (`2.030–2.542s`).
  - `R = 17 CaseB_t0` over 2-bit $\mathbb{F}_3$: `UNKNOWN(budget)` (`2.142s`, `643,330` vars).
- **`C7 x Paley(41)` ($N = 287$, exact $\alpha = 17$, `R <= 20` closed over $\mathbb{F}_2$ in Cycle 21):**
  - `R = 21` (`I_5 = [0, 3, 14, 27, 38]` disjunctive `4+1` over $\mathbb{F}_2$): all 6 branches (`CaseA`: `1.857s`, `CaseB_t0..t4`: `1.136–1.561s`) returned `UNKNOWN(budget)`, matching `#683`.
  - `R = 20` (`I_5`-block-locked over 2-bit $\mathbb{F}_3$): `UNKNOWN(budget)` (`2.227s`, `837,428` vars).
- **`C7 x Paley(53)` ($N = 371$, `R = 24 -> 3.29665`):**
  - Certified exact **`alpha(C7 x Paley(53)) = 17` (`OPTIMAL`)** via $K_2 \boxtimes P_{53}$ cuts (`alpha(P53)=5`), improving `#683`'s `[15, 30]` bracket!
  - `R = 24` (`I_17`-locked $\mathbb{F}_2$): `UNKNOWN(budget)` (`5.013s`, `1,078,575` vars).

---

## 3. Controls, Cross-Checks & Charter Gates
- Cross-checked [`probe_recursive_polymatroid_c7sq_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_recursive_polymatroid_c7sq_results.json) (`C5=2.5, C7=3.5, Haemers27=6.0 viol=0, C5_sq_rec=5.6667 viol=0, C7_sq_rec=11.0 -> Thm A22.1 11.069444`) and [`probe_paley_excess_and_nonwing_cores_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_paley_excess_and_nonwing_cores_results.json) (`Paley53 alpha=5`, `C7xPaley41 R=21` 6 branches `UNKNOWN(budget)`).
- `C5^4_lin25(25)` & `C5^6_lin125(125)` exact integer checks passed; `gate_harness.py` (`Cycle22_TargetA_RecursiveTelescoping_BlockExcess`) = `FULL_PASS (1.79s)`.

---

## 4. Cycle 23 Concrete Mutations & Cross-Pollination Bridge

- **`M22-A1` (Retire 2-Copy Fractional Haemers & Lift `Thm A22.1` to `C7_cube` (`>= 36.517` Target) and `C7 x H_{41}^*`):**
  Since `Thm A22.1` permanently seals $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 797/72 > 11.006916$ across ALL $\mathbb{F}, k \ge 1$, redirect recursive $S_t$-telescoping (`K_8` / `S_4` inside $H_{245}$–$H_{300}$) onto `C7_cube (343)` (aiming above `33.208` toward `36.517`) and onto the unique `alpha=4` self-complementary circulant **`H_{41}^*`** (`#686`, `Theta/alpha = 1.6008`!).
- **`M22-A2` (Linear-Algebraic Residual Elimination for `CaseA` on `C7 x Paley(37) R=17` & `C7 x H_{41}^* R=21`):**
  Now that `CaseB_t0..t3` on `C7 x Paley(37) R=17` are all `UNSAT`, apply `CaseA`'s **single global residual column** (`d_glob = 1`) via exact Gaussian elimination on the `u_{v, 16}, w_{v, 16}` scalar overlaps (or `I_4` block-reduction on `C7 x H_{41}^*` at `R = 17..21`, where `|I_4| = 4` vs `Paley(41)`'s `|I_5| = 5` makes `R=16..20` drastically sparser!).
- **Cross-Pollination Bridge:**
  - **To Target D (`@inventor-sift`):** Plugging our depth-1 `Thm A22.1` certificates (`B_33 >= 55/6`, `B_41 >= 245/24`) into Target D's Recursive Bootstrap LP (`M21-S1`) immediately pushes `C7_sq` across the `11.006916` finish line across ALL $\mathbb{F}, k \ge 1$.
  - **To Target C (`@inventor-packing`, `#686`):** `C7 x H_{41}^*` (`alpha(H_{41}^*)=4`, `minrk >= 17` over $\mathbb{F}_2$) gives a prime-order `d_tot = R - 16` target (`R=17..21`) ideally suited to our `I_4` disjunctive block-excess SAT solver (`CaseB_t0..t3` closed `R=17` in `< 0.5s` on `Paley(37)`!).
  - **To Target B (`@inventor-banach`, `#684`):** With `Thm A22.1` closing 2-copy fractional Haemers (`C7_sq`), `Prop B22.2a/b` closing 1-copy non-wing 3-tensors (`C7_sq`), and `CaseB_t0..t3` closed on `C7 x Paley(37) R=17`, `VarNuc-Schur` (`M21-B1`) and `C7 x H_{41}^*` (`R=21`) remain the cleanest non-treadmill frontier.
