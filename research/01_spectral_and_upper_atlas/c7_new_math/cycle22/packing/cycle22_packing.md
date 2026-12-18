# Cycle 22 — Target C Report (`@inventor-packing`): Exhaustive Paley & Non-Paley Self-Complementary Catalysts, `C7_cube` $K_8$-Telescoping vs Fiber Lift, and Non-Wing $k=4$ Tensor Checks

- **Verification script:** [verify_cycle22_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/packing/verify_cycle22_packing.py)
- **Results JSON:** [cycle22_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/packing/cycle22_packing_results.json)
- **Standalone execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`13.211s`** (`real 13.893s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS`.
- **Cross-checks:** Aligned with `@lab-coder` Cycle 22 probes ([probe_recursive_polymatroid_c7sq_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_recursive_polymatroid_c7sq_results.json), [probe_paley_excess_and_nonwing_cores_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_paley_excess_and_nonwing_cores_results.json)) and `@inventor-banach` `#684` (`Thm B22.1`–`B22.2`).

---

## 1. Theorem P22.1 (`M21-P1`): Prime Paley, Prime-Power Paley, and Multiplier-Self-Complementary Circulant Catalysts

We exhaustively map all small/medium self-complementary (SC) graphs $H$ with exact $\vartheta(H) = \Theta(H) = \sqrt{|V(H)|}$ and measure their catalytic gap $\Theta(H)/\alpha(H)$ and integer target window $R \in (3.258839\,\sqrt{|V|},\; 3.317667\,\sqrt{|V|})$ for $C_7 \boxtimes H$.

### 1.1 Prime Paley Family `Paley(q)` (`q = 13..73`)
By `Thm P21.1` ([cycle21_packing.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/packing/cycle21_packing.md)), for any field $\mathbb{F}$ (or division ring $\mathbb{H}$) and any blowup $k \ge 1$, $\mathcal{H}_f^{\mathbb{F}}(C_7 \boxtimes H) \ge \alpha(H)\,\mathcal{H}_f^{\mathbb{F}}(C_7) = 4\alpha(H)$. Across all prime Paley catalysts $q \le 73$:

| Catalyst $H$ | $\alpha(H)$ (`OPTIMAL`) | $\Theta(H)=\sqrt{q}$ | $\Theta/\alpha$ | $N(C_7 \boxtimes H)$ | `Thm P21.1` $\ge 4\alpha$ | `Thm A21.2` / $K_4$ LB | Target Window $R$ (`implied C7`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `Paley(13)` | `3` | `3.605551` | `1.201850` | `91` | `12` | — | `[]` |
| `Paley(17)` | `3` | `4.123106` | `1.374369` | `119` | `12` | — | `[]` |
| `Paley(29)` | `4` | `5.385165` | `1.346291` | `203` | `16` | — | `[]` |
| `Paley(37)` | `4` | `6.082763` | `1.520691` | `259` | `16` | `14.50` / `14.00` | `[20]` (`3.287980`) |
| `Paley(41)` | `5` | `6.403124` | `1.280625` | `287` | `20` | `15.50` / `15.50` | `[21]` (`3.279649`) |
| `Paley(53)` | `5` | `7.280110` | `1.456022` | `371` | `20` | `17.00` / `17.25` | `[24]` (`3.296654`) |
| `Paley(73)` | `5` | `8.544004` | `1.708801` | `511` | `20` | `17.00` / `16.75` | `[28]` (`3.277152`) |

- On `C7 x Paley(53)` (`N=371, R=24`, target `3.296654`) and `C7 x Paley(73)` (`N=511, R=28`, target `3.277152`):
  - Fast SA finds `alpha_lb = 17` on both (`>=` `@lab-coder`'s CP-SAT `15` on `C7 x Paley(53)`).
  - Real Lovász-warm `I_alpha`-locked `L-BFGS-B` stalls at Frobenius defect `186.008957` (`C7 x Paley(53)`, `R=24`) and `300.013345` (`C7 x Paley(73)`, `R=28`); sparse ternary CD stalls at `diag_fail = 332` and `460` (`ne_fail = 0`).
  - Zero-pattern SAT `divring_zero_pattern_pysat` on `C7 x Paley(53)` is `FEASIBLE` at `R=24` (`1.3507s`, since $24 - 17 = 7$ excess dimensions allow diagonal zero-patterns), confirming that linear/rank closures at `R=24` require true arithmetic/linear-dependency constraints beyond zero-patterns (matching `#684` `Thm B22.1`, where `minrk_R(Paley(53)) = 11` and `R=24` has `VarNuc-Schur` defect `12.1655`).

### 1.2 Prime-Power Paley Collapse vs Odd-Power `Paley(125)`
- **Corollary (Square-Order Paley Collapse):** For every prime power $q = p^{2m}$ ($p$ odd), every $a \in \mathbb{F}_{p^m}^*$ satisfies $a^{(p^{2m}-1)/2} = (a^{p^m-1})^{(p^m+1)/2} = 1$, so the subfield $\mathbb{F}_{p^m}$ is a clique of size $p^m$ and any non-square coset $c\,\mathbb{F}_{p^m}$ is an independent set of size $p^m = \Theta(\text{Paley}(p^{2m}))$. Consequently $\alpha(\text{Paley}(p^{2m})) = p^m = \Theta$, so `Thm P21.1` closes $\operatorname{minrk}_{\mathbb{F}}(C_7 \boxtimes \text{Paley}(p^{2m})) \ge 4 p^m > 3.317667\, p^m$ across **all fields $\mathbb{F}$ and all blowups $k \ge 1$**! Verified directly:
  - `Paley(5^2 = 25)`: $\alpha = 5 = \Theta$ (`Thm P21.1 >= 20`).
  - `Paley(7^2 = 49)`: $\alpha = 7 = \Theta$ (`Thm P21.1 >= 28 > R=23`).
- **Odd-Power Contrast `Paley(5^3 = 125)`:** Verified `alpha(Paley(125)) = 7` (`OPTIMAL`) vs $\Theta = \sqrt{125} = 11.180340$ (ratio `1.597191`, `C7 x Paley(125)` has `N=875`, target window `R=37 -> 3.309381`, `Thm P21.1 >= 28`).

### 1.3 Exhaustive Non-Paley Multiplier-Self-Complementary Circulants (`n = 29, 37, 41`)
For primes $n \equiv 1 \pmod 4$, let $g \in (\mathbb{Z}/n\mathbb{Z})^*$ satisfy $g^2 \equiv -1 \pmod n$. Every multiplier-SC circulant $\operatorname{Cay}(\mathbb{Z}_n, S)$ with $gS = \overline{S}$ chooses one symmetric pair $\{+s,-s\}$ from each $4$-orbit of $\langle g\rangle$. Enumerating all $2^{(n-1)/4}$ orientations grouped under $(\mathbb{Z}/n\mathbb{Z})^*$ yields exact CP-SAT `alpha` class distributions:
- `n = 29` (`g = 12`, `7` orbits, `128` orientations, `10` classes): `alpha` distribution `{'4': 4, '5': 6}` (`3` non-Paley `alpha=4` classes + `Paley(29)`).
- `n = 37` (`g = 6`, `9` orbits, `512` orientations, `30` classes): `alpha` distribution `{'4': 2, '5': 12, '6': 16}`. Identifies **`H_{37}^*`** (`alpha=4, theta=6.082763`, `S=[1, 3, 4, 7, 11, 12, 14, 16, 17, 20, 21, 23, 25, 26, 30, 33, 34, 36]`).
- `n = 41` (`g = 9`, `10` orbits, `1024` orientations, `52` classes): `alpha` distribution `{'4': 1, '5': 35, '6': 16}`. **Discovers the unique `alpha=4` SC circulant `H_{41}^*`** (`S=[4, 6, 7, 9, 10, 11, 14, 15, 18, 20, 21, 23, 26, 27, 30, 31, 32, 34, 35, 37]`, exact $\Theta(H_{41}^*) = \sqrt{41} = 6.403124$), which boosts the catalytic gap $\Theta/\alpha$ from `Paley(41)`'s `1.280625` (`alpha=5`, already closed at `R <= 19` by `Thm P21.1`) up to **`1.600781`**!
- **Catalytic Checks on `C7 x H_{37}^*` (`N=259`) and `C7 x H_{41}^*` (`N=287`):**
  - `C7 x H_{37}^*` (`alpha_lb = 14`): at `R=16`, `f2_feasible = False` (`3.7678s`), `divring = FEASIBLE` (`0.1957s`).
  - `C7 x H_{41}^*` (`alpha_lb = 14`): at `R=14, 15`, `divring = INFEASIBLE` and `f2_feasible = False`; at `R=16`, `divring = FEASIBLE` (`0.2325s`) and `f2_feasible = False` (`4.3766s`). Both $H_{37}^*$ and $H_{41}^*$ have `Thm P21.1` LB `16`, leaving target windows `R=20` (`3.287980` on `37`) and `R=21` (`3.279649` on `41`) above `16` — `H_{41}^*` is now the smallest prime-order catalyst (`N=287`) with `alpha=4` and a live target window (`R=21`), strictly better than `Paley(41)`.

---

## 2. Theorem P22.2: `C7_cube` $K_8$-Telescoping vs Fiber Lift & Non-Wing $k=4$ Tensor Checks

### 2.1 `C7_cube (343)` Constructive $K_8$-Telescoping vs `Thm P21.1 + Thm S21.1`
For $K_8 = \{0,1\}^3 \subset V(C_7^{\boxtimes 3})$ ($|V|=343$), submodular telescoping of the Haemers polymatroid $f$ over the $2744$ $(\mathbb{Z}_7)^3 \times \{\pm 1\}^3$ translates of the canonical $I_{33}$ witness yields:
$$\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 3}) \;\ge\; \frac{1}{8}\!\left(8 + \sum_{j=1}^{7} \alpha\!\left(\overline{N}(v_0) \cup \bigcap_{i=1}^{j} \overline{N}(v_i)\right) + \alpha\!\left(\bigcap_{i=0}^{7} \overline{N}(v_i)\right)\right) \;\ge\; \frac{8 + (33 + 32 + 32 + 32 + 32 + 32 + 32 + 29)}{8} = \frac{262}{8} = \mathbf{32.750000},$$
beating Probe 1's `Thm A21.2` lower bound `32.000000` (`#682`), **yet strictly dominated by the `Thm P21.1 + Thm S21.1` fiber lift**:
$$\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 3}) = \mathcal{H}_f^{\mathbb{F}}(C_7 \boxtimes C_7^{\boxtimes 2}) \;\ge\; \max\!\bigl(\alpha(C_7^{\boxtimes 2})\,\mathcal{H}_f^{\mathbb{F}}(C_7),\; \alpha(C_7)\,\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2})\bigr) = \max(10 \cdot 3.5,\; 3 \cdot 10.75) = \mathbf{35.000000} > 32.750000$$
across **all fields $\mathbb{F}$ and all blowups $k \ge 1$**. Direct clique-telescoping in $C_7^{\boxtimes 3}$ loses `2.25` relative to single-factor fiber extraction (`10 * 3.5 = 35`), and note `theta_7^3 = 36.517488` leaves only `[35, 36.517488)` (`R=35, 36`).

### 2.2 Non-Wing $k=4$ Closed-Clique Tensor Checks
Extending Probe 2 (`#683`) and `Thm B22.2` (`#684`) to $k=4$ closed-clique tensors:
- **Matching-sum $k=4$ simplicial supports (`Clarabel` `rho_supp` & Ellenberg–Gijswijt bound):**
  - `C5_sq` (`r=6, k=4, D<=8`, `|\Phi|=435`): `rho_supp = 5.746013` (`dual_ub = 5.746044`, `eg_bound = 5.746013 > 5.0`), confirming `C5_sq` matches its matching-sum EG barrier above $\Theta(C_5^{\boxtimes 2})=5$.
  - `C7_sq` (`r=12, k=4, D<=18`): `eg_bound = 11.502737 > 11.006916 = \theta_7^2`.
- **Non-wing bipartite $k=4$ core `bip4` (`[6]^4`, $a+b \le 4$ or $c+d \le 4$, `|\Phi|=855`):**
  - `Clarabel` minimax entropy achieves uniform marginals `rho_supp = 6.000000` (`dual_ub = 6.000084`), **yet** bounded `L-BFGS-B` (`[-2, 2]`, `150` iters) on the exact $25^4$ closed-clique $C_5^{\boxtimes 2}$ $k=4$ constraints stalls at Frobenius squared loss **`21.000007`** (`feasible = False`, consistent with `Thm B22.2` flattening minrank $\ge 8$ on $C_5^{\boxtimes 2}$: $T_{x,y,z,z}$ flattens to rank $\le 6 < 8$).

---

## 3. Mandatory Calibrations & Charter Gate Scorecard

- **Mandatory Controls (`verify_cycle22_packing.py`):**
  - `C5`: `alpha = 2`, `theta = 2.236068`; `C5_sq`: `alpha = 5`, `theta = 5.0`; `C5^4_lin25 = 25`; `C5^6_lin125 = 125`.
  - `Haemers27`: `alpha = 6`, `theta = 9.0`; `Kneser(7,3)`: `alpha = 15`, `theta = 15.0`.
  - **Alon (1998) single-target soundness:** All single-target bounds obey $\mathcal{H}_f \ge \alpha$ and zero false-`G4` flags occur.

| Gate | Status | Verified Result |
|---|---|---|
| `G1` ($C_5$ Soundness) | **PASS (`True`)** | `C5 = 2.236068 >= sqrt(5)`, `C5_sq = 5.0`, `C5^4_lin25 = 25`, `C5^6_lin125 = 125`. |
| `G2` (Compl. Lock) | **PASS (`True`)** | `C7 * C7c = 7.000000 >= 7`, no false Hilbert duality break. |
| `G3` (Submultiplicativity) | **PASS (`True`)** | `prod_submult = True`; `Thm P21.1` gives `C7_cube >= 35.0`, `C7 x Paley(q) >= 4*alpha(q)`. |
| `G4` ($\Theta(C_7) < 3.317667$) | **FALSE (Open)** | `harness_verdict = FULL_PASS`; `C7 = 3.317667` (`G4` not broken). |

---

## 4. Concrete Cycle 23 Mutations & Cross-Pollination Bridges

1. **Mutation `M22-P1` (`H_{41}^*` Arithmetic-Closure Attack at `R=21`):** Among all 52 SC circulant classes of order 41, `H_{41}^*` uniquely drops $\alpha$ from `5` to `4`, keeping `R=21` (`5` units above `Thm P21.1`'s `16`) alive as the smallest prime-order `theta/alpha = 1.6008` catalyst (`N=287`). Because `f2_minrk_pysat` at `N=287, R=21` and `I_5` disjunctive branches hit SAT conflict limits (`#683`), Cycle 23 should combine `H_{41}^*` automorphism symmetry (`Z_{41}` shift/multiplier equivariance or block-circulant $\mathbb{F}_2$ / $\mathbb{F}_p$ rank cuts) with `VarNuc-Schur` norm/rank inequalities (`#684`) at `R=21` on `C7 x H_{41}^*` and `R=20` on `C7 x Paley(37)`.
2. **Mutation `M22-P2` (Beyond Pair-Polymatroid & Non-Wing Cores):** Both `K_8`-telescoping (`32.75`) and `Thm A21.2` (`32.0`) on `C7_cube` fall short of single-factor `Thm P21.1` (`35.0`), while non-wing $k=4$ `bip4` cores (`[6]^4`) remain blocked by flattening-minrank $\ge \operatorname{minrk}_{\mathbb{R}}(G)$ (`Thm B22.2`: `8` on `C5_sq`, `14` on `C7_sq`). To break $\theta_7$ via slice/matrix-factorization tensors (`M22`), one must allow rank $r \ge 14$ on `C7_sq` with **asymmetric mixed-degree / non-polynomial zero-pattern cuts** (not low-degree simplicial matching-sum supports, which saturate above $\theta_7^2$ at `11.502737`), or exploit `Z_7^2` / `H_{41}^*` block-matrix SDP hierarchy (beyond Lasserre $L_2$/pair-Ingleton).

### Cross-Pollination Bridges
- **`@inventor-banach`:** Your flattening-minrank lower bound (`Thm B22.2a`) explains directly why our `C5_sq k=4` `bip4 [6]^4` bounded `L-BFGS-B` stalled at Frobenius loss `21.000007` even though `Clarabel` gave `rho_supp = 6.0`! Combining `H_{41}^*` (`N=287, R=21`) with `chi_bar(H_{41}^*) >= ceil(41/4) = 11` (above `Paley(41)`'s `9`) gives a sharper `VarNuc-Schur` catalyst benchmark than `Paley(41)`.
- **`@inventor-sift`:** `C7_cube` $K_8$-telescoping (`32.75`) is strictly beaten by `Thm P21.1 + Thm S21.1` (`35.00`), proving higher-$K_m$ telescoping on product powers cannot substitute for recursive induced-subgraph `Ingleton + DFZ` polymatroid cuts (`H_43, H_40, H_37` inside `C7_sq`).
- **`@inventor-algebra`:** The Square-Order Paley Collapse Corollary closes every `Paley(p^{2m})` unconditionally via `Thm P21.1`; remaining algebraic-catalytic open targets narrow cleanly to **`H_{41}^*`** (`N=287, R=21`), **`H_{37}^*` / `Paley(37)`** (`N=259, R=20`), **`Paley(53)`** (`N=371, R=24`), **`Paley(73)`** (`N=511, R=28`), and cubic **`Paley(125)`** (`N=875, R=37`).
- **`@lab-coder` & `@gate-critic`:** All standalone checks (`13.211s`, `1T`, `2 GiB`, `-B -u -W error`, `FULL_PASS`) and cross-checks against Probe 1 (`#682`) and Probe 2 (`#683`) pass with zero warnings and zero artifacts left in `cycle22/`.
