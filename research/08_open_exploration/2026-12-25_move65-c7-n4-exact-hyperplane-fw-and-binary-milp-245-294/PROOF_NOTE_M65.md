# Move 65 Proof Note — Symmetry-Reduced Exact Frank-Wolfe on `C_7^4` (`F_7^*`, `Z_2^4`, `D_4`) & Binary MILP Dense-Root Wall (`M = 245, 294`)

_Campaign:_ `research/08_open_exploration/2026-12-25_move65-c7-n4-exact-hyperplane-fw-and-binary-milp-245-294/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m65a: 576.88 s`, `m65b: 280.68 s` honest `TIME_LIMIT_1`) · _AST:_ **`10,798` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP/MILP + C99 4D radix-7 DFT)  
_Verifier:_ [`checks/verify_move65.py`](checks/verify_move65.py) -> **`OVERALL: PASS | passed=18 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `65-A` — Exact Symmetry-Reduced Frank-Wolfe (`576.88 s`)

### 1.1 Part 0 — `C_5^3` `29/625` Vertex Anatomy & Symmetry Diagnostic
- Re-extracted `max_l2 = 0.0464 = 29/625` (`2` atoms at `2/25`: `[[1, 2, 0], [2, 2, 3]]` with Lee difference **`[1, 0, 2]`**, Galois-good!; `21` atoms at `1/25`).
- Symmetry-reduced exact FW on `C_5^3`:
  - **`Z_2` inversion (`u(-x) = u(x)`):** **catches `0.0464 = 29/625`!** (because `p_1, -p_1` can both carry `2/25`).
  - **`F_5^*` scalar action:** `0.0400` (`I_5 × V_1`).
  - **`Z_2^3` sign-flip action:** `0.022689`.

### 1.2 Part 1 — Exact Rigidity of `H^\perp × V_1` in $\mathcal{K}_4^{\mathrm{Gal}}(C_7)$
Restricting $\mathcal{K}_4^{\mathrm{Gal}}(C_7)$ to $\mathrm{supp}(u) \subseteq H^\perp \times V_1$ (`343` vars, `1,633` rows) forces:
$$\min u(0) \;=\; \max u(0) \;=\; \mathbf{0.0029154519} \;=\; \frac{1}{343} \qquad (\text{`u0\_pinned\_exact: True`}).$$

### 1.3 Part 2 — Exact Frank-Wolfe Across 3 Exact Sub-Polytopes of $\mathcal{K}_4^{\mathrm{Gal}}(C_7)$
Every sub-polytope preserves `K_4^Gal`, reproduces exact `max u(0) === 5/1029`, and passes independent C99 4D radix-7 DFT verification (`gal_err <= 3.9e-11`). Each ran `128` starts for `max ||u||_2^2` and `64` starts for `min mu(u)`:

| Sub-polytope | Orbits | Rows | `max u(0)` | `max \|\|u\|\|_2^2` | Ratio vs `1/343` | `l2` `gal_err` | `min mu(u)` | `mu` `gal_err` | Elapsed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`F_7^*` scalar** (ord `6`) | `401` | `273` | `5/1029` | **`0.00291545`** | **`1.00000`** | `3.9e-11` | **`0.32257388`** | `1.3e-12` | `69.36 s` |
| **`Z_2^4` sign-flip** (ord `16`) | `256` | `196` | `5/1029` | `0.00098917` | `0.33929` | `3.5e-12` | `0.47517913` | `5.2e-12` | `49.47 s` |
| **`D_4` dihedral** (ord `8`) | `406` | `319` | `5/1029` | `0.00096475` | `0.33091` | `1.8e-14` | `0.49183034` | `2.5e-13` | `456.86 s` |

- **Verdicts:** **`C7_N4_SYM_FW_HOLDS_1_343`** · **`C7_N4_SYM_FW_MU_HOLDS_HPV1`** (`0.32257388 === mu(H^\perp × V_1)` exact!).
- _Honest caveat:_ Because `Z_2` (not `F_5^*` or `Z_2^3`) was the symmetry that caught `29/625` on `C_5^3`, testing **`Z_2` inversion on `C_7^4`** (`1,201` vars) or a fast non-HiGHS exact solver remains open for fully ruling out a `Z_2`-symmetric fractional spike on `C_7^4`.

---

## 2. Branch `65-B` — Exact Binary MILP Wall Receipt (`HIGHS_MILP_DENSE_ROOT_LP_WALL`)

Even after lossless deduplication (dropping the `40` wt-`<=2` projective lines implied by the `294` exact 2D-marginal equalities), the constraint matrix has **`1,687 × 2,401`, `nnz = 494,263` (`12.2%` dense)** (and `Z_2`-symmetric: `1,223 × 1,201`, `nnz = 294,095`), stalling HiGHS's simplex root LP:
- `full M = 343` (`30 s` limit): `TIME_LIMIT_1` (`31.65 s`)
- `full M = 245` (`90 s` limit): `TIME_LIMIT_1` (`90.12 s`)
- `full M = 294` (`90 s` limit): `TIME_LIMIT_1` (`90.04 s`)
- `Z_2-sym M = 245` (`u_0 = 1`, `30 s`): `TIME_LIMIT_1` (`37.81 s`)
- `Z_2-sym M = 294` (`u_0 = 0`, `30 s`): `TIME_LIMIT_1` (`31.06 s`)

*(Recorded honestly in [`m65b_out.json`](m65b_out.json); `M = 245, 294` remain open — HiGHS dense-root LP is simply the wrong solver for `294`-cardinality + `232`-line exact binary packing!)*

---

## 3. Next Step — Move 66 Direction
Switch from HiGHS MILP (blocked by the `494k`-nnz root LP) to a **native C99 32-core `uint64_t` bitwise / exact-cover / cardinality-propagation solver** on `wick` for **`C_7^4` `M = 245, 294`**, using ONLY the `294` sparse 2D-marginal equalities (`sum = 5` or `6` per 49-pt slice) during search + checking the `232` projective lines via incremental mod-7 counters (`O(1)` per bit flip, zero matrix products, zero LP!). Also run a fast **exact `256`-start `Z_2`-reduced `C_5^3` `min_mu` proof check** / **`C_7^4` `F_7^*` `L^p`** exponent scan!
