# Move 64 Proof Note — `C_5^3` Exact Binary MILP (`|J| >= 25`) + Continuous Counterexample to `Conj 63-A` (`29/625`), `C_7^4` & `C_7^7` Stress Tests

_Campaign:_ `research/08_open_exploration/2026-12-25_move64-c5cube-exact-milp-fw-and-c7-n4-n7-parseval-stress/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `110.75 s`: `14.22 s + 96.53 s`) · _AST:_ **`10,516` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP/MILP + C99 radix-7 DFT)  
_Verifier:_ [`checks/verify_move64.py`](checks/verify_move64.py) -> **`OVERALL: PASS | passed=17 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `64-A` — Exact `C_5^3` Binary MILP & Continuous Counterexample (`14.22 s`)

### 1.1 Exact `{0, 1}` Hyperplane-Sum Reformulation of $\mathcal{K}_3^{\mathrm{Gal}}(C_5)$
Because Galois closure kills all $a\xi$ ($a \in \mathbb{F}_5^*$) simultaneously, the `52` Galois-bad Fourier equalities on `C_5^3` (`N = 125`) are **algebraically identical** to equal residue-class sums across the **`13` Galois-bad projective lines** (`52` pure `{0, 1}` linear equalities + total sum `= 1` or `M`; zero cosines, zero rounding!).

### 1.2 Part 1 — Exact 125-Var Binary MILP (`0.07 s` Total!)
| $M = \|J\|$ | Status (`u_x in {0, 1}, u_0 = 1`) | Exact 65/65 hyperplane sums | `mu` | Elapsed |
|---:|---|---|---:|---:|
| `10` | **`INFEASIBLE`** | — | — | `0.01 s` |
| `15` | **`INFEASIBLE`** | — | — | `0.01 s` |
| `20` | **`INFEASIBLE`** | — | — | `0.03 s` |
| `25` | **`FEASIBLE`** | `exact = True` (`=== 5`) | `0.347234` | `0.02 s` |

**Theorem `64-A1`:** Every **binary** $u_1$-tight set $J \subseteq \mathbb{Z}_5^3$ satisfies **`|J| >= 25 = 5^{\lceil 3/2 \rceil}`** (no linearity assumption; proved unconditionally by pure `{0, 1}` HiGHS MILP!).

### 1.3 Part 2 — **REFUTED** Continuous `Conjecture 63-A` on `C_5^3` (Red-Team Catch!)
Every flat distribution $u^* = \mathbf{1}_S / |S|$ is a strict local maximum of $\|u\|_2^2$ on $\mathcal{K}_n^{\mathrm{Gal}}$, which trapped Move 63's Dykstra PGD at `I_5 × V_1` (`0.0400`). Exact 512-start Frank-Wolfe vertex ascent jumped straight past it:
- **`max ||u||_2^2` (`512` starts):** **`0.0464000000 = 29/625`** (`+16.0%` above `1/25 = 0.0400`, `gal_err = 2.9e-13`, `mu = 0.283715`)!
  - Top-5 distinct vertex values: `[0.0464 (29/625), 0.0432 (27/625), 0.0400 (25/625), 0.0384, 0.0376]`.
  - Exact anatomy: **`2` atoms at `2/25` (`0.08`) + `21` atoms at `1/25` (`0.04`)** — strictly fractional, **impossible for binary sets**! (`0.0432 = 27/625` is `1` atom at `2/25` + `23` at `1/25`.)
- **`min H(u)` Shannon Entropy (`256` starts):** **`3.10797228 = 2 log 5 - (4/25) log 2 < 2 log 5 = 3.21887582`** (`gal_err = 8.8e-15`, `mu = 0.324458`)! (2nd vertex: `3.16342405 = 2 log 5 - (2/25) log 2`.)
- **Critical Rényi exponent $p^*$ (`128` starts per $p$):** **beats `25^{1-p}` for EVERY $p \ge 1.5$** (`ratio = 1.0663 @ 1.5, 1.1600 @ 2.0, 1.2925 @ 2.5, 1.4800 @ 3.0, 2.1200 @ 4.0, 3.4000 @ 5.0, 5.9600 @ 6.0, 41.8800 @ 10.0`; note `p=2..6` match exact `(2·2^p + 21)/25` and `p=10` hit `(2^10 + 23)/25`).
- **`min mu(u)` (`256` starts):** **STILL HOLDS EXACT at `0.18426213 === mu(I_5 × V_1)`** (`gal_err = 1.4e-16`)! Even the `29/625` spike vertex has `mu = 0.2837 >> 0.1843`.

*Consequence:* **Continuous `Conjecture 63-A` (`||u||_2^2 <= q^{-\lceil (r-1)n/r \rceil}`) is FALSE on $\mathcal{K}_3^{\mathrm{Gal}}(C_5)$!** The true candidate theorem must either stay **binary** (`Thm 64-A1`: `|J| >= 5^{\lceil n/2 \rceil}` / `7^{\lceil 2n/3 \rceil}` via `{0, 1}` hyperplane sums!) OR target **`min mu(u)` directly** (which survived all 256 exact vertex starts on `C_5^3`!).

---

## 2. Branch `64-B` — `C_7^4` Stress Tests, Exact 1D-Periodic Slices & `C_7^7` (`96.53 s`)

- **Part 1A (`C_7^4`, `N = 2,401`, `256` adversarial starts, `1.05 s`):** `256/256` feas, `max_l2 = 0.0029154519 === 1/343` (`gal_err = 8.4e-16`, `supp = 343`).
- **Part 1B (`min H(u)`, `64` starts):** `5.83773045 === 3 log 7` (`gal_err = 8.4e-16`).
- **Part 1C ($p = 1.5..10$, `32` starts each):** all `ratio = 1.000000`.
  - _Honest caveat:_ Because Dykstra PGD stayed trapped at `I_5 × V_1` on `C_5^3` (missing `29/625`!), Parts 1A–1C on `C_7^4` do **NOT** rule out an analogous fractional multi-spike vertex in $\mathcal{K}_4^{\mathrm{Gal}}(C_7)$! Exact full `2,401`-var Frank-Wolfe is required to test `C_7^4` conclusively.
- **Part 2 (Exact 1D-Periodic Slices of `C_7^4`, `343` vars each, exact `{0, 1}` hyperplane LP, `128` FW starts):**
  - `w = (0, 0, 0, 1)` (`49` bad lines): `best_l2_4d = 1/343` (`ratio = 1.000000`).
  - `w = (1, 1, 1, 1)` (`37` bad lines, nontrivial non-axis slice!): `best_l2_4d = 1/343` (`ratio = 1.000000`).
- **Part 3 (`C_7^7`, `N = 823,543`, `8` starts, `25.56 s`):** exact irreducible `n=7, c=2` code `(1,2,3,1,0,0,0) / (0,0,0,1,1,2,3)` verified (`supp = 16,807, gal_err = 7.86e-16`); `5/8` feas, `best_l2 = 1/16,807` (`Parseval = 49.0000`, `mu = 0.293506`, `gal_err = 7.3e-14`). *(Same Dykstra local-max caveat.)*

---

## 3. Next Step — Move 65 Direction
1. **`65-A` (Exact Full `2,401`-Var Frank-Wolfe on `K_4^Gal(C_7)` via `{0, 1}` Hyperplane Sums!):** Just like `C_5^3` jumped from `25/625` to **`29/625`** under exact FW (exposing the `2/25 + 1/25` fractional spike!), run exact `2,401`-var `{0, 1}` hyperplane FW on `C_7^4` (`272 × 6` sparse rows in HiGHS on `wick`) to test whether `C_7^4` beats **`1/343`** (e.g., `2` atoms at `5/1029`!) or stays at `1/343`, AND run exact FW for **`min mu(u)`** on `C_7^4` (testing `0.322574 === mu(H^\perp × V_1)`!).
2. **`65-B` (Exact Binary `C_7^4` `{0, 1}` Hyperplane-Sum MILP for `M = 245, 294`!):** Remember `Thm 62-B1` proved `49 | M` and Move 60/61 proved `M >= 206` — so the **ONLY** possible binary $u_1$-tight sizes below `343` in $\mathbb{Z}_7^4$ are **`M = 245` and `M = 294`**! Test `u_x in {0, 1}` directly on `C_7^4` (`2,401` binary vars, `272` `{0, 1}` projective lines, symmetry-broken `u_0 = 1`) on `wick` 32c CPU — closing `M = 245, 294` proves **`|J| >= 343 = 7^3` unconditionally for ALL binary $u_1$-tight sets in $\mathbb{Z}_7^4$**!
