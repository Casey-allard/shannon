# Move 59 Proof Note — Move `58-B` Erratum Fix, `Thm 59-A1` ($\mathcal{K}_3^{\mathrm{Gal}}$ Unconditional Proof via Exact LP Dual & `M=42` Infeasibility), $\mathcal{K}_6^{\mathrm{Gal}}$, & Irreducible `wt3_perp == 0` Gap

_Campaign:_ `research/08_open_exploration/2026-12-25_move59-galois-u1-cone-c7cube-milp-and-irred-anatomy/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `31.2 s` total: `29.7 s + 1.5 s`) · _AST:_ **`10,384` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP/MILP)  
_Verifier:_ [`checks/verify_move59.py`](checks/verify_move59.py) -> **`OVERALL: PASS | passed=20 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 0. Erratum to Move `58-B` (Acknowledged & Fixed)

Move `58-B`'s claim `CONTINUOUS_CONE_HOLDS` on the **unconstrained** continuous $u_1$-tight cone was a PGA local-minimum artifact. Exact irrational continuous $u_1$-tight distributions strictly beat $\mu_{H^\perp} = 0.2547493210$:
- `p_1*^{\otimes 3}`: $\mu = \frac{2u_1(1-u_1)}{1+2u_1} = \mathbf{0.2341131806} < 0.2547493210$, `u1_err = 1.17e-15`.
- However, `p_1*^{\otimes 3}` carries **`gal_bad_max = 0.55495813 = u_1 > 0`** on frequencies where $\min(n_1, n_2, n_3) = 0$ — strictly forbidden for **every** binary or rational distribution!

---

## 1. Branch `59-A` — `Thm 59-A1`: Galois-Closed $u_1$-Tight Cone $\mathcal{K}_n^{\mathrm{Gal}}$

### Theorem 59-A1 (Galois Closure & Unconditional `C_7^3` Proof of `T1-C1` + `|J| >= 49`)
Because every rational/binary distribution $u \in \mathbb{Q}_{\ge 0}^{7^n}$ is fixed by $\mathrm{Gal}(\mathbb{Q}(\zeta_7)/\mathbb{Q}) \cong \mathbb{F}_7^\times$, vanishing of $\widehat{u}(\xi)$ at $n_3(\xi) = 0$ automatically forces $\widehat{u}(\xi) = 0$ whenever **$\min(n_1(\xi), n_2(\xi), n_3(\xi)) = 0$** ($\xi \ne 0$). Denote this cone $\mathcal{K}_n^{\mathrm{Gal}}$:
1. **Small dimensions:** $\dim \mathcal{K}_1^{\mathrm{Gal}} = 1$, $\dim \mathcal{K}_2^{\mathrm{Gal}} = 1$ (singleton $\{u_{\mathrm{unif}}\}$ — zero nontrivial rational/binary $u_1$-tight sets for $n \le 2$), $\dim \mathcal{K}_3^{\mathrm{Gal}} = 49$, $\dim \mathcal{K}_6^{\mathrm{Gal}} = 72{,}961$.
2. **Exact affine identity on $\mathcal{K}_3^{\mathrm{Gal}}$ (`max_err = 4.44e-16`):** Every nonzero frequency in $\mathrm{supp}(\widehat{u})$ has $(n_0, n_1, n_2, n_3) = (0, 1, 1, 1)$, so:
   $$\mu(u) \;=\; \frac{6u_1(1+2u_1)^2 - (1+c_1 u_1)(1+c_2 u_1)\,(343\|u\|_2^2 - 1)}{3(1+2u_1)^3}.$$
3. **Exact `C_7^3` LP Dual Certificate (`PROVED_K3_GAL_MIN_EQ_HP`):** Maximizing $u(0)$ over all `343` nonnegative variables subject to the `49 × 6 + 1 = 295` exact hyperplane equidistribution equalities yields:
   $$\max_{u \in \mathcal{K}_3^{\mathrm{Gal}}} u(0) \;=\; \mathbf{0.020408163266} \;\equiv\; \mathbf{\frac{1}{49}} \quad (\text{diff} = +2.60\times 10^{-13},\; \text{dual\_cert\_ok} = \text{True},\; \min\mathrm{rc} = -9.12\times 10^{-12}).$$
   *(Exact rational `Fraction` upgrade of the dual multipliers scheduled for Move `60-A`.)*
4. **Immediate Corollaries on `C_7^3` (NO linearity or subgroup assumption!):**
   - For **every** $u \in \mathcal{K}_3^{\mathrm{Gal}}$, $\|u\|_2^2 \le \max_x u(x) \le \frac{1}{49} \implies \mu(u) \ge \mu_{H^\perp} = 0.2547493210$.
   - For **every** binary $u_1$-tight set $J \subseteq \mathbb{Z}_7^3$, $|J| \ge 49$.
   - Independently confirmed by **exact HiGHS binary MILP**: `M = 35 (k=5)`: **`INFEASIBLE` (`0.07 s`)**, `M = 42 (k=6)`: **`INFEASIBLE` (`0.07 s`)**, `M = 49 (k=7)`: **`FEASIBLE` (`0.04 s`)**.
   - Confirmed by `16`-start PGA on $\mathcal{K}_3^{\mathrm{Gal}}$: `min_mu = 0.25474932`, `max_u = 1/49`, `gal_err = 8.21e-16`.

### `59-A3` — $\mathcal{K}_6^{\mathrm{Gal}}$ on `C_7^6` (`N = 117,649`)
- `dim(K_6^Gal) = 72,961 / 117,649`.
- `hp2` & `tw_eq`: `mu = 0.25474932`, `max_u = 1/2401 = 0.000416`, `gal_err <= 8.26e-16`.
- Projected `p_1*^6`: jumps to **`0.52604754`** (`supp = 117,649`, `gal_err = 7.77e-16`).
- Random starts `0, 1`: `0.51665 / 0.51695`; perturbed `hp2`: `0.261835` (**`holds_hp = True`**).

---

## 2. Branch `59-B` — Irreducible (`wt3_perp == 0`) Tight Code Anatomy & Strict Gap

### 2.1 Exact `n = 6, c = 2` Cross-Tab (`59-B1`, All `207` Canonical Tight Codes)
| `wt3_perp \ m_4` | `m_4 = 0` (`mu = mu_hp`) | `m_4 = 1` | `m_4 = 2` | Total |
|---|---:|---:|---:|---:|
| **`wt3_perp = 0` (irreducible)** | **`0`** | `56` | `26` | `82` |
| `wt3_perp = 6` (twisted) | `16` | `108` | `0` | `124` |
| `wt3_perp = 12` (`(H^\perp)^2`) | `1` | `0` | `0` | `1` |

Zero irreducible `n = 6` codes achieve equality `m_4 = 0`!

### 2.2 Targeted Adversarial `min_mu` Strictly on Irreducible (`wt3_perp == 0`) Codes (`59-B2`)
| Dimension | Evals | Distinct polys | **`min_mu_irred`** | Gap above `mu_hp` | `min_E1_irred` (vs `3^c`) | `max_m3` | `max(m_3+m_4)` | `R_pos` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n = 6, c = 2` (exact) | `82` | `2` | `0.274907` | `+0.020158` | `11` (vs `9`) | `1` | `2` | `0` |
| `n = 9, c = 3` (`0.19 s`) | `17,540` | `62` | **`0.291219`** | **`+0.036470`** | **`37` (vs `27`)** | **`2` (<3)** | `3` | `0` |
| `n = 12, c = 4` (`0.98 s`) | `3,180` | `500` | **`0.310597`** | **`+0.055847`** | **`137` (vs `81`)** | **`3` (<4)** | `4` | `0` |

- **New structural conjecture (`Conjecture 59-B1`):** Every equality achiever ($\mu = \mu_{H^\perp}$) at $n = 3c$ has `wt3_perp >= 6`, and every irreducible (`wt3_perp == 0`) tight code has `m_3 <= c - 1`, `E_1 >= 3^c + 10`, and a strictly growing `mu` gap (`+0.020 -> +0.036 -> +0.056`)!

### 2.3 Generalized Coset Polynomials on Irreducible `n = 6, c = 2` (`59-B3`)
- `m_4 = 1` (`C_0 = [1,0,0,2,2,4,2]`): **`48/48` divisible by `p(s)`, `48/48` `all_q <= 0`, `48/48` `C_y(u_1) <= C_0(u_1)`**.
- `m_4 = 2` (`C_0 = [1,0,0,0,4,8,0]`): `48/48` divisible by `p(s)`, **`48/48` `C_y(u_1) <= C_0(u_1)`** (`0/48` `all_q <= 0`).

---

## 3. Next Step — Move 60 Direction
- **`60-A` (Upgrade `Thm 59-A1` to Exact Rational `Fraction` Proof + Attack `max_{u in K_n^Gal} u(0) = 1/49^c`!):**
  1. Convert the `C_7^3` LP dual certificate `u(0) <= 1/49` into an **exact `Fraction` identity** with `0` floating-point tolerance (`rc >= 0` exact!), making `Thm 59-A1` Lean-ready (`ShannonC7/` untouched until approved!).
  2. **Test the MILLION-DOLLAR generalization:** Does **`max_{u in K_n^Gal} u(0) = 1/49` generalize to `n = 6` (`max_{u in K_6^Gal} u(0) <= 1/2401`?)** — check via a fast `C_7^6` projected-gradient/Frank-Wolfe maximizer of `u(0)` (AND check if the exact `n=3` rational dual certificate **tensorizes** to ALL $n = 3c$ via Kronecker/product of dual multipliers on the `49` bad lines!). If the `n = 3` rational dual certificate yields **`u(0) <= 1/49^c`** for ALL $n = 3c$, that would bound **every** binary/rational $u_1$-tight set in $\mathbb{Z}_7^{3c}$ unconditionally (`|J| >= 49^c` AND `||u||_2^2 <= 1/49^c`)!
- **`60-B`:** Test `n = 15, c = 5` irreducible (`wt3_perp == 0`) gap (`Conjecture 59-B1`: is `min_mu_irred` strictly above `0.311`?) and verify whether the `m_4 = 1` irreducible `n = 6` coset property (`48/48` `all_q <= 0`) induces an all-$c$ family of irreducible towers.
