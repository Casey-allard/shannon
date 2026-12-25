# Move 53 Proof Note — Convocation 13 Contradiction Proof Falsifiers (`M53-1..5`)

_Campaign:_ `research/08_open_exploration/2026-12-25_move53-hperp-t1c1-dft6-carving-nonprod-cov/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`) · _AST:_ **`21,609` nodes / `0` violations** across all 3 `.py` files (zero conic solvers)  
_Verifier:_ [`checks/verify_move53.py`](checks/verify_move53.py) -> **`OVERALL: PASS | passed=43 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Binary `PASS` / `KILL` Scorecard Across `M53-1..5`

| ID | Task | Verdict | Exact Verified Receipt |
| :-: | :--- | :---: | :--- |
| **`M53-1`** | `H^\perp`-seeded `M-T4-1a-BIN` + **`Conjecture T1-C1`** GF(7) `d_{Lee_inf}(L^\perp)=3` search + nonlinear `u_1`-tight | **`PASS`** (`T1-C1` survives) | **`0` counterexamples** across exhaustive `codim=1` (`n=3..9`), exhaustive `codim=2` (`n=4..7`, `142,480` canonical multisets, `5,454` tight), `2,230,000` guided/random `codim=2..4` (`n=5..10`, `27,414` tight), & `605` nonlinear fiber-twisted `u_1`-tight sets (`C_7^{4..6}`). Exact `KF_chiral × V_1 = 0.018400 @ 0.650`, `kappa_bin = 5.91395`. `H^\perp` beats `m52a` on `18/18` pts at `0.580`. |
| **`M53-2`** | Fixed 6-class radix-7 DFT + `L^2`-to-$V_Q$ + `R_I` + `Y_Lov`/`S_{0.5}` | **SPLIT:** `S_2` & `S_{0.5}` **`PASS`** · unweighted `dist_{L^2}(1_I,V_Q)^2/M` **`KILL`** | Exact `C_5` controls (`I_5`, `p=1 KF_ch`, `p=1 I_3^{ch}`): `S_1+S_2 <= 5.5e-33`, `distL2/M = 0`, `VarY = 0`, `S05 = 0`. `S_2/(S_1+S_2) in [0.814, 0.909]` (`C_7^8: 0.881`). Unweighted `distL2/M` decays steeply `0.0672 -> 0.0662 -> 0.0586 -> 0.0449 -> 0.0204 -> 0.0120` (`d=7->8 ratio = 0.588 < 0.85`). **`S_{0.5}` explodes `6 -> 16 -> 82 -> 1,033 -> 27,981 -> 191,959` (`3.34%` at `C_7^8`)**, `batch_ej = 0.912–0.940 < 0.95682`. |
| **`M53-3`** | Sparse `S_n = I_n + {0,1}^n` sub-cube carving (`M-T4-13C`) | **`KILL`** (full-active `k=n`) | Exact `C_5` controls: `gain === 1.000000`. Full-active `k=n` collapses to `I_n` or `+O(1)` halo past `mu_n R_1^n > 1.025` (`C_7^3/4@0.60: g=1.0000`; `C_7^5@0.58/0.60/0.62: sz=376/370/369, mu=0.014/0.004/0.003`; `C_7^6@0.60/0.62: sz=1136/1126, mu=0.007/0.002`; `C_7^{7,8}: g=1.0000`). Only mixed passive `k=4 < n` (`C_7^{6,7,8}@0.62`) keeps `bulk=True` via passive `T_right` (`8x`/`16x` shifts on `u_1` coords). |
| **`M53-4`** | Non-product `T subset {0,1}^n` + `F_I(z;s)` + `D`-hist | **`KILL`** (standalone `I+T`) | At `0.58^{n//2}`, `T_tot/DC_k in [1.00201, 1.04655] > 1` on ALL `C_7^{2..8}`; non-product `T` beats `max(T_all, T_right)` by `+0.0136` on `C_7^8@0.58^{n//2}` (`1.0762` vs `1.0626`), **yet** collapses to `sz=1..4` at `0.58^n` (`1.0000–1.0273`) and **`sz=1` (`gain=1.0000`) on ALL `C_7^{3..8}` at `0.60^n`**. `D`-hist ratio on `I_n+T_all@0.58^n` is `1.0106–1.0109` (tight on `I+T` itself; general `J` still needs `Argmin` telescoping). |
| **`M53-5`** | Multi-vertex `17-B3`-immune `Cov(Y_Lov(x), Y_Lov(x'))` | **SHARP `d=6` JUMP** (`z=+14.20`, check size-null in M54) | `C_7^{3..5}` sit inside `1 sigma` of matched greedy random-MIS nulls (`z = +0.03, +0.35, -0.22`), **then `C_7^6` jumps to `corr1 = +0.6554` vs `+0.5972 ± 0.0041` (`z = +14.20`)**, `corr2 = +0.1752` vs `+0.0805 ± 0.0061`; `C_7^{7,8}` reach `corr1 = +0.7976 / +0.7868`, `corr2 = +0.5386 / +0.5152`. |

---

## 2. Key Structural Insights & Honest Caveats

1. **`T1-C1` hits an exact structural floor across `codim = 1..4`:**
   - Exact `codim = 1` (`n = 3..9`): `u_1`-tight iff `{1, 2, 3} subset {h_j}`; unique minimum is `H^\perp × Z_7^{n-3}` (`0.254749 -> 0.322574 -> 0.363269 -> 0.390398 -> 0.409777 -> 0.424311 -> 0.435615`).
   - Exact `codim = 2` (`n = 4..7`): `0` tight subspaces exist for `n = 4, 5`! First tight subspaces appear at **`n = 6` (`207` tight, min `0.25474932` = `(H^\perp)^2`)**, then `n = 7` (`5,247` tight, min `0.29350621` = `(H^\perp)^2 × Z_7`), and random `n = 8` (`27,200` tight, min `0.32257388` = `(H^\perp)^2 × Z_7^2`).
   - Guided/random `codim = 3` (`n = 5..10`): `0` tight for `n = 5..8`; `n = 9` hits `17` tight (`min = 0.301657 > 0.254749`), `n = 10` hits `197` tight (`min = 0.332729`).
   - **Honest quantifier note:** `H^\perp` lower-bounds `Theta^{bin}(s_0)` (`3.278716 @ 0.580`, `s_* = 0.592412 > C23`), **NOT** an upper bound on `Theta(C_7)`. And `T1-C1` covers linear subspaces only — extending a proof to nonlinear `J subset Z_7^n` remains the exact open gap (`T1-OSL-1`).
   - **Concavity-check erratum in `m53a`:** `m53a` printed `ineq_ok=False` on `C_7^6 k=4,5` only because it plugged the *averaged* `bar_mu_{n,k}` into the *single-coordinate* step `k-1 -> k` on asymmetric `(H^\perp)^2` (where active coordinate `k=4` sits inside the passive `u_1` block `H^\perp` with `mu_4 = 0.2547 < 0.2763`). `verify_move53.py` confirms **`0` violations** (`hp2_viol == 0`) of the exact single-coordinate `mu_k` inequality across all `s_0 in [0.560, 0.600]`.

2. **Exact fate of `I + T` & `S_n`-carving at $s_0 > u_1$:**
   - Standalone `I + T` (product AND non-product) and full-active `S_n`-only carving (`k = n`) are **both cleanly retired** as proof engines past `mu_n R_1^n > 1.025`.
   - The `C_7^{6,7,8}` mixed `k = 4 < n, s_0 = 0.620` carving rows (`sz = 4,982 / 29,488 / 194,288`) are simply **`I_n + T_right`** (`8×` on `C_7^7`, `16×` on `C_7^8`) riding passive $u_1$-coordinates — still capped by $\vartheta_7^n / |I_n| = e^{\varepsilon_n n}$.

3. **Three genuinely live Move 54 signals surviving Move 53:**
   - **Branch A (`T1-C1` algebraic proof sprint — highest leverage):** Prove **`Conjecture T1-C1`** (`mu(u_1) >= 2u_1^3/(1+2u_1^3) = 0.25474932` for every linear $L \le \mathbb{F}_7^n$ with $d_{\mathrm{Lee}_\infty}(L^\perp) = 3$, equality iff $B_n$-equivalent to $(H^\perp)^m$, and $n_{\min}(\mathrm{codim}=c) = 3c$!), then test whether any nonlinear $u_1$-tight `C_7^{4..7}` set breaks it.
   - **Branch B (`S_2` + `S_{0.5}` void escape outside `S_n`):** Drop unweighted `dist_{L^2}(1_I, V_Q)^2/M` (killed: `0.0672 -> 0.0120`). Exploit the **`S_2/(S_1+S_2) = 0.81–0.91`** $\Lambda_{u_1}$-weighted mode dominance (`T2-OPEN-1` / `T1-OSL-2`) **and** the exponentially exploding cold void **`S_{0.5}` (`191,959` outside vertices at `C_7^8`, `3.34%`)** outside $S_n$.
   - **Branch C (`M53-5` `C_7^{6..8}` `Cov(Y_Lov)` null audit):** Before building theory on `C_7^6`'s `z = +14.20` jump (`+0.6554` vs `+0.5972`), test `I_1120 / I_3686 / I_12143` against **exact-density-matched** (`mu_6 = 0.840` vs greedy MIS) random-MIS nulls to separate true structural clustering from `I_1120`'s finite-$n$ density drop!
