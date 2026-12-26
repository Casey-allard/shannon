# Move 78 — Random-Set-Immune Fekete Wiles Functional $J_n(\beta; s_0)$ (`Thm 78-1`) & Exact $u_1$-Face Activity Floor $\mu_n^{\mathcal{P}}(0.580)$ (`Thm 78-2`)

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 5/5`**, `AST = 10,589 nodes / 0 viol`, `wick` 16c CPU `11m24s`, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$)

**Question:** Does the random-set-immune Fekete-subadditive Wiles functional $J_n(\beta; s_0) = \min_{p\in\Delta}(\bar{\mu}(p; s_0) + \frac{\beta}{n}\ln(\vartheta_q^n p^\top K_{u_1}^{\otimes n} p))$ avoid all continuous shortcuts below $\beta\epsilon_n$ across $C_7^{1..6}$, and what is its exact $\beta \to \infty$ limit $\mu_n^{\mathcal{P}}(0.580)$ on the $u_1$-face $\mathcal{P}_n$?

**Broken Assumptions:**
- Breaks **Conv 11 `T4-KILL-1`** (all $s=u_1$ $\eta>0/\beta>0$ proxies collapse on random subsets) via the hybrid $s_0 > u_1$ + $u_1$ Fekete-subadditive functional $J_n(\beta; s_0)$ (`Thm 78-1`).
- Breaks **Seam `S1` (`Moves 53–56, 61–64, 72–74`)** and **Move 77-A** via exact reverse Pareto $\mu_n^*(\delta; 0.580)$ and exact $\delta = 0$ $u_1$-face floor $\mu_n^{\mathcal{P}}(0.580)$ vs $\mu_n^{\mathcal{P}}(u_1)$ (`Thm 78-2`).

## Key Verified Results

Full derivations and complete tables live in [`PROOF_NOTE_M78.md`](PROOF_NOTE_M78.md).

- **`Thm 78-1` (`PASS`, `fd = 5.42e-9`, `np.fft = 3.31e-14`, `0` Fekete viols, `0` `R_phi <= 0`):**
  - `C_5` controls (`I_5, KF_chiral, Asym_M25 @ 0.650`): `max_J = 0.00e+00..1.11e-14`.
  - Strict-gap controls: `Cbar_7^2` (`J = 0.0535..0.1792`), `G_27` (`J = 0.3077..0.5444`).
  - **`T4-KILL-1` random subsets (`M = ceil(vt_7^n), s_0 = 0.580, beta = 10`):** `min_J = 2.2713 (n=3), 1.9237 (n=4), 1.5787 (n=5)` — **100% immune**.
  - At $\beta \ge 25$, **$p_2^{*\otimes n/2}$** wins Fekete through $n = 6$ (`J_2(100) = 0.19580, J_4 = 0.19578, J_6 = 0.19576`).
- **`Thm 78-2` (`PASS`, `fd = 1.14e-8`, `face_err = 2.22e-16`, `max_eps = 3.67e-8`, `0` infeas):**
  - `C_5^2, C_5^4 @ 0.650`: `mu^P = 0.000000`.
  - `C_7^{1..5}` `mu^P(0.580)` vs `mu^P(u_1)`: **`0.5370/0.5260`**, **`0.2028/0.1938` (`P_2^*`)**, `0.2318/0.2213` (`S87`, beats `H^⊥=0.2807`), **`0.2029/0.1938` (`P_2^{*2}`)**, `0.2202/0.2103` (`S87×P_2^*`).
  - Sharp `C_7^5` reverse-Pareto cliff between $\delta = 0.010$ (`I_367: bm=0.0329, gal2=0.148, rp=0.0231`) and $\delta = 0.005$ (`S87×p2: bm=0.1066, gal2=0.016, rp=0.1232`).

## Files

- [`m78a_wiles_fekete_functional_jn_beta.py`](m78a_wiles_fekete_functional_jn_beta.py) (`AST: 4,912 / 0`) → [`m78a_out.json`](m78a_out.json) (`160 KB`)
- [`m78b_u1_face_s0580_floor_and_reverse_pareto.py`](m78b_u1_face_s0580_floor_and_reverse_pareto.py) (`AST: 3,178 / 0`) → [`m78b_out.json`](m78b_out.json) (`63 KB`)
- [`checks/verify_move78.py`](checks/verify_move78.py) (`AST: 2,499 / 0`) — independent zero-shared-code verifier (**`OVERALL: PASS 5/5`**)
- [`PROOF_NOTE_M78.md`](PROOF_NOTE_M78.md)
