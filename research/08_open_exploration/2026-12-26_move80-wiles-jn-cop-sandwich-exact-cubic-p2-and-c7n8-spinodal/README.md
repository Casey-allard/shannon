# Move 80 — Exact Wiles $J_n$–$\mathrm{COP}_n$ Sandwich (`Thm 80-1a`), Full `C_7^8` Spinodal (`Thm 80-1b`), Exact Cubic-Field `P_2^*` (`Thm 80-2`), & $B_0$–$B_1$ `n_2`-Shell Anatomy (`Thm 80-3`)

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 5/5`**, `AST = 19,724 nodes / 0 viol`, `wick` 32c CPU, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$)

**Question:** Does the exact two-sided Wiles sandwich $J_n(\beta_0; u_1) \le \beta_0 \ln(\vartheta_7 / \mathrm{COP}_n(s_0)^{1/n}) \le J_n(\beta_0; s_0)$ hold with $J_n(\beta; u_1)$ `T4-KILL-1` immune through `C_7^7` and `C_7^8` spinodal `s_cross(8)`, and does `P_2^*` admit a zero-float exact algebraic & KKT proof in $\mathbb{Q}(\cos(\pi/7))$?

**Broken Assumptions:**
- Breaks **Conv 11 `T4-KILL-1`** even at exact $s = u_1$ via the pure 2-shell ($B_0 \cup B_1$) Fekete functional $J_n(\beta; u_1)$ (`min_J = 1.58–1.89` on random subsets!), sandwiching $\mathrm{COP}_n(s_0)$ on both sides (`Thm 80-1a`).
- Pushes soft-core spinodal to **`C_7^8` (`N = 5,764,801`)**, pinning `s_cross(8) ∈ (0.600, 0.610)` (`Thm 80-1b`).
- Replaces numeric `P_2^*` descriptions with a **zero-float exact algebraic proof** in $\mathbb{Q}(c) = \mathbb{Q}[c]/(c^3 - c^2 - 2c + 1)$ and $\mathbb{Q}(\zeta_7)$ plus KKT dual certificate (`Thm 80-2`), and quantifies the exact $B_0$–$B_1$ `n_2`-shell tradeoff (`Thm 80-3`).

## Key Verified Results

Full derivations and complete tables live in [`PROOF_NOTE_M80.md`](PROOF_NOTE_M80.md).

- **`Thm 80-1a` (`PASS`, `sh2 <= 1.44e-15`, `gibbs <= 1.78e-15`, `0/14` sandwich viols):**
  - `C_5` controls `<= 1.11e-14`; `Cbar_7^2` `[0.0535, 0.1355, 0.1868]`; `G_27` `[0.2436, 0.4391, 0.4434]`.
  - **`T4-KILL-1` immunity at exact $s = u_1$ ($\beta = 10$):** `min_J = 1.8880 (n=3), 1.7377 (n=4), 1.5823 (n=5)`.
  - `s_0 = 0.580`: `n = 2, 4, 6` lock onto `[0.17120, 0.17489, 0.17861]` (`R = 3.29216`); `s_0 = 0.600`: `n = 5` hits `[0.15350, 0.15847, 0.16324]`.
- **`Thm 80-1b` (`C_7^8`, `N = 5,764,801`):** **`s_cross(8) ∈ (0.6000, 0.6100)`** (`fluid` crystallizes to `iso = 256 = 4^4` at `0.600`).
- **`Thm 80-2` (exact zero-float `Qc` & `Qz7`):** 21-site $C_4$ pinwheel `P_2^*` has algebraic-integer weights in $\mathbb{Z}[c]$, **`24/24` `B_0 \ 0` modes identically `0`**, `49 v_3 = \vartheta_7`, **`\mu_2^{\mathcal{P}}(u_1) = (-262 + 748c - 334c^2)/7 = 0.194034105769`**, KKT `max_supp_err = 5.24e-16`, `min_zero_slack = +0.496591`.
- **`Thm 80-3` (`id_err <= 6.03e-14`):** `C_5` has `B0_neg == 0`; pure `C_7^{2..6}` IS pushes `E_{B_1}` above `0.52605` (`0.535–0.564`) only via `B0_pos = +0.013..+0.040` (`W_0 = 0.095..0.191`), while fluid `P_2^{*\otimes n/2}` zeroes all `n_2 >= 2` shells.

## Files

- [`m80a_wiles_jn_u1_cop_sandwich_and_c7n8_spinodal.py`](m80a_wiles_jn_u1_cop_sandwich_and_c7n8_spinodal.py) (`AST: 8,411 / 0`) → [`m80a_out.json`](m80a_out.json) (`28 KB`)
- [`m80b_exact_cubic_field_p2_and_b0_b1_shell_anatomy.py`](m80b_exact_cubic_field_p2_and_b0_b1_shell_anatomy.py) (`AST: 8,823 / 0`) → [`m80b_out.json`](m80b_out.json) (`26 KB`)
- [`checks/verify_move80.py`](checks/verify_move80.py) (`AST: 2,490 / 0`) — independent zero-shared-code verifier (**`OVERALL: PASS 5/5`**)
- [`PROOF_NOTE_M80.md`](PROOF_NOTE_M80.md)
