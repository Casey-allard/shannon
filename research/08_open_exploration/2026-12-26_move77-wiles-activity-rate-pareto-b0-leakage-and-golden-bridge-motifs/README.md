# Move 77 — Wiles Activity–Rate Pareto Frontier (`Thm 77-1`), Dual $B_0$ Instability, & $1/\varphi$ Bridge-Domination Law (`Thm 77-2`)

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 6/6`**, `AST = 11,407 nodes / 0 viol`, `wick` 16c CPU `84.4s`, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$)

**Question:** Along the Wiles activity–rate Pareto frontier $F_n(\tau; 0.580)$ as $\tau \to 0$, does forcing $\bar{\mu} \le \tau$ on $C_7^{2..5}$ force $B_0$-energy and Galois $\times 2$ leakage to jump up unlike $C_5^4@0.650$, and does the exact $s_0 = 1/\varphi$ ($s_0 + s_0^2 = 1$) bridge-domination motif explain $C_7^{2..7}$ non-crystallization?

**Broken Assumptions:**
- Breaks **Move 74-A1 / Moves 75–76** unconstrained `K_{s_0}` minimization by sweeping the exact Rockafellar-ALM activity–rate Pareto frontier $F_n(\tau; s_0)$ ($\tau: 0.16 \to 0.0005$), exposing the exact dual-kernel $B_0$ sign flip (`Thm 77-1`) and benchmarking against asymmetric non-$\mathbb{F}_5^*$-invariant `C_5^4 Asym_M25`.
- Breaks **Stage 18 (`asymptotic_r4b.md`)** 1D $P_4$-fiber picture by pinning exact $1/\varphi$ bridge-domination motifs (`s_0 + s_0^2 = 1`) on $C_7^2, C_7^3$ and computing exact integer domination polynomials through **`C_7^7` (`I_3686`, `N = 823,543`)** (`Thm 77-2`).

## Key Verified Results

Full derivations, complete tables, and convergence disclosures live in [`PROOF_NOTE_M77.md`](PROOF_NOTE_M77.md).

- **`C_5` Controls (`I_5`, `KF_chiral`, `Asym_M25 @ 0.650`):** `rate = √5`, `E_b0 = 0`, `eta_bin = 0`, `p2_b0_leak = 0`, `gal2_0 = 1.0000`, `dual_lam_min_b0 = +3.09/+8.29 > 0`, **`s_dom = 0.618034 (1/φ)`**, **`hole(1/φ) = 0.000`**.
- **`Thm 77-1` (`56/56` feasible, `fd_err = 3.06e-8`, `np.fft = 6.12e-16`, `0` `R_phi <= 0`):** Squeezing $\tau \downarrow 0$ on $C_7^{2..5}$ at $0.580$ drives **`E_b0` UP (`0.003–0.006 → 0.097–0.120`)**, **`p2_b0_leak` UP (`0.15–0.19 → 0.30–0.36`)**, and **`gal2_0` UP (`0.002–0.004 → 0.103–0.201`)**, while flipping $\tilde{\lambda}_{\min, B_0}$ strictly negative (`C_7^4: -0.059`, `C_7^5: -0.005 → -3.265`, `C_7^2: -0.079 → -9.386`).
- **`Thm 77-2a` (`rk <= 1e-12`):** Both `C_7^2 p_2^*` (`4` bridges, `4` new iso, `[0,1,1]`) and `C_7^3 S87` (`25` bridges, `12` new iso) crystallize at **exact `1/φ = 0.6180339887`** with **identical** vanishing slope **`1.380309`** (`fit_err = 2.96e-7`, `dom_phi = 1.0000014..1.0000031`).
- **`Thm 77-2b` (`10/10` IS, `0` edges, `sum_err = 0`, `bf_err = 0.00`):** `6/7` $C_7^{2..7}$ optimal IS have `s_dom = 1.000000` (`I_33: 0.754878`), `hole(0.58) = 30.7%–71.8%` (`I_3686: 52.9%`), `hole(1/φ) = 3.6%–21.3%` (`I_3686: 15.1%`, weakest `[0,0,1,0,0,0,0]`).

## Files

- [`m77a_activity_rate_pareto_and_b0_galois_lock.py`](m77a_activity_rate_pareto_and_b0_galois_lock.py) (`AST: 3,901 / 0`) → [`m77a_out.json`](m77a_out.json) (`260 KB`)
- [`m77b_golden_bridge_crystallization_and_domination_polys.py`](m77b_golden_bridge_crystallization_and_domination_polys.py) (`AST: 4,409 / 0`) → [`m77b_out.json`](m77b_out.json) (`30 KB`)
- [`checks/verify_move77.py`](checks/verify_move77.py) (`AST: 3,097 / 0`) — independent zero-shared-code verifier (**`OVERALL: PASS 6/6`**)
- [`PROOF_NOTE_M77.md`](PROOF_NOTE_M77.md)
