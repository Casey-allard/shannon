# p6_w19 — Species 2 Audit Protocol: Complement Duality, W32.3 Window, & Section 4 `P_6 → u` Entropy Jumps

## Scope
Standalone adversarial audit (`pod6_redteam`, `is_candidate: false`). Run with:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Completes in ~1.6 s with zero warnings and writes full structured evidence to [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w19/output.json).

## Summary of Results

### 1. Proved / Exact Arithmetic (`Fraction` rings + zero-conflict certificates)
- **Diagonal Complement Duality (`phi(G) * phi(Gbar) >= |V(G)|`):**
  Verified explicit zero-conflict diagonal independent sets `Delta = {(i,i)}` of size `|V(G)|` in `G ⊠ Gbar` for `C_5` (size 5), `C_7` (size 7), `C_9` (size 9), and `Pet` (size 10), plus disjoint edge/non-edge pairs for `G_27` (size 27). Combined with `vartheta(G)*vartheta(Gbar) = |V(G)|`, this proves `alpha(G ⊠ Gbar) = |V(G)|` identically on all four graphs. General theorem is already Lean-certified in `ShannonC7/ComplementDuality.lean`.
- **Exact Algebraic Number Field Identities (`Fraction` mod minimal polynomial, 60-digit `Decimal` residual `< 3e-59`):**
  - `C_5` in `Q(s), s^2 - 5 = 0`: `vartheta(C_5) = s`, `vartheta(Cbar_5) = s`, product `= 5`.
  - `C_7` in `Q(rho), rho = 2cos(pi/7), rho^3 - rho^2 - 2rho + 1 = 0`:
    `vartheta(C_7) = -1 + 6rho - 2rho^2`, `vartheta(Cbar_7) = 5 + 2rho - 2rho^2`, `e_Lov = 2 + rho - rho^2 = 1/rho`, product `= 7`.
  - `C_9` in `Q(sigma), sigma = 2cos(pi/9), sigma^3 - 3sigma - 1 = 0`:
    `vartheta(C_9) = 3 + 12sigma - 6sigma^2`, `vartheta(Cbar_9) = -5 + 2sigma^2`, product `= 9`.
  - `Pet` in `Q`: `vartheta(Pet) = 4`, `vartheta(Petbar) = 5/2`, product `= 10`.
- **Exact `alpha` & `chi_bar_f` baselines:**
  - `alpha(G)*alpha(Gbar)`: `C_5: 4<5`, `C_7: 6<7`, `C_9: 8<9`, `Pet: 8<10` (all violate duality).
  - `chi_bar_f(G)*chi_bar_f(Gbar)`: `C_5: 25/4=6.25`, `C_7: 49/6=8.1667`, `C_9: 81/8=10.125`, `Pet: 25/2=12.5` (all strictly above `|V(G)|`).
- **19/19 Verified Co-homomorphisms (`num_violations = 0`):**
  Including `P_3 <=> Kbar_2`, `C_4 <=> Kbar_2`, `P_6 <=> Kbar_3`, `Pbar_6 <=> Kbar_2`, `P_6 <= C_7` (both `[0,1,2,3,4,5]` and v7 `[0,0,2,2,4,4]`), `Pbar_6 <= Cbar_7`, `Cbar_7 <= C_5 <= C_7`, `Cbar_9 <= Cbar_7`, `Cbar_9 <= C_5`, `C_7 <= C_9`, `Kbar_4 <= Pet`, `Kbar_2 <= Petbar`, and `Cbar_7 <= Petbar`. Confirmed induced subgraphs `C_7 - {6} = P_6` and `Cbar_7 - {6} = Pbar_6`.
- **Exact W32.3 Sacrifice Window (60-digit `Decimal`):**
  - `vartheta(C_7) = 3.3176672073940954`, `vartheta(Cbar_7) = 2.1099162641747424`.
  - At `phi(C_7) = 3.29`: `phi(Cbar_7) >= 2.1276595744680851` (`+0.0177433102933427` above `vartheta(Cbar_7)`).
  - At `C23` lower `3.2588407547461085`: `phi(Cbar_7) >= 2.1480030866207084` (`+0.0380868224459660`).
  - At `Lean 4` lower `3.258840066218353`: `phi(Cbar_7) >= 2.1480035404508179` (`+0.0380872762760755`).
  - Unconditional cap `chi_bar_f(Cbar_7) = 7/3 = 2.3333333333333333` (note: tighter than `MASTER_OBSTRUCTION_MAP` line 83's `phi(C_5) <= 2.5`; matches lines 84–85's `2.33333`). Conditional cap if `phi(C_5) = sqrt(5)`: `2.2360679774997897`.
- **Exact Section 4 `P_6 → u` Entropy Jumps (bits, 60-digit `Decimal`):**
  - `F(C_7, P_6) = log2(3) = 1.58496250072115618145`, `F(Cbar_7, P_6) = log2(2) = 1`.
  - Exact total budget `log2(7/6) = 0.22239242133644792599` (`0.222392`).
  - `vartheta` jump on `C_7`: `+0.14520667721773123352` (`+0.145207`).
  - `vartheta` jump on `Cbar_7`: `+0.07718574411871669246` (`+0.077186`).
  - *(Rounding note: both 6-dp values round up, giving `0.145207 + 0.077186 = 0.222393`, differing from rounded exact sum `0.222392` by `1e-6` purely due to rounding.)*
  - Lean 4 floor jumps: `jump(C_7) >= +0.119396050086` and forced `jump(Cbar_7) >= +0.102996371250`; `sqrt(5)` cap `jump(Cbar_7) <= +0.160964047444`; `chi_bar_f` / `H_f^F` gives `+0.222392421336` on both.

### 2. Numerical (Dual-Solver Primal-Dual SDP / Conic Optimization)
- **`vartheta(G)` and `vartheta(Gbar)` on `C_5, C_7, C_9, Pet, G_27`:** Verified primal & dual SDPs with both `CLARABEL` and `SCS`; max `CLARABEL` duality gap `<= 1.4e-8` on `C_5, C_7, C_9, Pet` and inter-solver diff `<= 1.5e-8`.
- **Schrijver `theta'` equality:** `|theta' - vartheta| <= 1.3e-8` on `C_5, C_7, C_9, Pet` and their complements.
- **Regular eigenvalue-bound diagnostic:** Hoffman `-n*lambda_min/(d - lambda_min)` is exact on edge-transitive `C_5, C_7, C_9, Pet` and on `Cbar_5, Petbar`, but strictly loose on non-edge-transitive `Cbar_7` (`+0.407918`) and `Cbar_9` (`+0.606774`), where Lovász's complement formula `1 - d(G)/lambda_min(G)` is exact.
- **Primal-dual `F_vartheta(G, P_lambda)` curve (`lambda in {0, 0.01, 0.1, 0.25, 0.5, 0.75, 1}`):** Verified over `TH(Gbar)` (primal) and `TH(G)` (dual) with `CLARABEL` duality gap `<= 9.1e-9` and `SCS` agreement `<= 2.3e-7`. Confirmed `F_vartheta(C_7, P_lambda) + F_vartheta(Cbar_7, P_lambda) = H(P_lambda)` to `<= 9.1e-9` at every sampled `lambda`.
- **Positive calibration control (`G_27`):** `rank(I - A(G_27)) = 7 < 9 = vartheta(G_27)`, forcing `H(G_27bar) >= 27/7 = 3.857143 > 3 = vartheta(G_27bar)`.

### 3. Killed / Adversarial Checks (8/8 Expected Verdicts Matched)
- `independence_number_alpha` (fails duality on all 4 graphs, Lean lower, Gate 2, Sec 4 sum).
- `lovasz_vartheta_exact` & `sub_rounding_margin_at_vartheta` (fail strict Gate 3 margin `1e-9`).
- `fractional_clique_cover_and_Haemers_Hf` (fails Gate 3; symmetric `+0.222392` jumps).
- `fake_C7_beater_no_Cbar7_sacrifice` (fails complement duality and Sec 4 sum).
- `fake_C7_beater_violating_Cbar7_le_C5_sqrt5` (fails Lean lower and `Cbar_7 <= C_5`).
- `fake_C7_beater_above_chi_bar_f_Cbar7` (fails Lean lower and `Cbar_7 <= 7/3`).
- `admissible_numeric_point_in_W32_3_corridor_UNPROVED` (`(3.29, 7/3.29)` passes numeric inequalities only — illustrates that passing W32.3/complement duality is necessary, **not** sufficient for a theorem).

## Closest Obstruction Buckets
- **Bucket 3** (Hilbert-Space / PSD / Orthogonal Rep): `vartheta` saturates complement duality with equality.
- **Bucket 16** (Fractional / Non-Commutative Haemers `H_f^F`): provides the unconditional `(7/2, 7/3)` ceiling and symmetric `+0.222392` jumps.
