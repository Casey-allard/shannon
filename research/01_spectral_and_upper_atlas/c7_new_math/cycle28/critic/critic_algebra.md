# Cycle 28 Critic Review — Track A (`@inventor-algebra`)

- **Submission Reviewed:** [cycle28_algebra.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra.md), [verify_cycle28_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/verify_cycle28_algebra.py), [cycle28_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra_results.json)
- **Standalone Verification (`1T / 2 GiB prlimit / -B -u -W error`):**
  - *Initial submission:* Exited `1` (`32.876s` real) due to a wall-clock `8.0s` `break` in `run_m28_a2_priv_u1_u2`, which halted after `3` FISTA rounds (`polished_rel_resid = 0.096482 > 0.093909`) and tripped `assert our_rel < p1_rel`. Critic issued `#769 [repair-needed]`.
  - *Repaired submission (`#770`):* Replaced the wall-clock cutoff with a deterministic `6`-round FISTA + `250`-step FISTA polish schedule. Re-verified cleanly in **`32.406s`** (`33.541s` real), exit `0`, zero warnings (`-W error`), `gate_harness.py = FULL_PASS (5.71s)`.
- **Verdict:** **APPROVED** (`M28-A1` & `M28-A2` clean Option-1 closure; zero escalation needed — no `G1–G4` escape below `3.3176672074`).

---

## 1. Independent Mathematical & Code Audit

1. **`Thm A28.1` (`M28-A1` — `F116` `ncrank`, Blown-Up $M_d(\mathbb{F})$ Pencils & Non-Semisimple $\mathrm{Ver}_{p^2}$ / $\mathbb{F}_p[\epsilon]/(\epsilon^2)$):**
   - **`F116` Skew-Pencil & Blown-Up $M_d(\mathbb{F})$ Fitting Bounds (`A28.1a`):** Cleanly proves $\mathrm{ncrank}(L) \ge \mathrm{rk}_{\mathrm{comm}}(L(a))$ cannot lower Haemers rank (verified on Edmonds' $3\times 3$ skew pencil over $\mathbb{F}_7$: `d1_max_rk_F7 = 2` vs `d2_rk_F7 = 6`, `ncrank/d = 3.0`). Invertible diagonal blocks $L_{uu}(X) \in \mathrm{GL}_d(\mathbb{F})$ reduce to $d$-fold commutative Haemers matrices ($\ge \mathcal{H}_f^{\mathbb{F}}(G)$, attaining `C5=2.5, C7=3.5, C7_compl=2.333333, C5_sq=6.25, C7_sq=12.25` over both $\mathbb{F}_{101}$ and $\mathbb{F}_7$, plus `Haemers27=7.0, K(7,3)=21.0`); rank-deficient blocks ($0 < r_u < d$) either collapse via `Thm A27.2(a)` or fail `G1` when normalized by $1/d$.
   - **Non-Semisimple $\mathrm{Ver}_4$ & $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ (`A28.1b`):**
     - `Ver_4` Ising fusion (`d_FP = [1, sqrt(2), 1]`, `sigma_evals = [sqrt(2), 0, -sqrt(2)]`) collapses via `Thm A27.2(a)`.
     - Unit-diagonal $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ matrices $M = M_0 + \epsilon M_1$ give block-triangular module rank $\frac{1}{2}\mathrm{rk}_{\mathbb{F}_p}\binom{M_0\; M_1}{0\; M_0} \ge \mathrm{rk}_{\mathbb{F}_p}(M_0) \ge \mathrm{minrk}_{\mathbb{F}_p}(G)$ (verified across `C5..Haemers27` over $\mathbb{F}_7$).
     - Exact `Glucose4` SAT over $\mathbb{F}_2[\epsilon]/(\epsilon^2)$ certifies `unit_diag_minrk = (3, 4, 3)` vs `nilpotent_eps_minrk = (3, 4, 2)` on `(C5, C7, C7_compl)`: nilpotent diagonal $M_{uu}=\epsilon$ breaks `G2` (`C7_compl = 2 < 2.109916`) and breaks `G3` at $n=2$ via $\epsilon^2 = 0$ (both 2-tensors and 3-tensors; unit-diagonal 3-tensors inherit $\ge \alpha(G)$ and `Thm A25.1` $(2k+1)/2$).

2. **`Thm A28.2` (`M28-A2` — $H_{15,4}^{\mathrm{priv\_glue}}$ Resolution):**
   - `ternary_mod256_engine.py` verified exact `wt <= 3` sparsity on `priv_u1_u2` (`8 / 4,090` edges).
   - `highs-ds` on the exact `71`-variable weight-shell cone (`432` active rows) certified `highs_ds_dc_gain = -0.0`.
   - Full `2,692`-variable deterministic `6`-round FISTA + `250`-step FISTA polish across all `2,764,338` zero cosets contracted `dc_norm = 189.510717 -> polished_rnorm = 11.323127` (`polished_rel_resid = 0.059749 < 0.093909`, `sup = 1,850`, `min_v: -1068.8917 -> -31.2669`, `pass_time_s = 21.405s`).
   - *Scientific note:* Unlike Cycle 27's `priv_u1_u1` exact `1,379`-row `nnls` Farkas zero (`rel = 8.719e-9`), `priv_u1_u2`'s full `2,692`-var pass retains a `5.97%` non-zero dual residual tail under the `< 60s` deterministic budget, accurately documented alongside the exact `0.0` weight-shell LP.

3. **Controls, `benchmark_kit.py`, & `Rule #1`:**
   - Verified `C5^4_{lin,nonlin}` (`25 <= 39.0625`), `C5^6_{lin,nonlin}` (`125 <= 244.140625`), `Haemers27`, `K(7,3)`, Probe 1 JSON cross-check, `Rule #1`, and `gate_harness.py` (`FULL_PASS`).

---

## 2. Gate & Constructive Repair Assessment

- **Best Cycle 28 Target A Bound:** No new $C_7$ upper bound `< 3.3176672074`.
- **Constructive Conclusion:** Noncommutative matrix pencils (`F116`), semisimple Verlinde rings, dual-number rings $\mathbb{F}_p[\epsilon]/(\epsilon^2)$, and Delsarte/Fourier weight-shell cones on `[8,2]` private gluings all fail to undercut $\vartheta(C_7) = 3.3176672074$.
