# Move 72 — Continuous KKT Phase Transition (`72-A`) & Exact $O(n\cdot 7^n)$ $R_\varphi$ Stress-Test on $\mathcal{P}_2..\mathcal{P}_5$ (`72-B`)

**Date:** 2026-12-25 · **Status:** **CLOSED (`29/29 PASS`, `OVERALL: PASS`, `AST = 21,395` nodes / `0` violations, `WICK_CLEAN`)**  
**Ground-Truth Corridor (unchanged):** `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
**Full Proof Note:** [`PROOF_NOTE_M72.md`](PROOF_NOTE_M72.md) · **Independent Verifier:** [`checks/verify_move72.py`](checks/verify_move72.py).

## Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **Retires Move 71 §4's proposed $P_3^2 \times C_7$ local-cylinder LP** via `Thm 72-1` (Thinned-$C_5$ Barrier: $G \to 0.247214 > 0$ despite $\varepsilon_n \to 0$) + `stage8/ub1_spatial_fiber`.
- **Breaks Move 69 `P1` binary `J_low` lockout** by releasing `J_low` into continuous simplex KKT flow (`m72a`): `100%` improve (`+0.36%..+1.77%`), `7/9` escape strictly into the fluid phase.
- **Breaks Bucket 45 / Move 3a's $O(21^n)$ $\mathcal{P}_3$ ceiling** via `Thm 72-3` exact $O(n\cdot 7^n)$ forward–backward stencil (`m72b`), scaling unclipped $R_\varphi$ optimization to full $\mathcal{P}_4$ (`2,401`v) & $\mathcal{P}_5$ (`16,807`v) with `b0_err <= 7.98e-12`.

## Key Results

1. **`72-A` ([`m72a_cont_kkt_phase_transition.py`](m72a_cont_kkt_phase_transition.py), `results_m72a.json`, `wick` 32c `1074.50 s`):**
   - Calibration exact (`C_5^2/I_5^2/KF_chiral = 2.2360679775, bar_mu = 0`; `Thinned-C_5 drop=1,3` escape back to `I_5^2`, `drop=5` local trap `2.2299`; `Cbar_7^2: 4.451747 -> 4.000000`; `G_27: 9.0 -> 6.0`).
   - `Thm 72-2` (`M-T4-1a` integral bound): **`0` violations** across all `C_7^{2..7}`.
   - Sharp `C_7^5` fluid→code transition at $s_c^{\mathrm{cont}}(5) \in (0.580, 0.5924)$ (`bar_mu: 0.1808 -> 0.0749`); `C_7^6 Fl_S87_sq` reaches exact `kkt = -1.30e-14` at `s_0 = 0.600` (`rate = 3.276175, bar_mu = 0.1296`).
   - Binary `J_low` lockout vanishes continuously (`n=5: +0.36%..+0.94%, 4/6 escaped`; `n=6: +1.48%..+1.77%, 3/3 escaped`).
2. **`72-B` ([`m72b_exact_rphi_p2_to_p5.py`](m72b_exact_rphi_p2_to_p5.py), `results_m72b.json`, `wick` 32c `3389.61 s`):**
   - `Thm 72-3` vs brute $O(21^n)$: max error `2.22e-15`; 6/6 FD gradient checks `7.01e-10..1.09e-7`.
   - **`P_2`**: `R_phi = 0.431685351` (`b0=7.90e-13`, `supp=21`, **`seed=kkt_0.580`** — beats all 48 cold starts & Move 3a's `0.454437`!).
   - **`P_3`**: `R_phi = 0.152490663` (`b0=3.73e-13`, `seed=Hperp_jit2` snaps back to $H^\perp$).
   - **`P_4`**: `R_phi = 0.480447595` (`b0=1.28e-16`, `Hperp_x_p1` exact).
   - **`P_5`**: `R_phi = 0.584176014` (`b0=7.98e-12`, `Hperp_x_p2best` exact, `supp=1,029`; `R_2 = 0.392622`, `-0.000098` below additive!).
   - **`any_rphi_le_0 = False`** — Seam `S1` sole survivor $R_\varphi > 0$ survives cleanly through full $\mathcal{P}_5$.
