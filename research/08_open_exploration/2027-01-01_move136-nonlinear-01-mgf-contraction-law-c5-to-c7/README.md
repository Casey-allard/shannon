# Move 136 — Nonlinear $\{0,1\}$ Rigidity: Exact $C_5$ Joint MGF & Contraction Law · Port to $C_7$ · Coherence Firewall

**Question:** Can our exact nonlinear Joint MGF and weight-2 contraction laws prove `Conjecture 120.3` on $C_5^{\boxtimes 2k}$ and separate true $\{0,1\}$ codes from continuous mixtures on $C_7^{\boxtimes n}$?

## Current decision

**Status:** `closed` (Move 136 completed all three tracks; superseded by Move 137; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **Broken assumption / scope:** Moves beyond linear-code `Conjecture 120.3` (`M120/M121`) and linear-in-$|F(k)|^2$ `S1` relaxations (`M117`'s `p_mix`) by proving exact nonlinear Joint MGF / zero-free tilted / weight-2 contraction laws (`Thm 136.1`), testing the `CLARABEL` contraction + pairwise-nonnegativity SDP (`m = 2, 4, 6`), porting `2n : n` conservation & Product-Test MGF to `C_7` (`I_3..d7`), and auditing adversarial `C_5^6` fiber switching + exact $\{0,1\}$ anti-mixture coherence.
- **What changes next:** On $C_5$, degree-2 contraction + pairwise nonnegativity collapses to `Var(Z_0) = 0` at `m = 6`, proving that `Conjecture 120.3` (`min/m >= 0.12` across all tested codes & `39` nonlinear switches) requires Galois/zero-free tilted exactness `(2/sqrt(5))^m` or $\ge 3$-wise constraints. On $C_7$, `I_367` flattens `G_{12}` (`0.0273`) and `B_{12,3}` (`0.0995`), so separating real $\{0,1\}$ codes from `p_mix` must exploit autocorrelation integrality / `{0,1}` coherence (`L^1 = 0.57–0.71`) and `m_{u_1} != 1`.

## Evidence

- **Full report:** [`REPORT_M136_NONLINEAR_01_MGF_CONTRACTION_C5_TO_C7.md`](REPORT_M136_NONLINEAR_01_MGF_CONTRACTION_C5_TO_C7.md)
- **Track 1 (`1.52s PASS`, `0` warnings):** [`check_track1_c5_nonlinear_mgf_contraction_and_m6.py`](checks/check_track1_c5_nonlinear_mgf_contraction_and_m6.py) · [`track1_results.json`](data/track1_results.json)
  - `Thm 136.1` exact (`<= 1.1e-15`) across `11` linear/nonlinear `C_5^{2,4,6}` codes (`op_norm == 1`, `W_2 <= 2m`, `min_s Var(Z_0)/m >= 0.1200`).
  - `CLARABEL` contraction + pairwise-nonnegativity SDP: `m=2: 0.1200`, `m=4: 0.0400`, **`m=6: 0.0000`** (`W_2 = 1.2000`).
- **Track 2 (`0.21s PASS`, `0` warnings):** [`check_track2_c7_2n_n_conservation_and_pmix_separation.py`](checks/check_track2_c7_2n_n_conservation_and_pmix_separation.py) · [`track2_results.json`](data/track2_results.json)
  - Exact `49 Var(Z_0) == Var(C_1+C_2+C_3)` (`<= 7.1e-15`) and zero-free Product-Test MGF (`<= 5.6e-17`) on `I_3..d7_3564`; `I_367` hits `G12_dev=0.0273, B_op=0.0995, H2=0.01591`; `p_mix` verified verbatim (`GAMMA0=0.364036`, `H2 -> 0.313/n`).
- **Track 3 (`0.16s PASS`, `0` warnings):** [`check_track3_adversarial_01_switching_bridge.py`](checks/check_track3_adversarial_01_switching_bridge.py) · [`track3_results.json`](data/track3_results.json)
  - `39` valid nonlinear 2D-fiber switches on `C_5^6`: global `min_s Var(Z_0) = 0.7200` (`breaks_0.72 = False`).
  - Exact coherence identity (`<= 3.5e-17`, `L^1 = 0.57–0.71`, `int_err <= 1.7e-13`) vs `p_mix` non-integrality gaps `0.023–0.315` (`n = 2..10`).
