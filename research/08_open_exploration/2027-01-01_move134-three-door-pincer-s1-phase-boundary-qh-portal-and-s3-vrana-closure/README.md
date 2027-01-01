# Move 134 — Three-Door Pincer: `S1` Critical Phase Boundary & `C_9` Control · `S4` `Q_H` Portal · `S3` Vrana Corner Poset Closure

**Question:** Can the three-door pincer (`S1` critical window & `C_9` control, `S4` `Q_H` portal hybrid BLS+clique-cavity MILP, and `S3` exact Vrana corner poset closure) advance $\Theta(C_7)$?

## Current decision

**Status:** `active` (Move 134 completed all three tracks; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **Broken assumption / scope:** Breaks Move 133's `s ∈ {0.56, 0.58, 0.60}` coarse grid by pinpointing the exact `n = 5` `S1` phase boundary, exact envelope slope $f_n'(s)$, Fourier `#_3(k)` energy concentration, and testing Galois-silent `C_9` (`Thm R8'`); redirects our `BLS + exact HiGHS clique-cavity MILP` engine from `C_7^6` onto the one-way `S4` `Q_H` portal (`C_7^2 ⊠ Q_H`, `Q_H^3`); and computes the exact finite Vrana convex-corner poset closure across `{K2, P6, P6c, C5, C7, C7c, H8, H8c}`.
- **What changes next:** Focus upper-bound theory on `C_7`'s zero-free $u_1$ law (vs `C_9`'s `3u_1^2 + u_1^3 = 1`) and `r = 0,1` Fourier `#_3(k)` structure in `S1` for `s ∈ (u_1, 0.590]`; avoid further local single-swap/cavity-MILP grinding on `C_7^2 ⊠ Q_H = 48` or `Q_H^3 = 84` (both deeply locked); and move `S3` beyond the consistent 1-copy `{P6, H8, C7}` poset.

## Evidence

- **Full report:** [`REPORT_M134_THREE_DOOR_PINCER_S1_QH_AND_S3_VRANA.md`](REPORT_M134_THREE_DOOR_PINCER_S1_QH_AND_S3_VRANA.md)
- **Track 1 (`20.69s PASS`, `0` warnings):** [`check_track1_s1_phase_boundary_slope_and_c9.py`](checks/check_track1_s1_phase_boundary_slope_and_c9.py) · [`track1_results.json`](data/track1_results.json)
  - `C_5^2` `max|slope| = 0.00e+00`, `C_7^2` slope FD error `3.00e-11`, FTC error `<= 1.16e-5` (`n=2..5`).
  - `s_c(5) ∈ (0.590, 0.595]` (`Delta_5: 0.21830 -> 0.05562`, `f_5': 0.29232 -> 0.11202`); `n = 6` stays fluid through `s = 0.595` (`Delta_6 = 0.18614`); `r = 0,1` modes carry `> 99%` of energy.
  - **`C_9` algebraic discovery:** `3u_1^2 + u_1^3 = 1` produces **`62/653` exact `m_{u_1} = 1` zeros on `C_9^3` (`M=76`)**, vs `0` on `C_7` through `d = 6`. Matched `rho = 1.01`: `C_9^2` also shows large `D = 0.3392` before dropping at `rho = 1.05` (`0.1618`).
- **Track 2 (`52.16s PASS`, `0` warnings):** [`check_track2_s4_qh_portal_and_cavity_milp.py`](checks/check_track2_s4_qh_portal_and_cavity_milp.py) · [`track2_results.json`](data/track2_results.json)
  - Exact `Q_H` Bron–Kerbosch: `1,379` maximal cliques (`{7: 1330, 8: 49}`).
  - `C_7^2 ⊠ Q_H`: `48` (lift `336`) survived `90,989` swaps + `4,814/4,814` exact `HiGHS` cavity-MILPs (`cold = [48, 46, 46]`; sym-MILPs `28, 30, 42`).
  - `Q_H^3`: `84` survived `24,421` vectorized swaps + `976/976` exact cavity-MILPs (`cold = 74`).
  - Exact `L_{Q_H}(u_1)` (`diag/nonedge err = 0.0`, `rowsum err = 5.3e-15`): `0` exact `u_1`-zeros on `QH_1, QH_2, C7sq_x_QH` (`min|m-1| = 0.03385, 0.00206, 0.00206`); `S1` `Q_H^2` gains `+0.02456` over `Psi_1^2` at `s = 0.56` (`D_2 = 0.89287`).
- **Track 3 (`1.72s PASS`, `0` warnings):** [`check_track3_s3_vrana_corner_closure_and_nonconic.py`](checks/check_track3_s3_vrana_corner_closure_and_nonconic.py) · [`track3_results.json`](data/track3_results.json)
  - `29` verified exact co-homomorphisms (`P6 == H8c`, `H8 <= C7`, `C7 </= H8`).
  - No Vrana corner contradiction on the finite poset down to `x = 3.260` (`y_min(C_7c) = 7/x = 2.147239`, `y_min(H_8c) = 3.000000`, `STAB` survives in both).
  - `ell_r` TH-uniform gauge fails calibration for all `r != 1`; `K_s` dual envelope is non-PSD on `C_7` and `G_27`.
