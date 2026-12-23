# Move 1 (`T2-1`) & Move 2 (`T2-2`) Fast Falsifiers

**Date:** 2026-12-23 · **Status:** closed (verified independently, zero shared code)  
**Blueprint:** [`memos/04_A2_adversarial_synthesis_blueprint.md`](../2026-12-23_adversarial-theoretical-synthesis/memos/04_A2_adversarial_synthesis_blueprint.md)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`

## 1. Question & Closed Assumptions Broken
1. **Move 1 (`T2-1`, Seam `S1`):** Replaces Bucket 45's collapsed `-ln c` (`R_J`, `R_2`) with the exact piecewise-linear lower convex envelope $\varphi_3^{\mathrm{conv}}(c) = \max\{2\ln 2(1-c),\; \ln 3 - 6\ln(3/2)(c-1/3)\}$ and computes the exact zero-loss stay/move–chiral split $H(p)-L_n = \sum_i \mathbb{E}_q[h_2(\alpha_i) - \alpha_i\ln(1/u_1) + \alpha_i h_2(q_{i,+}/\alpha_i)]$.
2. **Move 2 (`T2-2`, Seams `S2 × S1 × S4`):** Restores `lam_row` and `G_2` (which `Alpha-Audit`'s `s_d` lift fails) to test whether Bucket 49 (`exp206`/`exp211`) uses `M_b, G_2, G_3, G_4` at $d=3$, dumps the full $d=3$ dual blocks (resolving the `exp211` summary-only caveat), and measures the continuous deficit ratio $r_{2\to 3}$.

## 2. Verified Outcomes

| Move | Target | Verdict | Headline Evidence |
|---|---|---|---|
| **Move 1 (`T2-1`)** | `S1` | **`PASS`** | All 23 `PHASE27`/`PHASE46` baselines match `< 1e-8`. **`R_conv_J` strictly positive on EVERY witness and permutation sweep** (`n6_Kstar`: `+0.172585`, 720-perm min `+0.172206`; `n12_A`: `+0.217911` vs `R_2=-0.091654`, Jensen loss only `0.005020`; `n12_B`: `+0.293308` vs `R_2=-0.012315`, Jensen loss only `0.002370`). Chiral term $\chi_i$ supplies **78.9%–95.0%** of $H-L$. See [`REPORT_MOVE1.md`](REPORT_MOVE1.md). |
| **Move 2 (`T2-2`)** | `S2 × S1 × S4` | **`S2_COLLAPSE`** *(honest reading)* | At **both** `d=2` and `d=3`, `core == 6blk` identically (`C_7^2`: `10.302820`, `def=6.3968%`; `C_7^3`: `35.549779`, `def=2.6494%`). At `d=3, k=36`, **`Z_b, Y_2, Y_3, Y_4` are all zero** (`<= 4.0e-9`), resolving `exp211`'s summary-only caveat. Continuous deficit ratio **`r_{2->3} = 0.414179`** decays **faster** than `3/7 = 0.428571` (`cl`: `0.440861`). `Q_H`: `4.000214` (single-power $\alpha_{qc}(Q_H)=4$ only, NOT a $\Theta(Q_H)$ bound); `G_27`: `7.000155` (recovers Haemers `7`). See [`REPORT_MOVE2.md`](REPORT_MOVE2.md). |

*(Note: `move2_t2_2_signed_t_probe.py`'s raw boolean printed `S2_BREAKOUT` only because Variant A at $k=\vartheta^3$ is trivially infeasible whenever unpinned `k_6blk = 35.550 < 36.517`, and `S4_QH_BONUS=True` fired on single-power `alpha_qc(Q_H)=4`.)*

## 3. Artifacts & Independent Verification
- [`move1_t2_1_rconvj.py`](move1_t2_1_rconvj.py) · [`results_move1.json`](results_move1.json) · [`REPORT_MOVE1.md`](REPORT_MOVE1.md)
- [`move2_t2_2_signed_t_probe.py`](move2_t2_2_signed_t_probe.py) · [`results_move2.json`](results_move2.json) · [`REPORT_MOVE2.md`](REPORT_MOVE2.md)
- [`checks/verify_move1_move2.py`](checks/verify_move1_move2.py) — zero-shared-code verifier: **`OVERALL: PASS | failed=[]`** (`14 s`; incl. independent unreduced 49×49 / 40×40 `C_7^2` bracket `k=10.29` `+1.961e-12` vs `k=10.32` `-1.209e-06`, `n6_Kstar` err `6.66e-16`, `n12_A` err `2.26e-14`, `d=3` dual zeros, `r_{2->3}` arithmetic).

## 4. Next Move (Hand-Back to Move 3)
1. **Promote Move 1 (`R_conv_J`, `S1`):** Because `R_conv_J` crushes `R_2` by `+0.31` nats at `n=12` with `< 0.005` Jensen loss and depends only on scalar $\mathbb{E}_q[C_i]$, run a `d = 12..24` adversarial hitting-plane + non-crystal extreme-point sweep AND derive the **2-slope linear dual** ($m_i \in \{2\ln 2,\, 6\ln(3/2)\}$).
2. **De-prioritize `exp206`/`exp211` signed-$T$ lifts for all-$d$ $\Theta < \vartheta$** (`S2` collapses to the 2-block core with `r_{2->3} = 0.4142 < 3/7`). Optionally check `Q_H^{\boxtimes 2}` (`S4`) and `JSR` of row-dependent `d=700` substitution matrices (Move 3b), plus `S3` brand-new non-PSD/non-rank functionals (Move 3c).
