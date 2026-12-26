# Move 70 — Dual-Track `P3` Push (`70-A` Adversarial `min-G` & Multi-Axis Lift | `70-B` Exact $C_7^{\boxtimes 10}\ I_{134705}$ & Chiral Scaling)

**Question:** Does Move 69's `P3` plateau ($G \approx 0.070$, $\bar{P}_1 \approx 0.935$, $V_2 \approx 0.058$, $\Delta_3 \approx -0.0046$) hold universally through $C_7^{\boxtimes 10}\ I_{134705}$ ($N = 282{,}475{,}249$), alternative `W55555`, and chiral `d7..d10`, and can adversarial `min-G(I)` SA or multi-axis invariants ($\Gamma_{ij}$, $G_k(I; s_0)$) close the open gaps of `Thm P3-1`?

**Status:** **CLOSED — `OVERALL: PASS 32/32` (`AST = 14,612` nodes / `0` violations, `wick` 32c CPU `165.28 s`, `WICK_CLEAN`)**

## Files

- [`PROOF_NOTE_M70.md`](PROOF_NOTE_M70.md) — Full mathematical results, exact tables through $C_7^{10}\ I_{134705}$, and Move 71 roadmap.
- [`m70a_track1_adversarial_ming_and_multiaxis_wick.py`](m70a_track1_adversarial_ming_and_multiaxis_wick.py) → [`m70a_out.json`](m70a_out.json) (`17.56 s`).
- [`m70b_track2_p3_d10_and_chiral_scaling_wick.py`](m70b_track2_p3_d10_and_chiral_scaling_wick.py) → [`m70b_out.json`](m70b_out.json) (`147.72 s`).
- [`checks/verify_move70.py`](checks/verify_move70.py) — Independent zero-shared-code local verifier (`32/32 PASS`, `0` AST violations).

## Headline Results

- **`C_7^{10} I_{134705}` (`N = 282.5M`, exact `16,807`-bucket index, `24.94 s`, `bridge_err = 7.6e-14`):** `G = 0.06756`, `P_1 = 0.93946`, `u^T D^{jj} u = 0.08663`, `V_2 = 0.04977`, `Delta_3 = -0.00341 < 0` (`I_367^2` tensor err `0.00e+00`, `W55555` matches identically at `0.06840`, chiral `d7..d10` jump `2×–3.5×` higher `0.135–0.239`).
- **Coherent Multi-Axis Escape $\Gamma_{ij}(I)$:** `0.00000` identically on `C_5^2, KF_chiral`, `off = 0.00000` on `C_5^5` defect, **but strictly positive `off = +0.029 to +0.051` on ALL `C_7^{2..7}` + `W55555` + `min-G` IS** (`sum/n: 0.103 → 0.349`, `lam_max` growing with `n`).
- **Exact $k$-Axis Deficit $G_k(I; s_0) \le \frac{n}{k}\varepsilon_n(I)$ (`0.00e+00` violation):** $G_n(I; 1.0)$ alone already captures **`63.5%–73.7%`** of the entire Lovász–Shannon gap $\varepsilon_n(I_n)$ (`I_367: 0.01315/0.01819 = 72.3%`, `W55555: 73.7%`, `I_12143: 0.01504/0.02370 = 63.5%`).
- **Adversarial `min-G` Floor:** `C_5^4` calibration hit `0.00e+00`; `C_7^3` moved freely (`ov = 0.03–0.19`, `32/32`) and stayed **`>= 0.058016`** (`0` counterexamples `< 0.02`; `C_7^{4..6}` stayed at `ov = 1.0` due to dense-basin rigidity).

## Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- Breaks `B03/B38/B39` (PSD/positive-map cones) via indefinite $H_{B_0}^{(j)}$, coherent off-diagonal escape Gram $\Gamma_{ij}(I)$, and exact $B_0^k$ circulant deficit $G_k(I; s_0)$; breaks `Thm P3-0` degree-$\le 2$ mimicry via $\Delta_3^{(j)} \le 0$ and multi-axis coupling.
