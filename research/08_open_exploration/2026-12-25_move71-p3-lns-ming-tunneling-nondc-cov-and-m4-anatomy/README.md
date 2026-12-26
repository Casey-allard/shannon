# Move 71 — Dual-Track `P3` Deep Audit (Conflict-1 LNS Tunneling, Non-DC Covariance & Exact `m_4 / d_H(-j) / s_x` Anatomy)

**Question:** After stripping out Move 70's DC-split confound from $\Gamma_{ij}$, does a real non-DC correlation remain, can conflict-1 ejection LNS tunnel past `I_108 / I_367` to break `G < 0.05`, and how do `m_4`, `E[p_4]`, `E[q_4]`, `d_H(-j)`, and `s_x > h(0)` separate $C_7^{2..10}$ from `r_1*`?

**Status:** **CLOSED — `OVERALL: PASS 32/32` (`AST = 14,106` nodes / `0` violations, `wick` 32c CPU `15.11 s`, `WICK_CLEAN`)**

## Files

- [`PROOF_NOTE_M71.md`](PROOF_NOTE_M71.md) — Confound correction, exact tables through $C_7^{10}\ I_{134705}$, and Move 72 `d_H(-j) <= 2` cylinder-packing target.
- [`m71a_track1_lns_ming_tunneling_and_nondc_cov_wick.py`](m71a_track1_lns_ming_tunneling_and_nondc_cov_wick.py) → [`m71a_out.json`](m71a_out.json) (`13.39 s`).
- [`m71b_track2_p3_m4_dh_and_tail_anatomy_wick.py`](m71b_track2_p3_m4_dh_and_tail_anatomy_wick.py) → [`m71b_out.json`](m71b_out.json) (`1.72 s`).
- [`checks/verify_move71.py`](checks/verify_move71.py) — Independent zero-shared-code local verifier (`32/32 PASS`, `0` AST violations).

## Headline Results

- **Move 70 $\Gamma_{ij}$ confound corrected:** `85.2%–102.1%` of Move 70's positive off-diagonal $\Gamma_{ij}$ was the trivial $p_0(1-p_0)$ DC-split (`93.8%` on $I_{367}$). Residual $r_{\mathrm{nonDC}}$ is modest: `+0.032 to +0.088` on $C_7^{4..7}$ (`-0.022` $I_{33}$, `-0.037` $I_{10}\times I_{33}$, `0.000` $C_5^5$ defect).
- **Conflict-1 ejection LNS tunneling (`C_5^4` `31/32` hit `G=0.0`, `0.18 s`):** New $C_7^4\ M=108$ IS (`ov = 0.991`) lowered $G$ to `0.074035`; full tunneling on $C_7^4\ M=100, 96$ (`ov = 0.020, 0.041`) stayed `0.080–0.085`; partial tunneling on $C_7^5$ (`M=363, ov=0.700`) stayed `0.0723–0.0725`. **`0` counterexamples `< 0.05`.**
- **Exact `d_H(-j)` localization & `m_4` anatomy (`1.72 s` through $C_7^{10}\ I_{134705}$):** **`99.5%`** of $u_I^* M^{(j)} u_I - k_3(0)$ on $I_{134705}$ lives at $d_H(-j) \le 4$ (**`53%` at `d_H(-j) = 2` alone!**); **`10.2%–18.9%`** of vertex-axis rows on $C_7^{5..10}$ exceed $h(0)=0.9479$ (vs `0.0%` on `KF_chiral`, $H^\perp$); $E[p_4] = 0.030\text{–}0.033$, $E[q_4] = 0.037\text{–}0.039$ (`2×–2.7×` above `r_1*`).
