# Move 69 — Dual-Track Step 3 Kill/Pass Gate (`E1` · `P1` · `P2` · `P3`)

**Question:** Do the four surviving Dual-Track Working Group mechanisms (`E1` coset lock-tax, `P1` `H_MIS` low-activity exclusion, `P2` self-energy-coupled Schur–Gibbs hole tilt, `P3` sparse coordinate-derivative compression $M^{(j)}$) survive unconfounded testing strictly above uniform $V^n$ and $H^\perp$ through $C_7^{\boxtimes 8}$ ($I_{12143}$, $N = 5{,}764{,}801$)?

**Status:** **CLOSED — `OVERALL: PASS 33/33` (`AST = 20,792` nodes / `0` violations, `wick` 32c CPU `609.68 s`, `WICK_CLEAN`)**

## Files

- [`PROOF_NOTE_M69.md`](PROOF_NOTE_M69.md) — Full mathematical scorecard, exact tables through $C_7^8\ I_{12143}$, and Move 70 follow-up.
- [`m69a_track2_hmis_low_activity_and_coset_locktax_wick.py`](m69a_track2_hmis_low_activity_and_coset_locktax_wick.py) → [`m69a_out.json`](m69a_out.json) (`372.12 s`).
- [`m69b_track1_schur_gibbs_and_sparse_mj_wick.py`](m69b_track1_schur_gibbs_and_sparse_mj_wick.py) → [`m69b_out.json`](m69b_out.json) (`237.56 s`).
- [`checks/verify_move69.py`](checks/verify_move69.py) — Independent zero-shared-code local verifier (`33/33 PASS`, `0` AST violations).

## Headline Verdict

- **`E1` (EXACT CONFIRMED):** `0 / 560` canonical $H^\perp \times V_2$ hyperplanes beat `I_367` at `0.580` (`best = 366.356949`); exact $s_c^{\mathrm{lock,bulk}}$ crossovers pinned on $C_7^{5..8}$ (`0.5795, 0.5958, 0.5939, 0.5912`).
- **`P1` (`H_MIS` KILLED as standalone `J_low` proof):** Controls vanish (`1.000`) and raw $I_n$ passes `16/16` above $H^\perp$, **but `J_low` ($\bar{\mu}_k \le 0.05$) locks out `H_MIS` (`g = 1.00000`) on `5/16` above-$H^\perp$ cases** (`6/6` $C_7^5$ at `mu=0.010–0.019`, plus $C_7^6\ k=6@0.600$ at `mu=0.0152`).
- **`P2` (MIXED / DIAGNOSTIC):** Pure Gibbs `p_H^{(8)}` beats `1.0` on `4/4` above-uniform cases (`1.015–1.052, mu=0.063–0.143`); **EMD ($\lambda>0$) collapses $\Psi_H^*/M$ exponentially** (`0.2005 → 0.0416 → 0.0232 → 0.0130 → 0.0039`).
- **`P3` (`PASS` — TRACK 1 CHAMPION):** Sparse $M^{(j)} = P_I K_{C_1}^{(j)} P_I$ matches the 1D-stencil bridge to `<= 1.44e-14` across all $C_7^{2..8}$; $G(I_n) \in [0.0626, 0.0937]$, $\bar{P}_1 \in [0.9116, 0.9401] < 0.9568$, and **$V_2^{(j)}$ (`0.0485→0.0577→0.0593`) + $|\Delta_3^{(j)}|$ (`0.0033→0.0045→0.0046`) rebound and stabilize at $n=7,8$** (vs `0.0000` all $C_5$, `+0.0060` $H^\perp$, `+0.058–0.095` `RAND`).

## Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- Resolves the Move 68-B confound ($V^n$ rate `3.24074` at `0.580` exceeded `5/6` of $C_7^{2..7}$) by testing strictly above uniform & $H^\perp$.
- `P1/E1` break `B19`, `M53-3`, `M54-B`. `P2` breaks `stage38 Thm CS38-D5-2` & `T4-KILL-1`. `P3` breaks `B03/B38/B39` (indefinite $H_{B_0}^{(j)}$) and degree-$\le 2$ $r_1^{\otimes n}$ mimicry (`Thm P3-0`, degree-3 $\Delta_3^{(j)}$).
