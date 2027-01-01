# Move 135 — `S1` Gram Telescoping · `S3` `k = 4` `F1c` Kill Shot · `S4` `Q_H^2`/`Q_H^3` Subgroup Quotients

**Question:** Can exact $L_{u_1}$-Gram telescoping (`S1`), weighted cavity-MILP `k = 4` `F1c` kill shots (`S3`), and non-local `Q_H^3` subgroup quotients (`S4`) crack any of the three doors?

## Current decision

**Status:** `active` (Move 135 completed all three tracks; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **Broken assumption / scope:** Tests exact $S_n$-averaged `p × p` slice-Gram telescoping on `C_5, C_7, C_9` and `S1_p5_fluid_0.58` (plus `m_s(w)` KKT instability), attacks `Chunk 5`'s `k = 4` `F1c` frontier (`C_7^3 ⊠ Cbar_7` & `C_7^3 ⊠ C_5`) with weighted BLS + exact `HiGHS` weighted cavity-MILPs and `Z_2` reflection quotients, and screens non-local `H_7`/`H_49` subgroup quotients of `Q_H^2` and `Q_H^3`.
- **What changes next:** In `S1`, telescoping exposes `72.2%–84.8%` of $\ln R_n$ at the single final step `j = d` (`90.1%–97.9%` in `7^j > M`), so proving $g_n \not\to 0$ requires bounding $\Omega(n)$ sparse-suffix steps rather than the final step alone. In `S3` and `S4`, weighted cavity-MILP locked at `71/69/73` and `Q_H^3/H_7` locked at `84` (while **`Q_H^2 / H_7` achieved exact `21/21`**), motivating global/structured algebraic search rather than more local swaps.

## Evidence

- **Full report:** [`REPORT_M135_S1_GRAM_TELESCOPING_S3_F1C_K4_AND_S4_QH3_QUOTIENTS.md`](REPORT_M135_S1_GRAM_TELESCOPING_S3_F1C_K4_AND_S4_QH3_QUOTIENTS.md)
- **Track 1 (`2.44s PASS`, `0` warnings):** [`check_track1_s1_kkt_instability_and_gram_telescoping.py`](checks/check_track1_s1_kkt_instability_and_gram_telescoping.py) · [`track1_results.json`](data/track1_results.json)
  - `C_5` exact `m1=0, s_KKT=u_1, lnR=0`; every `C_7` code has `m1>0 => s_KKT=1.0`, `90.1%–97.9%` of $\ln R_n$ in sparse suffix `7^j > M`, `72.2%–84.8%` at `j = d`, and `12.8%–18.5%` final-step `{±1, ±2}` leakage (vs `0.0006` on `S1_p5_fluid_0.58`).
- **Track 2 (`64.67s PASS`, `0` warnings):** [`check_track2_s3_f1c_k4_killshot.py`](checks/check_track2_s3_f1c_k4_killshot.py) · [`track2_results.json`](data/track2_results.json)
  - `ANY_F1C_KILL = False`: `C_7^3 ⊠ Cbar_7` held `71` (`h = 33.62734`, `r_0^3 h = 0.971635`, `184k` swaps + `3,683` MILPs; asym2 moved to `[9,9,9,9,9,13,13]`); `C_7^3 ⊠ C_5` held `73` / `69` (`r_0^3 h = 0.968754`, `209k` swaps + `4,216` MILPs). `Z_2` MILPs timed out (`status=1`) at `6–8s`.
- **Track 3 (`17.57s PASS`, `0` warnings):** [`check_track3_s4_qh3_subgroup_quotients.py`](checks/check_track3_s4_qh3_subgroup_quotients.py) · [`track3_results.json`](data/track3_results.json)
  - **`Q_H^2 / H_7` (`v = [0,1,5,6]`, `deg = 312`): exact `3 × 7 = 21/21`!**
  - `Q_H^3 / H_49`: `14` independent pairs passed out of `2,500` draws (`0` `< 2,401` forbidden cosets).
  - `Q_H^3 / H_7` (`400` screened, `deg ∈ [11226, 14130]`): top 3 all hit `12 × 7 = 84` (`+0` topup).
