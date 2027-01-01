# Move 138 — Exact Schur–Weyl $\mathrm{TH}$/$\mathrm{TH}'$/$N_+(C_5^{\boxtimes 4})$ Dual Audit · $C_7^{\boxtimes 2,3}$ $\mathrm{TH}'_3$/$N_+$ & $R_d(X)$ Envelope · Exhaustive $C_7^{\boxtimes 5,6}/H_7$ Quotient Screen

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Does exact Schur–Weyl $\mathrm{TH}'$/$N_+$ + Galois on $C_5^{\boxtimes 4}$ certify optimal dual bounds closing toward `0.48`, how tight is the Schur–Weyl $\mathrm{TH}$/$\mathrm{TH}'$/$\vartheta'_3$/$N_+$ $R_d(X)$ upper envelope on $C_7^{\boxtimes 2,3}$, and do exhaustive $C_7^{\boxtimes 5}/H_7$ (`14` orbits) or full-support $C_7^{\boxtimes 6}/H_7$ quotients beat `367` or `1,120`? |
| Builds on | Move 121 (`THEOREM_NOTE_M121_NONLINEAR_C5.md`), Move 135 (`Q_H^2/H_7`), Move 137 (`REPORT_M137_TH_C5_4_SIZE_BIASED_POTENTIAL_AND_LU1SQ_KLEINIAN.md`) |
| Assumption it breaks | Replaces Move 137's `5` unfactored sector blocks with exact Okounkov–Vershik Schur–Weyl irreps (`12×` faster, enabling independent dual PSD audits and $2^m$-clique $N_+$ cuts); tests the exact `R_d(X)` decay rate under `TH'_3`/`N_+` on $C_7^{\boxtimes 2,3}$; exhaustively screens all `14` `C_7^5/H_7` and all `9` full-support `C_7^6/H_7` orbits. |

## Current decision

**Status:** `closed` (all three Move 138 tracks passed single-threaded under `-W error`, zero warnings; superseded by Move 139; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **What became provable / measured:**
  - On $C_5^{\boxtimes 4}$, exact Schur–Weyl (`16` blocks `<= 20`, `1.21s` `max_sum = 25.000000 optimal`) certifies `TH'+Galois >= 0.364607` (`dual gap = 1.07e-8, stat = 1.33e-6, dual_min_eig = 4.69e-9`), and **`N_+ + TH' + Galois` jumps to `0.403046` (`0.10076/m`, `84.0%` of true `0.480000`, `2.52×` degree-2 SDP!)** in `6.18s`.
  - On $C_7^{\boxtimes 2,3}$, `N_+ + TH'_3` slashes `max sum d` to **`10.073862`** (`d = 2`) and **`35.531769`** (`d = 3`), yet `min -ln(max R_d)/d` drops `3.60×` (`0.01929 → 0.00536`, vs real `0.02868 → 0.02342`, `1.22×`), showing fixed-level 1-vertex $N_+$ cuts decay too fast in $d$ to force a constant asymptotic gap on $R_d$.
  - Exhaustive `C_7^5/H_7` (`14` orbits) caps at `336` (`350` in an earlier stochastic pass on `(0,1,1,1,2)`); high-support `C_7^6/H_7` (`10` orbits incl. all `9` full-support) peaks at `1,050` (`v=(1,1,1,1,2,2)`, `R_6 = 0.81853, Eadd = 68.58` vs `d6_M1120`: `R_6 = 0.86200, Eadd = 44.90`).
- **What changes next:** Test whether `TH'+Galois` / `N_+` scales linearly on $C_5^{\boxtimes 6}$ (`39` Schur–Weyl blocks `<= 48`) or yields a closed-form $m$-parameterized dual certificate from the dominant `r = 0, 1, 2` symmetric/hook dual blocks; on $C_7$, focus beyond fixed-level 1-vertex $N_+$ cuts and `H_7`-periodic quotients.

## Evidence

- **Full report:** [`REPORT_M138_SCHUR_WEYL_DUAL_NPLUS_C7_TH3_AND_H7_QUOTIENTS.md`](REPORT_M138_SCHUR_WEYL_DUAL_NPLUS_C7_TH3_AND_H7_QUOTIENTS.md)
- **Track 1 (`14.68s PASS`, `0` warnings):** [`check_track1_schur_weyl_c5_4_dual_and_nplus.py`](checks/check_track1_schur_weyl_c5_4_dual_and_nplus.py) · [`track1_results.json`](data/track1_results.json)
  - `m = 4`: `max_sum = 25.000000` (`optimal`); `TH+Galois = 0.332515` (`dual gap 7.92e-7`); `TH'+Galois = 0.364607` (`dual gap 1.07e-8`); **`N_+ + TH' + Galois = 0.403046` (`0.10076/m`)**.
- **Track 2 (`62.94s PASS`, `0` warnings):** [`check_track2_schur_weyl_c7_th3_and_rd_envelope.py`](checks/check_track2_schur_weyl_c7_th3_and_rd_envelope.py) · [`track2_results.json`](data/track2_results.json)
  - `d = 2`: `TH=TH'=11.006916`, `TH'_3=10.633270`, **`N_+ + TH'_3 = 10.073862`** (`max R_2 = 0.962149`); `d = 3`: `TH=TH'=36.517283`, `TH'_3=36.347915`, **`N_+ + TH'_3 = 35.531769`** (`max R_3 = 0.984043`).
- **Track 3 (`83.53s PASS`, `0` warnings):** [`check_track3_c7_h7_quotient_screen.py`](checks/check_track3_c7_h7_quotient_screen.py) · [`track3_results.json`](data/track3_results.json)
  - `C_7^5/H_7` (`14/14` orbits): top `336` (`R_5 = 0.851–0.863`); `C_7^6/H_7` (`10/23` high-support orbits): top `1,050` (`v=(1,1,1,1,2,2)`, `R_6 = 0.81853, Eadd = 68.58`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Schur–Weyl `m=4` `TH+Galois` `0.3325` / `TH'+Galois` `0.3646` dual audit | numerical (`optimal_inaccurate`, independent dual `gap<=7.9e-7`) | `track1_results.json` | `check_track1...py` | $C_5^{2,4}$ |
| `m=4` `N_+ + TH' + Galois` `0.403046` (`84.0%` of `0.48`) | numerical (`inacc`, cuts verified `<=1.7e-18`) | `track1_results.json` | `check_track1...py` | $C_5^{2,4}$ |
| `C_7^{2,3}` `N_+ + TH'_3` `10.074` / `35.532` & `R_d` decay `3.60×` | numerical (`inacc` on `TH'_3`/`N_+`, `TH`/`TH'` `optimal`) | `track2_results.json` | `check_track2...py` | $C_7^{2,3}$ |
| `C_7^5/H_7` (`14` orbits) & `C_7^6/H_7` (`10` orbits) `< 367` / `< 1,120` | computer-assisted (exact lift check) | `track3_results.json` | `check_track3...py` | $C_7^{5,6}$ |

## Closing summary

Move 138 remains `active` as the latest session anchor; Move 137 was marked `closed`. The corridor is unchanged. The exact Okounkov–Vershik Schur–Weyl engine opened `m = 4` `N_+ + TH' + Galois = 0.403046` (`84%` of `0.48`) in `6.18s`.
