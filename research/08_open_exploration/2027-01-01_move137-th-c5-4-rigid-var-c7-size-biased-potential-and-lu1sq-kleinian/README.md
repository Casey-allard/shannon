# Move 137 — Exact $\mathrm{TH}$/$\mathrm{TH}'(C_5^{\boxtimes 4})$ Galois-Face Hierarchy · Scale-Invariant $C_7$ Size-Biased Potential $R_d(I)$ · $L_{u_1}^2$-Guided BLS & Kleinian Base-$\omega$ Sweep

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Does symmetry-reduced $\mathrm{TH}$/$\mathrm{TH}'(C_5^{\boxtimes 4})$ preserve $\operatorname{Var}(Z_0)/m = 0.12$ where degree-2 SDP and 1-copy weighted-$\vartheta$ MGF LP collapse, does $C_7$'s scale-invariant size-biased potential $R_d(I)=\mathbb{E}_\nu[m_{u_1}]$ + $L^4$/integrality separate real codes from `p_mix`, and does $\max \sum m_{u_1}(w)^2$ BLS or untested Kleinian base-$\omega$ packing break $C_7^{\boxtimes 4}$ (`108`) / $C_7^{\boxtimes 6}$ (`> 1,120`)? |
| Builds on | Move 121 (`THEOREM_NOTE_M121_NONLINEAR_C5.md`), Move 130 (`REPORT_M130_COMPLEX_PHASE_PHASON_AND_GALOIS_QUANTIZATION.md`), Move 133 (`Thm 133.1`), Move 134 (`C_9` `3u_1^2+u_1^3=1`), Move 136 (`REPORT_M136_NONLINEAR_01_MGF_CONTRACTION_C5_TO_C7.md`) |
| Assumption it breaks | Replaces 1-shift/degree-2 $C_5$ relaxations (`M136`: `0.16 -> 0.00`) with exact $\mathbb{Z}_2^m \rtimes S_m$ symmetry-reduced $\mathrm{TH}$/$\mathrm{TH}'(C_5^{\boxtimes 4})$ + Galois face $\tau(M_5)^{\otimes 4} d = \mathbf{1}$; replaces local unweighted multiplicity heuristics with exact $L_{u_1}^2$-potential BLS; tests zero-prior-art Kleinian base-$\omega$ binary maps. |

## Current decision

**Status:** `closed` (all three Move 137 tracks passed single-threaded under `-W error`, zero warnings; superseded by Move 138; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **What became provable / measured:**
  - On $C_5^{\boxtimes 4}$ (`m = 4`), imposing the exact Galois face $M_5^{\otimes 4} d = \mathbf{1}, \tau(M_5)^{\otimes 4} d = \mathbf{1}$ nearly **doubles** `TH(C_5^4)`'s lower bound (`0.1711 -> 0.3317`), and adding Schrijver $X \ge 0$ (`TH'`) lifts it strictly further to **`0.3641` (`0.0910/m`, `2.28×` degree-2 SDP!)** — while 1-copy $\vartheta$/$\vartheta'$ Hessian (`2.2180 > 1.6`) and `+33 WTheta` MGF LP still decay $O(1/m)$.
  - On $C_7$, $R_d(I) = \mathbb{E}_\nu[m_{u_1}] = e^{-d H_2^{\mathrm{fiber}}}$ captures **`85.1%–87.5%`** of $g_d$ at `d = 5, 6` (`84%–85%` of $\nu$-mass strictly below `1`, `0` exact `m_{u_1}=1` outside $I$, vs `44` on `C_9^3` `M=75`). Krawtchouk Boolean-pair integrality proves `M = 11` infeasible at `d = 2` (`0.01s`), with `n = 4, 5` timing out at `5.0s`.
  - First-ever Kleinian base-$\omega$ register maps ($\omega^k \bmod \mathfrak{p}_7$ period `3`: `[1,4,2]`) beat $\mathbb{Z}_7$-linear everywhere, beat $3^d$ at `d = 3` (`29`) and `d = 4` (`85`), and beat `M130` phason `558` at `d = 6` (`721`), but plateau near $3^d$ under greedy pruning. Local `max_lu1_sq` BLS peaks at `105` on $C_7^{\boxtimes 4}$ and locks at `1,120` on $C_7^{\boxtimes 6}$ (`cold: 703 -> 944`).
- **What changes next:** Extract/test dual certificates of `TH'+Galois` on $C_5^{\boxtimes 4}$ (`0.3641`) and probe whether `TH'+Galois` remains $\Omega(m)$ at $m = 6$; on $C_7$, couple $R_d(I)$ / `eq1_out == 0` with global non-local moves rather than 1-1 plateau potentials.

## Evidence

- **Full report:** [`REPORT_M137_TH_C5_4_SIZE_BIASED_POTENTIAL_AND_LU1SQ_KLEINIAN.md`](REPORT_M137_TH_C5_4_SIZE_BIASED_POTENTIAL_AND_LU1SQ_KLEINIAN.md)
- **Track 1 (`156.71s PASS`, `0` warnings):** [`check_track1_c5_th4_symmetry_sdp_and_mgf_wtheta.py`](checks/check_track1_c5_th4_symmetry_sdp_and_mgf_wtheta.py) · [`track1_results.json`](data/track1_results.json)
  - Galois $V_{ij}=\sigma(U_{ji})$ (`err = 0.00`), self-shift $\mathbb{E}_S[\operatorname{Var}(Z_0)] = \frac{4}{25}(m+W_2)$ (`<= 1.11e-15`), Hessian `2.21803397` (`exact 2.21803399`).
  - `m = 2` `TH/TH'+Galois` locks `Var(Z_0) = 0.240000, Var(Phi) = 2.000000`.
  - `m = 4` `TH+Galois`: `min Var(Z_0) = 0.331716` (`inacc, min_eig=-3.12e-6`); `TH'+Galois`: **`0.364099`** (`inacc, min_eig=-1.01e-7`, `Var(Phi)=4.579503`, `sum=6.399998`).
- **Track 2 (`10.32s PASS`, `0` warnings):** [`check_track2_c7_size_biased_potential_and_pmix_l4_milp.py`](checks/check_track2_c7_size_biased_potential_and_pmix_l4_milp.py) · [`track2_results.json`](data/track2_results.json)
  - Exact `R_d == E_psi` across `12` $C_5, C_7, C_9$ codes (`I_367: 87.5%, eq1_out=0, nu_b1=0.8406, Eadd=49.55`; `d6_M1120: 85.1%, Eadd=44.90`; `C9_M75: eq1_out=44`).
  - Krawtchouk Int-Pair MILP: `n=2` proves `M=11` infeasible (`M=10` exact, `0.01s`); `n=3` feasible `M=36`; `n=4,5` timeout (`status=1`).
- **Track 3 (`113.25s PASS`, `0` warnings):** [`check_track3_c7_lu1sq_bls_and_kleinian_base_omega.py`](checks/check_track3_c7_lu1sq_bls_and_kleinian_base_omega.py) · [`track3_results.json`](data/track3_results.json)
  - `C_7^4` 4-way BLS (`5` seeds): `max_lu1_sq` hits `max=105, mean_R4=0.89245` (`mean=103.40`); cavity-MILP `105->105`.
  - `C_7^6`: warm `d6_M1120` locked (`1120->1120`, `R=0.86200`, `drift=2.0e-14`); cold `703->944` (`drift=5.2e-15`).
  - Kleinian base-$\omega$ (`omega^k mod p_7 = [1,4,2,...]`): `reg = 29, 85, 243, 721` (`d = 3..6`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Galois $V_{ij}=\sigma(U_{ji})$ & self-shift $\frac{4}{25}(m+W_2)$ | proved (written) + verified | `track1_results.json` (`err<=1.11e-15`) | `check_track1...py` | $C_5^{2,4,6}$ (`8` codes) |
| 1-copy $\vartheta$/$\vartheta'$ Hessian `2.218034 > 1.6` & `+33 WTheta` MGF LP decay | numerical / computer-assisted | `track1_results.json` | `check_track1...py` | $C_5$, `m=2..16` |
| `m=4` `TH+Galois` `0.3317` / `TH'+Galois` `0.3641` (`min Var(Z_0)`) | numerical (`optimal_inaccurate`, `min_eig` audited) | `track1_results.json` | `check_track1...py` | $C_5^{2,4}$ |
| $R_d(I) = \mathbb{E}_\nu[m_{u_1}] = e^{-d H_2^{\mathrm{fiber}}}$ & `eq1_out` split | proved (written) + verified | `track2_results.json` (`err<=1e-11`) | `check_track2...py` | $C_5, C_7, C_9$ (`12` codes) |
| Krawtchouk Int-Pair MILP kills `M=11` at `d=2` | computer-assisted (exact) | `track2_results.json` (`status=2`) | `check_track2...py` | $C_7^{2,3}$ (`n=4,5` timeout) |
| `max_lu1_sq` BLS & Kleinian base-$\omega$ sweep (`29,85,243,721`) | computer-assisted | `track3_results.json` (`drift<=2.9e-14`) | `check_track3...py` | $C_7^{3,4,5,6}$ |

## Closing summary

Move 137 remains `active` as the latest session anchor; Move 136 was marked `closed`. The corridor is unchanged. The sharpest new lever is the `m = 4` **Galois-face + Schrijver $\mathrm{TH}'$** lift (`0.160 -> 0.364` on $C_5^{\boxtimes 4}$, `2.28×` degree-2 SDP).
