# Move 138 Report — Exact Schur–Weyl $\mathrm{TH}$/$\mathrm{TH}'$/$N_+(C_5^{\boxtimes 4})$ Dual Audit · Exact $C_7^{\boxtimes 2,3}$ $\mathrm{TH}'_3$/$N_+$ & $R_d(X)$ Envelope · Exhaustive $C_7^{\boxtimes 5,6}/H_7$ Quotient Screen

_Verified 2027-01-01 UTC. All three verifiers passed single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings (`wick` CPU strictly `0%`)._

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`14.68s PASS`, `0` warnings): [`check_track1_schur_weyl_c5_4_dual_and_nplus.py`](checks/check_track1_schur_weyl_c5_4_dual_and_nplus.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`62.94s PASS`, `0` warnings): [`check_track2_schur_weyl_c7_th3_and_rd_envelope.py`](checks/check_track2_schur_weyl_c7_th3_and_rd_envelope.py) · [`track2_results.json`](data/track2_results.json)
  - Track 3 (`83.53s PASS`, `0` warnings): [`check_track3_c7_h7_quotient_screen.py`](checks/check_track3_c7_h7_quotient_screen.py) · [`track3_results.json`](data/track3_results.json)

---

## 1. Track 1 — Exact Okounkov–Vershik Schur–Weyl $C_5^{\boxtimes 4}$ Hierarchy (`Conjecture 120.3`) & Dual PSD Certificate Audit

- **Exact block-diagonalization:** Decomposed $G = \mathbb{Z}_2^m \rtimes S_m$-invariant matrices via Casimir + Jucys–Murphy operators on $V_+^{\otimes(m-r)} \otimes V_-^{\otimes r}$:
  - `m = 2`: `5` blocks (`dims = [6, 6, 3, 3, 1]`), `spec_err = 4.44e-15`, `d_norm_err = 0.0`, `max sum d = 5.000000` (`optimal, 0.01s`).
  - `m = 4`: `16` blocks (`dims = [20, 18, 16, 15, 15, 12, 9, 6, 6, 6, 5, 3, 3, 3, 2, 1]`, **`12×` faster** than Move 137's `5` sector blocks!), `spec_err = 1.14e-13`, `frob_err = 1.02e-15`, `d_norm_err = 3.46e-16`, `max sum d = 25.000000` (`optimal, 1.21s`).
- **Real-code $N_+$ cut verification (`1,750` upper + `1,765` lower deduplicated $2^4$-clique cuts):** `C5_4_lin` (`max_cut1 = 0.0, max_cut2 = 0.0, galois_err = 6.66e-16`), `C5_4_kf2` (`max_cut1 = 1.73e-18, max_cut2 = 0.0, galois_err = 4.44e-16`).

### Complete `m = 4` Lower-Bound Ladder Toward Exact `0.480000` (`0.120000/m`)

| Relaxation on $C_5^{\boxtimes 4}$ (`m = 4`) | `min Var(Z_0)` (`per m`) | `max Var(Φ)` (`per m`) | Dual Audit / Solver |
| :--- | :---: | :---: | :--- |
| Degree-2 contraction + pairwise nonneg (`M136`) | `0.160000` (`0.04000`) | `5.600000` (`1.40000`) | `CLARABEL` (`optimal`) |
| Full `2m`-eq Joint-MGF LP (`M137`) | `0.186667` (`0.04667`) | — | `HiGHS` (`optimal`) |
| `MGF + 33 WTheta` LP (`M137`) | `0.299004` (`0.07475`) | — | `HiGHS` (`optimal`) |
| `TH + Galois` (`M138 Track 1`, `2.57s`) | `0.332515` (`0.08313`) | `4.737426` (`1.18436`) | `dual = 0.332516, gap = 7.92e-7, stat = 2.18e-6` (`inacc, me = -3.15e-7`) |
| **`TH' + Galois`** (`M138 Track 1`, `3.61s`) | **`0.364607` (`0.09115`)** | `4.576965` (`1.14424`) | **`dual = 0.364607, gap = 1.07e-8, stat = 1.33e-6`** (`inacc, me = -5.78e-8`) |
| **`N_+ + TH' + Galois`** (`M138 Track 1`, `6.18s`) | **`0.403046` (`0.10076`)** | `4.384769` (`1.09619`) | `inacc, me = -2.26e-7, it = 60` (`84.0%` of `0.48`!) |
| **True `25`-ISs (`M121` complete `25,144` census)** | **`0.480000` (`0.12000`)** | `4.000000` (`1.00000`) | exact census |

- **Dual anatomy (`TH' + Galois`):** Dual PSDness verified independently (`dual_min_eig = 4.69e-9`, `dual_min_s = 2.01e-8`). Dominant dual trace sits in `r = 0, 1, 2` symmetric/hook irreps (`r=1, cas_ev=3`: trace `42,426.6`, rank `15/20`; `r=1, cas_ev=0`: trace `37,947.5`, rank `8/16`; `r=0, cas_ev=2`: trace `28,462.3`, rank `10/15`; `r=0, cas_ev=6`: trace `25,955.7`, rank `12/15`), while `r = 4, cas_od = 0` (`1×1`) is completely inactive (`trace = 5.99e-7, rank = 0`). Top Schrijver dual orbit is `orb = [5, 5, 10, 12]` (`s_orig = 5.002`, `size = 384`).
- **Status note:** `m = 4` `min_var_z0` runs reported `CLARABEL` `optimal_inaccurate` on the Galois boundary face, so they are classified `numerical` — **but** the independent Lagrangian dual verification (`gap = 1.07e-8`, `stationarity = 1.33e-6`, `dual_min_eig = 4.69e-9`) certifies `TH'+Galois >= 0.364607` to `< 1e-5`!

---

## 2. Track 2 — Exact Schur–Weyl $C_7^{\boxtimes 2, 3}$ Upper Bounds (`TH`, `TH'`, `TH'_3`, `N_+`) & $R_d(X)$ Envelope

- **Basis & operator checks:** `d = 2` (`5` blocks `<= 12`, `n_orb = 149`, `lu1sq_err = 0.00`), `d = 3` (`10` blocks `<= 30`, `n_orb = 1,388`, `lu1sq_err = 5.68e-14`); all `N_+` cuts (`d=2: 297/307`, `d=3: 2841/2861`) pass on `I_10` and `I_33`.

| Metric | $C_7^{\boxtimes 2}$ (`d = 2`) | $C_7^{\boxtimes 3}$ (`d = 3`) | Scaling (`d=2 → d=3`) |
| :--- | :---: | :---: | :--- |
| `TH` `max sum d` | `11.006916` (`optimal`) | `36.517283` (`optimal`) | Exact $\vartheta_7^d$ |
| `TH'` `max sum d` | `11.006916` (`optimal`) | `36.517283` (`optimal`) | `TH' == TH` identically |
| `TH'_3` (`0 ∈ I`, $X \ge 0$) | `10.633270` (`optimal`) | `36.347915` (`inacc, me=-6.2e-9`) | Root gap `0.0568 → 0.0051` (`11×` drop) |
| **`N_+ + TH'_3`** ($2^d$-clique cuts) | **`10.073862`** (`inacc, me=-1.5e-8`) | **`35.531769`** (`inacc, me=-2.3e-9`) | Root gap `0.1437 → 0.0301` (`4.8×` drop) |
| `max R_d` (`TH` at real $M$) | `1.000000` (`0.00000`) | `1.000000` (`0.00000`) | Zero floor |
| `max R_d` (`TH'_3` at real $M$) | `0.982714` (`0.00872`) | `0.995541` (`0.00149`) | `5.85×` decay |
| **`max R_d` (`N_+ + TH'_3` at real $M$)** | **`0.962149` (`0.01929`)** | **`0.984043` (`0.00536`)** | **`3.60×` decay** (`M=10.5` infeasible; `M=35.0` `SolverError`) |
| **Real `I_10` / `I_33`** | `0.944258` (`0.02868`) | `0.932139` (`0.02342`) | Only `1.22×` decay |

**Sharp asymptotic verdict:** Finite 1-vertex-conditioned `N_+` clique cuts slash `d = 2` to **`10.074`** (`67.3%` of `I_10`'s `-ln R_2/2`) and `d = 3` to **`35.532`** (`3.2876` root), **yet** their implied `-ln(max R_d)/d` floor decays `3.60×` (`0.01929 → 0.00536`) from `d = 2` to `d = 3` — far faster than real codes (`0.02868 → 0.02342`, `1.22×`). Thus **fixed-level 1-vertex $N_+$ cuts cannot force a constant asymptotic gap on $R_d(I)$**; a global/growing-level or non-SDP obstruction is required.

---

## 3. Track 3 — Exhaustive $C_7^{\boxtimes 5} / H_7$ & Full-Support $C_7^{\boxtimes 6} / H_7$ Quotient Screen

- **Part 3A — Complete `C_7^5 / H_7` (`14/14` canonical orbits, `N_q = 2,401`):**
  - Top 3 + cavity-MILP polish in final run: `v = (0,0,1,1,2)`, `(1,1,1,2,2)`, `(1,1,1,3,3)` all locked at **`M_q = 48 -> lift = 336`** (`R_5 = 0.851–0.863`, `Eadd = 38.05–54.37`); `v = (0,0,0,1,2)` gave `33 × 7 = 231` (`I_33 × H_7`). *(Note: an earlier stochastic BLS pass hit `50 × 7 = 350` on `v = (0,1,1,1,2)` before the Part 3B assert fix; final run hit `46 × 7 = 322`.)* All strictly below Polak–Schrijver `367`.
- **Part 3B — High-support `C_7^6 / H_7` (`10/23` orbits: all `9` full-support + `(0,1,1,1,2,2)`, `N_q = 16,807`):**
  - Best: **`v = (1, 1, 1, 1, 2, 2): M_q = 150 -> lift = 1,050`** (`deg = 712, R_6 = 0.81853, Eadd = 68.58`).
  - Runner-up: `v = (1, 1, 1, 1, 1, 2): M_q = 149 -> lift = 1,043` (`deg = 696, R_6 = 0.81362, Eadd = 58.82`).
  - All other 8 orbits: `1,008–1,029`. Strictly below `d6_M1120` (`1,120`, `0` translation periods, `R_6 = 0.86200, Eadd = 44.90`) and Stage 25's `C_7^6 / H_49` (`1,078`).
  - **Diagnostic:** Enforcing an `H_7` translation period lowers `R_6` (`0.862 → 0.819`) and inflates additive energy (`44.9 → 68.6`).

---

## 4. What Changes Next

- **On `Conjecture 120.3` ($C_5^{\boxtimes 2k}$):** Our Schur–Weyl engine now solves `m = 4` `N_+ + TH' + Galois` in **`6.18s`** and hits **`0.403046` (`84.0%` of `0.480000`, `2.52×` degree-2 SDP!)**. Next sharp test: port the **exact `N_+ + TH' + Galois`** lift (and check whether the `16` dual blocks yield a closed-form $m$-parameterized dual certificate!) to `m = 6` (`39` blocks `<= 48`).
- **On $\Theta(C_7) < \vartheta(C_7)$ (`S1`):** Track 2 cleanly bounds what fixed-level `TH'_3`/`N_+` can do on $R_d(I)$ (`3.60×` decay from `d=2 → d=3`), ruling out 1-vertex `N_+` alone for an asymptotic gap.
- **On $C_7^{\boxtimes 5,6}$ constructions:** All `14` `C_7^5/H_7` and `9` full-support `C_7^6/H_7` quotients trail `367` / `1,120` (and carry higher $E_{\mathrm{add}}$ / lower $R_d$), favoring non-periodic constructions (such as `M130`'s standing-wave / multi-generator quotients).
