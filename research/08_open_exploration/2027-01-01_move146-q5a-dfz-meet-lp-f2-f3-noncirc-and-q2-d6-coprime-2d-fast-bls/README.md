# Move 146 — `Q5a` Exact $R = 4.90$ $I_{10}$ Realization, DFZ Subspace-Meet LP & Non-Circulant $\mathbb{F}_2/\mathbb{F}_3$ Search + `Q2` Coprime 2D Abelian Beatty Fast-BLS (`1,083`)

| Field | Value |
| :--- | :--- |
| Status | closed (set in `research/campaigns.json`) |
| Started | 2027-01-01 |
| Question | `Q5a` 14/3 polymatroid anatomy, exact `R=4.90` `I_10` realization, auxiliary subspace-meet (DFZ 5-atom) LP on `Cbar_7^{*2}`, and discrete C99 non-circulant `F_2` vs `F_3` search on `Cbar_7^{*2}[K_3,K_4]` + `Q2` fast `1-1` C99 BLS coprime 2D-Beatty sweep near `theta_7^6=1,334` and tubular slab-cavity push. |
| Builds on | Move 144 (`Thm 144.1`, `2D_13x103 -> 1,076`), Move 145 (`14/3` polymatroid LP, `1-2`/`2-3` aug BLS), Step 16 `G_min`, Move 142 gap anatomy |
| Assumption it breaks | Replaces fixed `R=5.0` upper bound on `H_f^D(Cbar_7^{*2})` with exact `I_{10}` `490x49` `R=4.90`, extends 4-atom Ingleton to 5-atom virtual subspace-meet DFZ LPs, breaks `GL_r(F_p)` gauge via `K`-pivot clamping + hard `diag!=0` row-level WalkSAT, and restores `~300k/s` `1-1` BLS across 12 coprime 2D Abelian Beatty pairs |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain `[Open]`).
- **`Q5a`:** Exact all-field window tightened **`30%`** to **`[14/3, 49/10] = [4.666667, 4.900000]`** via verified `490 × 49` `0/1` `U_49` (`I_10` translates). Virtual subspace-meet DFZ 5-atom LP stays locked at **`14/3`**, and calibrated `K`-pivot WalkSAT (`10/10` exact calibrations) sees a monotone `+20`/rank staircase with no `F_2/F_3` parity split (`K_3: 10/30/50 vs 6/32/48`; `K_4: 16/36/54 vs 14/34/58`).
- **`Q2`:** Fast `1-1` C99 BLS (`252k–333k steps/s`, `2-3` gated `< 1,020`) pushed **`2D_7x191_SA` (`N=1,337`, `edges=1,315`, `mis=742 kOptimal`) to `1,083`** (`+7` over Move 144 `1,076`, `span=26`, `V_6=0.23131`). `15/15` anisotropic 3D/4D slab cavities (`kOptimal`) gave `0` gains (`< 1,120`).

## Evidence

- Full report: [`REPORT_M146_Q5A_DFZ_MEET_LP_FF_NONCIRC_AND_Q2_D6_COPRIME_FAST_BLS.md`](REPORT_M146_Q5A_DFZ_MEET_LP_FF_NONCIRC_AND_Q2_D6_COPRIME_FAST_BLS.md)
- Track 1 verifier & data: [`checks/ff_noncirc_minrk.c`](checks/ff_noncirc_minrk.c), [`checks/check_track1_q5a_dfz_meet_lp_and_ff_noncirc.py`](checks/check_track1_q5a_dfz_meet_lp_and_ff_noncirc.py) (`160.37s PASS`), [`data/track1_results.json`](data/track1_results.json)
- Track 2 verifier & data: [`checks/d6_fast_bls_and_coprime.c`](checks/d6_fast_bls_and_coprime.c), [`checks/check_track2_q2_d6_coprime_2d_fast_bls.py`](checks/check_track2_q2_d6_coprime_2d_fast_bls.py) (`180.78s PASS`), [`data/track2_results.json`](data/track2_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| $\mathcal{H}_f^D(\overline{C_7}^{*2}) \le 49/10 = 4.900000$ all fields/division rings | proved (computer-assisted, exact arithmetic) | `U_49` (`490×49` `0/1`): `49/49` diag `== I_10`, `392/392` adj `== 0`, `rk == 49` | Exhaustive block equality assert in `track1_results.json` | All-field `0/1` indicator |
| `DFZ-MEET` (`12` virtual meet pairs, `42,994` rows) gives `14/3` | computer-assisted (exact LP) | `max_viol <= 3.11e-15` on both `R=5.0` and `R=4.90` | HiGHS `kOptimal` + dual-realization check | `C_5^{*2} == 5.000000` (`viol=0.0`) |
| `K`-pivot hard-`diag!=0` WalkSAT finds no `F_2/F_3` split on `K_3, K_4` | numerical | `K_3: 10/30/50 vs 6/32/48`; `K_4: 16/36/54 vs 14/34/58` | `10/10` exact rank-verified calibrations | `G_27` (`7/6`), `G_min` (`F_2=6/F_3!=6`), `Cbar_7^2` (`5/4`) |
| `2D_7x191_SA` + `30s` `fast_bls` reaches `1,083` (`rate=3.204582`) | numerical (0-conflict verified) | `8.78M` steps (`293k/s`), `span=26`, `V_6=0.23131`, `15/15` slabs `kOptimal` `0` gain | Independent pairwise conflict check | `M144 13x103: 1,072/1,069` vs `13x101: 1,032` (`span=90`) |

## Closing summary

Exact all-field window for $\overline{C_7}^{*2}$ narrowed `30%` to `[14/3, 49/10]`, virtual subspace-meet DFZ LPs stay at `14/3`, non-circulant `F_2/F_3` WalkSAT sees no parity split (`+20`/rank staircase), and unpolarized coprime 2D Abelian Beatty seeds climbed to **`1,083`** (`2D_7x191_SA`, `+7` over Move 144, `+82` over random). Certified corridor unchanged. Next: exact SAT/Nullstellensatz check on `K_3 r=14`/`K_4 r=19` (if `wick` authorized) or clique-aware non-polymatroid cuts on `Q5a`, and `7 × p` low-edge coprime 2D Beatty + deeper `fast_bls` / non-Euclidean `base-ω` seeds on `Q2`.
