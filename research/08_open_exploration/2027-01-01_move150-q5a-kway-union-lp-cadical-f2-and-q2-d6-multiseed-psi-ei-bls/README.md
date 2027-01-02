# Move 150 — `Q5a` Unrestricted-$|N_\cup|$ $k$-Way LP & Exact `CaDiCaL` $\mathbb{F}_2$ SAT + `Q2` `d = 6` `1,103` Multi-Seed Sweep & Signed $\phi_1^{\otimes d}$ `E_I`-Guided A/B Test

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Q5a unrestricted-size k-way neighborhood-union intersection LP (breaking I_10=1.0) & exact CaDiCaL F_2 SAT on H_min cores + Q2 d=6 16x25s multi-seed coprime sweep & exact signed phi_1^d E_I-guided plateau BLS |
| Builds on | Move 149 (`H_min^(14/3)=47v chi_4=19`, `H_min^(19/4)=48v`, `DFZ+capR` `I_10=1.0`, `7×191=1,097`, `7×192=1,099`), Move 148 (`7×192=1,101`), Move 142 (`phi_1` / `E_I` gap anatomy) |
| Assumption it breaks | Removes the `|bu| <= 14` truncation from `t=2` subspace intersections and adds $k$-way `N_cup` chain/coarse cuts + `Z_P` meets; tests exact CDCL SAT (`CaDiCaL`) instead of heuristic WalkSAT; replaces long single `90s` runs with `16 × 25s` multi-seed restarts and tests direct signed $\phi_1^{\otimes d}$ `E_I` guidance vs. neutral BLS |

## Current decision

Closed (no certified corridor change: `3.258858884021 < Theta(C_7) <= 3.3176672073940954`). Track 1A broke `I_10 = 1.0` (`I_10 -> 1.5403`, `D_7 -> 1.7931`, `S_6 -> 2.5009`) while keeping `lb = 14/3` (`viols <= 1.998e-15`, `C_5^{*2} = 5.000000`). Track 1B passed all `5/5` `CaDiCaL` $\mathbb{F}_2$ calibrations (`0.19s–21.26s`) and diagnosed a plain Tseitin-XOR parity-CDCL wall above `~50v` (`warm_Sk4_K3` known-`SAT` and both `H_min` targets `UNKNOWN` at `60–180s`). Track 2 pushed unpolarized `d = 6` strictly past `3 × 367 = 1,101` to **`1,103`** (`7x192_km3_rm1_s0`, `25s`, `V_6 = 0.20899, E_I = 1.7169`, `25/25` slabs `kOptimal` `0` gain, **`17` short of `1,120`**) with `3` independent `25s` runs `>= 1,100` (`7×191 -> 1,100`), while controlled A/B testing proved fast neutral BLS (`322k/s -> 1,089`) decisively outperforms greedy `1-1` `E_I` guidance (`42k/s -> 1,030` min, `989` max).

## Evidence

- Report: [`REPORT_M150_Q5A_KWAY_LP_CADICAL_AND_Q2_D6_MULTISEED_PSI_BLS.md`](REPORT_M150_Q5A_KWAY_LP_CADICAL_AND_Q2_D6_MULTISEED_PSI_BLS.md)
- Track 1A (`34.94s PASS`): [`checks/check_track1a_q5a_kway_union_lp.py`](checks/check_track1a_q5a_kway_union_lp.py) → [`data/track1a_kway_lp_results.json`](data/track1a_kway_lp_results.json)
- Track 1B (`444.0s PASS` on `wick`): [`checks/check_track1b_q5a_cadical_f2.py`](checks/check_track1b_q5a_cadical_f2.py) → [`data/track1b_cadical_results.json`](data/track1b_cadical_results.json)
- Track 2 (`664.94s PASS`): [`checks/d6_psi_bls.c`](checks/d6_psi_bls.c), [`checks/check_track2_q2_d6_multiseed_and_psi_bls.py`](checks/check_track2_q2_d6_multiseed_and_psi_bls.py) → [`data/track2_results.json`](data/track2_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Unrestricted $k$-way `N_cup` + `Z_P` LP breaks `I_10 = 1.0` (`1.5403`, `D_7=1.7931`, `S_6=2.5009`), stays at `lb = 14/3` | computer-assisted (exact LP) | `data/track1a_kway_lp_results.json` | `viols: U_5=1.78e-15, U_49=2.00e-15` | `C_5^{*2} == 5.000000` |
| Plain Tseitin-XOR `CaDiCaL` $\mathbb{F}_2$ SAT passes `5/5` calibrations, hits parity-CDCL wall at `>= 138v` (`warm_Sk4_K3`, `Hmin143_K3`, `Hmin194_K4` `UNKNOWN`) | numerical / exact SAT | `data/track1b_cadical_results.json` | Exact GF(2) rank & diag/off checks | `G_27` `7 SAT/6 UNSAT`, `G_min 6 SAT`, `Cbar_7^2 5 SAT/4 UNSAT` |
| Unpolarized `7x192_km3_rm1_s0` reaches **`1,103`** (`> 3×367`), `7x191_km4_rm1_s0` reaches **`1,100`** (`25s`, `25/25` slabs `kOptimal` `0` gain) | numerical | `data/track2_results.json` | `verify_independent_set` (`0` conflicts) | `d=4` `pg=0: [105,106,105]` |
| Neutral BLS (`322k/s -> 1,089`) beats greedy `1-1` `E_I` selection (`pg=-1: 1,030`, `pg=+1: 989` at `42k/s`) | numerical | `data/track2_results.json` | Same seed/params A/B + `0` conflicts | `d=4` `pg=-1/0/+1` (`3×3`) |

## Closing summary

Unpolarized `d = 6` broke `3 × 367 = 1,101` for the first time (**`1,103`**, `17` short of `1,120`, with `3` independent `25s` seeds `>= 1,100`), cleanly validating fast neutral multi-seed restarts over greedy `1-1` `E_I`-descent. On `Q5a`, $k$-way `N_cup` cuts broke `I_10 = 1.0` (`1.5403`) without raising `lb` above `14/3`, and `CaDiCaL` confirmed that exact $\mathbb{F}_2$ closure on `H_min` requires native Gaussian-elimination XOR-CDCL or algebraic/Nullstellensatz methods rather than plain Tseitin-XOR. Next: large-batch (`60–100 × 25s`) neutral multi-seed sweeps on `7×192`/`7×191` (plus zero-overhead `E_I` kick-center/tie-break), and native XOR-CDCL / CryptoMiniSat on `wick` (if installed/authorized) for `H_min`.
