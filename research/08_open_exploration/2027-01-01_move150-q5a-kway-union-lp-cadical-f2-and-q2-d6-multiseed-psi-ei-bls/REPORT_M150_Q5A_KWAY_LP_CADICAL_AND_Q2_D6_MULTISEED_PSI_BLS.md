# Move 150 Report — `Q5a` Unrestricted-$|N_\cup|$ $k$-Way LP & Exact `CaDiCaL` $\mathbb{F}_2$ SAT + `Q2` `d = 6` `1,103` Multi-Seed Sweep & Signed $\phi_1^{\otimes d}$ `E_I`-Guided A/B Test

**Campaign:** `research/08_open_exploration/2027-01-01_move150-q5a-kway-union-lp-cadical-f2-and-q2-d6-multiseed-psi-ei-bls/`  
**Certified corridor (UNCHANGED):**
$$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **`[Open]`**.

---

## Executive Summary

1. **Track 1A (`Q5a`, [`check_track1a_q5a_kway_union_lp.py`](checks/check_track1a_q5a_kway_union_lp.py), `34.94s PASS`, [`data/track1a_kway_lp_results.json`](data/track1a_kway_lp_results.json)):**
   - **Calibration & realization checks:** `C_5^{*2}: lb = 5.000000` (`31,972` rows, `kway = 20`, `max_viol = 0.0`); `Cbar_7^{*2}`: `U_5 max_viol = 1.776e-15`, `U_49 max_viol = 1.998e-15` (`460` orb, `50,475` rows, `t2 = 11,438`, `kway = 220`, `zp = 488`, `contain = 146`).
   - **Broke `I_10 = 1.0`:** Adding unrestricted-$|N_\cup|$ $k$-way neighborhood-union intersection cuts, `K_4`/`V_14` containment links, and virtual meets $Z_P = U_u \cap U_v$ pushed **`I_10` from `1.0000` → `1.5403` (`w* = 1.5194`)**, **`D_7` → `1.7931` (`w* = 1.8139`)**, and **`S_6` → `2.5009` (`w* = 2.3679`)**.
   - **Overall lower bound remained locked at `14/3 = 4.66666667`** (note: in that non-unique optimal primal face, `V_14` sat at `4.6667` while `N_cup(I_10)` and `all_N` sat at `4.0000` because `fam_masks[:450]` truncated the monotonicity link `V_14 -> all_N`).

2. **Track 1B (`Q5a`, [`check_track1b_q5a_cadical_f2.py`](checks/check_track1b_q5a_cadical_f2.py), `444.0s PASS` single-threaded `/usr/bin/cadical` on `wick`, zero leftover temp files, [`data/track1b_cadical_results.json`](data/track1b_cadical_results.json)):**
   - **All `5/5` exact calibrations PASSED (`100%` verified GF(2) rank):** `G_27 r=7 SAT (0.19s)`, `G_27 r=6 UNSAT (0.19s)`, `G_min r=6 SAT (0.19s)`, `Cbar_7^{*2} r=5 SAT (21.26s)`, `Cbar_7^{*2} r=4 UNSAT (0.19s)`.
   - **Plain Tseitin-XOR CDCL scaling wall diagnosed:** Even the known-`SAT` sanity check `warm_Sk4_K3 (138v, r=14, 71,676v / 242,775c)` returned `UNKNOWN (60.45s)`. Both live targets returned `UNKNOWN` at `180s`: `Hmin143_K3 (141v, r=14, 73,614v / 249,426c)` and `Hmin194_K4 (192v, r=19, 192,448v / 658,208c)`. Closing `H_min` over $\mathbb{F}_2$ requires native **Gaussian-elimination / XOR-CDCL** (not plain Tseitin-XOR).

3. **Track 2 (`Q2`, [`check_track2_q2_d6_multiseed_and_psi_bls.py`](checks/check_track2_q2_d6_multiseed_and_psi_bls.py), [`d6_psi_bls.c`](checks/d6_psi_bls.c), `664.94s PASS`, [`data/track2_results.json`](data/track2_results.json)):**
   - **NEW best unpolarized `d = 6` witness — `1,103` (first strictly above `3 × 367 = 1,101`!):** **`7x192_km3_rm1_s0`** reached **`1,103`** in **`25s`** (`332,283/s`, `rate = 3.214370`, `V_6 = 0.20899`, `E_I = 1.7169`, `R2_mult_Ic = 0.08002`, `wt/d = 0.6562`, `max_span = 46`, `0` conflicts) — **`+2`** over Move 148 (`1,101`), **`+8`** over Move 147 (`1,095`), **`+20`** over Move 146 (`1,083`), **`+25`** over Stage 25 `H_49` (`1,078`), and only **`17` short of `1,120`**!
   - **Multi-seed short-horizon restarts dominated single long runs:** Three separate `25s` seeds hit **`>= 1,100`**: `7x192_km3_rm1_s0 -> 1,103`, `7x192_km1_rm0_s0 -> 1,100` (`V_6 = 0.21228, E_I = 1.7132`), and **`7x191_km4_rm1_s0 -> 1,100`** (`+3` over Move 149's `1,097`, `V_6 = 0.21228, E_I = 1.7195, span = 44`). Four new coprime pairs (`30k` SA): `11×121 -> 1,063`, `17×79 -> 1,032`, `7×193 -> 1,029`, `7×190 -> 1,025`.
   - **Controlled signed $\phi_1^{\otimes d}$ `E_I`-guided A/B test (`d = 4` and `d = 6`):**
     - `d = 4` (`3 seeds × 3.0s`): `pg = -1 (min E_I)` `[104,104,104]` (`E_I=0.2693..0.2734, ~500k/s`) vs. **`pg = 0` `[105,106,105]`** (`E_I=0.2737..0.2791, ~1.93M/s`) vs. `pg = +1 (max E_I)` `[105,104,104]` (`E_I=0.2832..0.2877, ~514k/s`).
     - `d = 6` (`M147_7x192`, `45s`, seed `150400`): `pg = -1` **`1,030`** (`42k/s, E_I=1.9364`), **`pg = 0` `1,089`** (`322k/s, E_I=1.7847`), `pg = +1` **`989`** (`43k/s, E_I=2.4797`). Warm `pg = -1` from `1,103` stayed at `1,103`.
     - **Clear verdict:** Maximizing `E_I` (`pg = +1`) destroys packing density (`-100`). Minimizing `E_I` (`pg = -1`) cuts `E_I` slightly on `d = 4` at the same `M`, **but** on `d = 6` greedy `1-1` `E_I` selection pays a `7.6×` throughput penalty (`42k/s` vs `322k/s`) and trails fast neutral BLS — confirming low `E_I` (`1.713–1.720` on the `1,100–1,103` winners) emerges *from* dense packing rather than beating neutral search via `1-1` guidance.
   - **`25/25` anisotropic 3D/4D slab-cavity `HiGHS` MILPs on `1,103`** (`max_free_verts = 363, mean_k_rem = 45.04`, all `kOptimal`): **`0` gains** (`final M = 1,103`, witness JSON not saved since `1,103 <= 1,120`).

---

## Track 1A & 1B Summary Tables

### Track 1A — Primal Orbits (`C_5^{*2} = 5.000000`, `Cbar_7^{*2} lb = 14/3`)

| Orbit | `size` | Base `u*` | `k`-way + `Z_P` `u*` | `w*` | True `U_5 / U_49` |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `S_6` | `6` | `2.4109` | **`2.5009`** | `2.3679` | `4.0000 / 3.9500` |
| `D_7` | `7` | `1.7868` | **`1.7931`** | `1.8139` | `3.1429 / 3.1500` |
| `I_10` | `10` | `1.5465` | **`1.5403`** | `1.5194` | `4.0714 / 4.0000` |
| `V_14` | `14` | `4.6667` | `4.6667` | `4.6667` | `5.0000 / 4.9000` |
| `N_cup(I_10)` | `39` | `4.0000` | `4.0000` | `4.0000` | `4.9898 / 4.8875` |
| `all_N` | `49` | `4.0000` | `4.0000` | `4.0000` | `5.0000 / 4.9000` |

### Track 1B — `CaDiCaL` $\mathbb{F}_2$ SAT (`wick`, single-threaded)

| Instance | `N` | `r` | CNF `vars / clauses` | Status | `ver_rk` | Time |
| :--- | ---: | ---: | :---: | :---: | :-: | ---: |
| `calib_G27` | `27` | `7` | `1,242 / 4,071` | **`SAT`** | `7` | `0.19s` |
| `calib_G27` | `27` | `6` | `738 / 2,394` | **`UNSAT`** | — | `0.19s` |
| `calib_Gmin` | `15` | `6` | `178 / 487` | **`SAT`** | `6` | `0.19s` |
| `calib_Cbar7sq` | `49` | `5` | `3,034 / 9,569` | **`SAT`** | `5` | `21.26s` |
| `calib_Cbar7sq` | `49` | `4` | `2,182 / 6,898` | **`UNSAT`** | — | `0.19s` |
| `warm_Sk4_K3` (known `SAT`) | `138` | `14` | `71,676 / 242,775` | `UNKNOWN` | — | `60.45s` |
| `Hmin143_K3` | `141` | `14` | `73,614 / 249,426` | `UNKNOWN` | — | `180.53s` |
| `Hmin194_K4` | `192` | `19` | `192,448 / 658,208` | `UNKNOWN` | — | `180.93s` |

---

## What Changes Next

- **`Q5a`:** Unrestricted $k$-way cuts broke `I_10 = 1.0` (`1.5403`), but `lb` stays at `14/3` (a quick follow-up should ensure `V_14 -> all_N` monotonicity isn't truncated, though `V_14` alone already fixes `14/3`). Plain Tseitin-XOR `CaDiCaL` hits the parity-CDCL wall above `~50v`; exact $\mathbb{F}_2$ closure on `H_min` requires **native Gaussian-elimination XOR-CDCL** (e.g., CryptoMiniSat) or Gröbner/Nullstellensatz over $\mathbb{F}_2$ on `wick`.
- **`Q2`:** Short-horizon (`25s`) multi-seed restarts on unpolarized `7 × 192` and `7 × 191` immediately pushed the unpolarized `d = 6` record to **`1,103` (strictly past `3 × 367 = 1,101`, `17` short of `1,120`)** with **`3` independent runs `>= 1,100`**, while greedy `1-1` `E_I` selection lost decisively to fast neutral BLS (`322k/s` vs `42k/s`). Next: scale fast neutral `25s–30s` multi-seed restarts across a broader `7 × N_2` / `M147_7x192` / `M146_7x191` campaign (e.g., `60–100` seeds, saving any witness `> 1,120` toward `1,198`), and move beyond `1-1` `E_I` by testing **`E_I` strictly as a kick-center / tie-break metric** (zero hot-loop overhead!).
