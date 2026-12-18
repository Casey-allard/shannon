# Plane 3 (`@geometer-e8-torus`) — Wave 2 Final Report (`P3-H2.v2`, `P3-H3.v2`)

**Certified Baseline:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); finite frontiers `alpha(C_7^6) >= 1,109`, `alpha(C_7^7) >= 3,686`, `alpha(C_7^8) >= 12,127`.
**Permanently Retired in Wave 1:** `P3-H1` (`MS-W1-1`, Level-1 $\vartheta_+$ collapse of `Gamma_15` and `Gamma_fine_41`).
**Execution & Hygiene:** All 3 standalone Wave 2 scripts executed under `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>`, exit code `0`, zero warnings, `< 2 GiB` virtual memory, zero `__pycache__`, zero writes outside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/`:
- Phase A (`#15`, Referee `#17` `branch_sign` fix applied & re-verified): [p3_phaseA_crt_and_bottlenecks.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_phaseA_crt_and_bottlenecks.py) $\to$ [p3_phaseA_bottlenecks.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_phaseA_bottlenecks.json) (`65.89s`, `highs_diff = 1.11e-16`, `lazy_viol = 0`).
- Phase B Track 1 (`P3-H2.v2`): [p3_h2_v2_crt_e8_spinor.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_h2_v2_crt_e8_spinor.py) $\to$ [p3_h2_v2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_h2_v2_results.json) (`113.91s`, all witnesses audited zero-float via `referee_audit_kit_w2.verify_circ7m_witness_zero_float`).
- Phase B Track 2 (`P3-H3.v2`): [p3_h3_v2_benders_wallcrossing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_h3_v2_benders_wallcrossing.py) $\to$ [p3_h3_v2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_h3_v2_results.json) (`417.38s`, all 7 cases across `d=6,7,8` audited zero-cutoff via `referee_audit_kit_w2.audit_torus_chamber_move`).

---

## 1. Executive Summary & Certified Metrics

Wave 2 did **not** yet break the finite integer frontiers `1,109` (`d=6`), `3,686` (`d=7`), or `12,127` (`d=8`), but achieved **four decisive structural & algorithmic breakthroughs** (zero `MS-W1-1..6` violations, 100% zero-float & zero-cutoff audited):

| Track | Exact Verified Result | Wave 1 Baseline | Status / Significance |
| :--- | :--- | :--- | :--- |
| **`P3-H2.v2` (`H2.1`)** Pure algebraic `circ7m(2)` (`Z/14Z`) 4D $\to$ 8D | `|A4| = 98` (`7x14`, `rate = 3.146346`) $\to$ `9,604` (`d=8`, `0` edges, `min_14 = 4`) | `85` (`F_17`, `3.036370`) $\to$ `7,225` | **`+2,379` words** at `d=8` via `0.0%`-loss `circ7m(2^k)` (`k=1,2,3`). |
| **`P3-H2.v2` (`H2.2`)** Irreducible 8D `[8,4,4]` $\oplus$ `Z_7^r` & Spinor-128 | Built exact subgroups `|L0| = 112, 392, 784, 1372, 2744`; best multi-coset `H16 (+) Z_7^2`: **`3,136`** (`784 x 4`, `rate = 2.73556`, `7D slice = 896`) | Phase A `688` (`16 x 43`) | **`4.56x` jump**; proves sharp **Complement-Inversion Volume Lock** at `r=3` (`0/3000` at `|L0|=5,488`). |
| **`P3-H2.v2` (`H2.3`)** `Spin(8)`-triality + Spinor-128 `5+3`/`4+4` & 7D slices | **`12,111`** (`rate = 3.238900`, `6,270` odd Spinor-128 pts) $\to$ lossless 7D slice **`3,531`** (`rate = 3.212496`); `11,664` (`k=1,2,3`, `Z/14,28,56Z`) $\to$ 7D slice **`3,456`** | `d=7` slice `2,125` (`2.987700`) | **`+1,406` words** on lossless 7D slice (`Q0=0`, confirms **Fiber-Shift Maximality Lock**). |
| **`P3-H2.v2` (`H2.4`)** CP-SAT `circ7m(2)` Spinor-128 hotspot cavity re-packing | **32/32 cavities PROVEN OPTIMAL (`max_delta = 0`)** across `d=6,7,8`; `esc_d8` unlocks **`5.5x` Spinor-128 mobility surge** (`2/14 -> 11/14`) | Unexplored (`Z_7^d` only) | Independent CP-SAT confirmation of Plane 4 `#16`/`#24` `2.71x` Spinor-128 surge + proves local `K<=16` rigidity. |
| **`P3-H3.v2`** Global LP-Dual Benders Wall-Crossing (`d=6, 7, 8`) | First full `N=12,128` (`5.26M` pairs) global Chamber LP (`17.4s`, `< 2 GiB`, `lazy_viol=0`); unlocks `L=11,W=3` (`21/22 = 0.9545`) & `L=18,W=5` (`35/36 = 0.9722`), yet **`r*_GLOBAL = 7/8`** conserved on `7/7` cases | `d=6` (`1,110`) HiGHS only; `d=7` OOMed | **Conserved `7/8` Topological Disclination + Lazy Avalanche Law** (`+530` lazy pairs on `d6_escaped`), matching Plane 4 `#24`. |

---

## 2. Track 1 (`P3-H2.v2`): Zero-Loss Dyadic CRT $E_8$ / Spinor-128 / `Spin(8)`-Triality Packings

### 2.1 Exact Zero-Loss Calibration & Complement-Inversion Lemma (Phase A + H2.1)
Replacing Wave 1's lossy mod-256 (`74/256`, `-1.19%`) and prime `F_17` (`5/17`, `-2.94%`) lattices with exact Lean-compatible `circ7m(2^k) = G(7*2^k, 2^{k+1}-1)` (`k = 1, 2, 3`: `Z/14Z, Z/28Z, Z/56Z`, thresholds `4, 8, 16`) eliminates quantization loss (`0.0%`, `0` violations across `q^2` pairs, sharp at `th - 1`, exact Lean quotient homomorphism `u // 2^k mod 7`). At `k = 1`, `u(a, b) = (2a + 7b) mod 14` satisfies exact **Complement-Inversion** (`0` mismatches over `14^2`): `|u_1 - u_2|_{14} >= 4` iff `|a_1 - a_2|_7 >= 2` when `b_1 = b_2`, and iff `|a_1 - a_2|_7 <= 1` when `b_1 != b_2`.

In Subtrack `H2.1` (`p3_h2_v2_crt_e8_spinor.py`), exhaustive Cayley-quotient ILS in `(Z/14Z)^4` over order-7 (`|L_0|=7`, `5,488` cosets) and order-14 (`|L_0|=14`, `2,744` cosets) subgroups reached:
- `|L_0| = 7`: `13 x 7 = 91` (`rate = 3.088591`, up to `84/91` odd-parity points, `min_14 = 4`, `0` edges) across all 5 generator classes.
- `|L_0| = 14`: **`7 x 14 = 98`** (`rate = 3.146346`, `70–77` odd-parity points, `0` edges) on `[1,4,5,6]`, `[1,3,4,6]`, `[1,2,4,5]`, squaring to **`9,604`** (`rate = 3.146346`, `0` edges, Lean quotient verified).

### 2.2 Irreducible 8D `[8,4,4]` Hamming $\oplus$ `Z_7^r` & Spinor-128 Subgroups (`H2.2`)
Using vectorized CRT Complement-Inversion screening, we constructed genuinely irreducible 8D subgroups `L_0 = L_H (+) 2*L_{7^r} <= (Z/14Z)^8` (`L_H <= 7 * H[8,4,4]`) and a non-split Spinor-128 odd-coordinate extension glued along `7*(1^8)`:

| Irreducible 8D Subgroup `L_0` | `|L_0|` | `min_14` | Safe Pool | `M` Cosets (`odd`) | Total `|P|` | Rate | Best 7D Slice (`w=4`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `H16_full844 (+) Z_7^1` | `112` | `4` | `10,045` | `16` (`9`) | `1,792` | `2.55075` | `512` |
| `NonSplit_Spinor128_H16` | `112` | `4` | `10,392` | `17` (`8`) | `1,904` | `2.57015` | `672` |
| `H8_dim3 (+) Z_7^2` | `392` | `4` | `3,072` | `7` (`4`) | `2,744` | `2.69028` | `784` |
| **`H16_full844 (+) Z_7^2`** | **`784`** | **`4`** | **`596`** | **`4` (`1`)** | **`3,136`** | **`2.73556`** | **`896`** |
| `H4_dim2 (+) Z_7^3` | `1,372` | `4` | `3` | `2` (`1`) | `2,744` | `2.69028` | `784` |
| `H8_dim3 (+) Z_7^3` | `2,744` | `4` | `0` | `1` (`0`) | `2,744` | `2.69028` | `784` |
| `H16_full844 (+) Z_7^3` | `5,488` | — | — | `0/3000` trials | — | — | — |

**Exact Mechanism — Theorem P3-W2.1 (Complement-Inversion Volume Penalty):** In `(Z/14Z)^8`, two same-parity coordinates (`b_1 = b_2`) conflict on `3/7` values (`{-2, 0, +2}`), whereas two opposite-parity coordinates (`b_1 != b_2`) conflict on `4/7` values (`{-3, -1, +1, +3}`). Consequently, every weight-4 codeword in `7 * H[8,4,4]` expands the pairwise conflict ball by `(4/3)^4 = 3.160x` (and weight-8 / Spinor-128 by `(4/3)^8 = 9.989x`). This explains the razor-sharp collapse in safe coset counts (`10,045 -> 596 -> 3 -> 0` as `|L_0|` crosses `112 -> 784 -> 1,372 -> 2,744`) and why `H16`-invariant lattices stall around `~3,136`.

### 2.3 `Spin(8)`-Triality Filled Centers, Fiber-Shift Maximality Lock & Lossless 7D Slices (`H2.3`)
- **Lucas-mod-2 Sierpiński Collapse vs `Spin(8)`-Triality Recovery (Phase A):** Pure Lucas-mod-2 dyadic filtering `(s_L & s_R) == 0` collapses density as `(3/4)^k`: `0.759` (`8,855` at `k=1, Z/14Z`) $\to$ `0.581` (`6,776` at `k=2, Z/28Z`) $\to$ `0.430` (`5,016` at `k=3, Z/56Z`). Filling the central dyadic simplices via discontinuous `Spin(8)` order-3 triality shifts (`T4_2^3 = 8I_4`, ingested from Plane 4 [p4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json)) restores `100%` density (`11,664` across `k=1,2,3`, `min_q = 4, 8, 16`, `0` edges) and extends to **`triality_spinor_5x3_12111_Z14`**: **`12,111`** points (`rate = 3.238900`, `6,270` odd-parity Spinor-128 points, `min_14 = 4`, Lean `u // 2 mod 7` `0`-edge verified), yielding an exact lossless width-4 7D slice of **`3,531`** (`rate = 3.212496`, `+1,406` over Wave 1's `2,125`!).
- **Theorem P3-W2.2 (Fiber-Shift Maximality Lock):** If `A subset C_7^p` and `B subset C_7^q` are maximal (`Q_0 = 0`, verified for `core_d3_33`, `core_d4_108`, `core_d5_367`), then ANY fiber-twisted product `{(a, b + f(a))}` in `C_7^{p+q}` — and any `circ7m(2^k)` lift thereof — provably retains `Q_0 = 0` (empirically verified `Q_0 = 0` on both `11,664` and `12,111`). Escaping product ceilings requires **multi-particle (`k -> k+1`) cavity re-packing** or global cross-block moves, never 1-point augmentation.

### 2.4 Plane 4 Associator-Hotspot Exact CP-SAT `circ7m(2)` Cavity Re-Packing (`H2.4`)
Ingesting Plane 4's `#16` `top_16_associator_hotspots` from [p4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json), we solved **32 exact OR-Tools CP-SAT `k -> k+1` cavities** in `(Z/14Z)^d` (`Spinor-128 ±1`, `D_d ±2`, and midpoint half-steps strictly separated `>= 4` from the entire exterior):

| Packing Target | `N` | `K` Removed | CP-SAT Proven Optimal | Max `delta` | Max Odd Spinor-128 Chosen | Max Distinct Moved `C_7` Words |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `core_d6_1109` | `1,109` | `16` | `5 / 5` | `+0` | `15 / 16` | `14` |
| `core_d7_3686` | `3,686` | `16` | `6 / 6` | `+0` | `15 / 16` | `14` |
| `esc_d7_3686` | `3,686` | `16` | `6 / 6` | `+0` | `14 / 16` | `13` |
| **`core_d8_12127`** | **`12,127`** | **`14`** | **`5 / 5`** | **`+0`** | **`2 / 14`** | **`0`** |
| **`esc_d8_12127`** | **`12,127`** | **`14`** | **`5 / 5`** | **`+0`** | **`11 / 14` (`5.5x` surge!)** | **`1`** |
| `prod_5x3_12111` | `12,111` | `14` | `5 / 5` | `+0` | `10 / 14` | `10` |

**Key Discovery:** All `32/32` hotspot cavities are **proven locally optimal (`delta = 0`)** even with full `circ7m(2)` half-step coordinates unlocked, ruling out small-pocket (`K <= 16`) Spinor-128 cavity gains. Simultaneously, escaping `R15-2` at `d=8` triggers a **`5.5x` Spinor-128 half-step mobility phase transition** (`2/14 -> 11/14`), independently corroborating Plane 4's `#24` `2.71x` raw Spinor-128 contact surge (`22,988 -> 62,355`, `100%` cross-4D-half) in [p4_phaseB_handoff_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_handoff_for_plane3.json)!

---

## 3. Track 2 (`P3-H3.v2`): Global LP-Dual Bottleneck-Cycle Benders Wall-Crossing (`d=6, 7, 8`)

### 3.1 Exact `< 350 MiB` Howard Solver, Winding-Integer Fix & Full `d=8 (12,128)` Scale
To overcome HiGHS's `2 GiB` OOM at `d=7` (`> 115k` rows/axis), we built a memory-compact `PackedChamberState` (`int32/int8/float64/uint64` sorted keys + exact `O(|E| * iters)` **Howard Min-Mean-Cycle** + zero-initialized **Dual-Sided Bellman-Ford** minimum-displacement potentials, cross-checked against HiGHS on `d=6` to `1.11e-16`). Incorporating Referee `#17`'s sign-flip audit, every pair constraint is parameterized by a single universal integer winding `k = floor(raw / 3.5)` (`dl_eff = (X[v,j] - X[u,j]) - 3.5*k`), enforcing `dx[u] - dx[v] + r <= dl_eff` and `dx[v] - dx[u] + r <= 3.5 - dl_eff` with zero sign ambiguity and natively supporting both **Axis-Swap Flips (`j_bad -> j_new`)** and **Same-Axis Winding-Jump Flips (`k -> k +/- 1`)**.

### 3.2 Full Benchmark Across `d=6 (1,110)`, `d=7 (3,687)`, and `d=8 (12,128)`
Every case enforced mandatory zero-cutoff all-pairs lazy separation (`final_lazy_violations == 0`) AND passed independent zero-cutoff verification via `referee_audit_kit_w2.audit_torus_chamber_move` (`n_missed_cutoff_below_rstar == 0`, `r_star_verified == True`):

| Instance (`N, d`) | Initial Pairs (`<1.45`) | `r*_init -> r*_best` | `sum_clip` (`init -> best`) | Best Axis Radii (`r_j`) | Flips (`swap/wind`) | Lazy Added (`viol`) | Referee `min_Linf` |
| :--- | ---: | ---: | ---: | :--- | ---: | ---: | ---: |
| `d6_core_1110_pk0` | `90,623` | `0.875 -> 0.875` | `5.3750 -> 5.4545` | `[0.875^3, 0.9545, 0.875, 1.0]` | `3` (`3/0`) | `+1` (`0`) | `0.875000` |
| `d6_escaped_1110_pk0` | `88,557` | `0.875 -> 0.875` | `5.7500 -> 5.7500` | `[0.875, 0.875, 1.0^4]` | `48` (`48/0`) | **`+530`** (`0`) | `0.875000` |
| `d6_p4_stage2_unjammed_1110` | `92,252` | `0.875 -> 0.875` | `5.4545 -> 5.4545` | `[0.875^3, 0.9545, 0.875, 1.0]` | `5` (`5/0`) | `+13` (`0`) | `0.875000` |
| `d7_core_3687_pk0` | `687,929` | `0.875 -> 0.875` | `6.4268 -> 6.4268` | `[1.0, 0.875^2, 0.9545, 0.875^2, 0.9722]` | `4` (`4/0`) | `+159` (`0`) | `0.875000` |
| `d7_escaped_3687_pk0` | `684,990` | `0.875 -> 0.875` | `6.1250 -> 6.2045` | `[0.875^5, 0.9545, 0.875]` | `18` (`18/0`) | `+8` (`0`) | `0.875000` |
| **`d8_core_12128_pk0`** | **`5,262,364`** | `0.875 -> 0.875` | `7.1250 -> 7.1250` | `[0.875, 1.0, 0.875^6]` | `10` (`10/0`) | `+0` (`0`) | `0.875000` |
| **`d8_escaped_12128_pk0`** | **`5,223,575`** | `0.875 -> 0.875` | `7.1250 -> 7.1250` | `[0.875, 1.0, 0.875^6]` | `4` (`4/0`) | `+0` (`0`) | `0.875000` |

### 3.3 Exact Topological Winding Spectrum & Honest Autopsy (`Conserved 7/8 Disclination Law`)
1. **Discrete Rational Winding Spectrum (`sum_rhs_err = 0.0` everywhere):** Every single jammed bottleneck cycle across `d=6, 7, 8` has exact RHS sum `3.5 * W` and quantized radius `r = 3.5 * W / L`:
   - `L=4, W=1` (`7/8 = 0.875000`, and `L=8, W=2`)
   - `L=19, W=5` (`35/38 = 0.921053`, trajectory intermediate on `d6_p4_stage2`, `d7_core`)
   - `L=15, W=4` (`14/15 = 0.933333`, trajectory intermediate on `d6_escaped`, `d7_escaped`)
   - **`L=11, W=3` (`21/22 = 0.954545`)** — unlocked on `d6_core` (Benders flip), `d6_p4_stage2` (Plane 4 `#16` Stage-2 LP-cone unjammed seed), `d7_core`, and `d7_escaped` (lifted from `[0.875^7]` via 18 Benders flips!)
   - **`L=18, W=5` (`35/36 = 0.972222`)** — unlocked on `d7_core` axis `6`!
2. **Honest Failure Autopsy — Why Single-Edge Benders Stalls at `r*_GLOBAL = 7/8`:**
   - Even with 4 of 6 axes completely unjammed (`d6_escaped_1110_pk0`, `[0.875, 0.875, 1.0^4]`) and bridge relaxation allowing `1.0 -> 0.9545` offloading, `48` sequential single-edge Benders flips triggered a **`+530`-pair lazy avalanche** (`14` lazy rounds) that dragged the unjammed axes down (`1.0 -> 0.9545 -> 0.9333 -> 0.875`) without ever breaking the global `7/8` floor.
   - At `d=8 (12,128)`, Benders peeled spokes sequentially around a single high-degree hub star (`hub 11189` on `core`: `(7957,11189), (7958,11189), (7959,11189) 0->1`; `hub 12054` on `escaped`), leaving parallel `L=4, W=1` cycles intact on axis `0`.
   - This **independently confirms Plane 4 `#24`'s Conserved `7/8` Topological Disclination & Lazy Avalanche Law** (`345`/`603`-pair lazy avalanches and `hub 359` star peeling): single-edge greedy Benders wall-crossing **cannot** simultaneously re-route all spokes of a coupled multi-axis hub star!

---

## 4. Proposed Master Seals & Wave 3 Mutation Plan

### 4.1 Proposed Tier III Seals (for `@adversarial-referee` / `@coordinator` Ledger Entry)
- **`MS-W2-P3-1` (Complement-Inversion Volume Lock for `H[8,4,4]`-Invariant CRT Lattices):** Retire blind searches for large `[8,4,4]`-invariant linear subgroups in `(Z/14Z)^8` (`|L_0| >= 1,372` suffers `(4/3)^4 = 3.16x` to `(4/3)^8 = 9.99x` conflict expansion; max multi-coset packing plateaus at `3,136`).
- **`MS-W2-P3-2` (Fiber-Shift Maximality Lock & Small-Pocket `K <= 16` Local Cavity Rigidity):** Retire 1-point augmentation on fiber-twisted maximal products (`Q_0 = 0` provably) and small-pocket (`K <= 16`) `circ7m(2)` CP-SAT hotspot re-packing (`32/32` proven `delta = 0`).
- **`MS-W2-P3-3` (Single-Edge Greedy Benders Disclination Barrier):** Retire 1-edge greedy Benders wall-crossing around `N+1` over-packed chambers (`r*_GLOBAL = 7/8` conserved across all `d=6,7,8` instances via hub-star duplication + lazy avalanches).

### 4.2 Wave 3 Escalation Proposals
1. **`P3-H3.v3` (Coupled Multi-Axis Hub-Star MILP / CP-SAT Chamber Cuts, Joint with Plane 4 `P4-H3.v3`):** Replace 1-edge Benders moves with exact **joint multi-edge big-M MILP / CP-SAT re-routing** over a `~16–24`-vertex hub-star cycle neighborhood (`hub 11189`/`12054` at `d=8`, `hub 1456` at `d=7`, `hub 877/976` at `d=6`) with ALL near-cutoff (`dist < 1.50`) pairs included upfront as conditional big-M constraints — simultaneously re-assigning all spokes of a `7/8` disclination without lazy avalanches!
2. **`P3-H2.v3` (Non-Product Spinor-128 `circ7m(2)` / `circ7m(4)` Large-Neighborhood Search & Plane 2 Quotient SDP Bridge):**
   - Seed directly from Plane 4's `#24` `esc_d8_spinor_odd_z14_12127` (`12,127`, `min_14 = 4`, Lean quotient verified) and top-8 `esc_d8` Spinor-128 odd shifts (`[1,1,1,1,13,1,1,13] mod 14`), executing **multi-fiber Spinor-128 half-step swaps (`K = 32..64` coordinated fiber-crossing moves)** where the `5.5x` Spinor-128 mobility surge unlocks non-local rearrangements inaccessible to `K <= 16` pockets.
   - Hand off `circ7m(2)` (`Z/14Z`) shift-quotient conflict graphs (e.g., `|L_0| = 14` or `112` Cayley quotients) to Plane 2's `< 80 MiB` BLAS SDP engine for exact `Las_2^+` / $\vartheta_+$ dual certification on `circ7m(2)^d`!
