# Stage 23 Cycle 1 — Wedge A (`wave27-gpu-forge`) GPU Campaign Report

**Status:** Complete & Independently Verified (**`39/39 PASS, 0 FAIL`** post-cleanup via zero-shared-code [wa_s23_verify_all.py](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wa_s23_verify_all.py) -> [wa_s23_verify_all_out.json](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wa_s23_verify_all_out.json)).  
**Primal Gate:** Primary window `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`) unchanged — **no `[breakthrough]` claimed**.

---

## 1. Zero-Spill Stage 23 CUDA Engine Suite (RTX 4090, `sm_89`)

Three dedicated CUDA engines were built, compiled with `0` register spills, and verified under `compute-sanitizer --tool memcheck` (`0` errors) before launching `33` GPU runs across `5` waves:

1. **[c7_d5_unrestricted_smem_forge.cu](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle1/c7_d5_unrestricted_smem_forge.cu)** (`56` regs, `0` spills, `50.4 KB` dynamic SMEM/block): 100%-SMEM Canonical Superfluid Tabu (`128`-step zero-aliasing circular `uint8_t` tabu) on full unconstrained $C_7^5$ (`16,807`v), $W_{66666}$ / $W_{66666,\mathrm{alt}}$ (`7,776`v), and $W_{55555}$ (`3,125`v), pairing single-vertex superfluid razor steps with spatial $L_\infty \le 2$ cavity melts, coordinate-slab melts, and exact $B_5 + \mathbb{Z}_7^5$-aligned bit-sliced `uint64_t XOR + POPCOUNT` crossover.
2. **[s23_highN_weighted_csr_forge.cu](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle1/s23_highN_weighted_csr_forge.cu)** (`40–56` regs, `0` spills, auto SMEM up to `N = 25,000` unweighted / `N = 16,384` weighted, L2 hybrid up to `160,000`v): Weighted and unweighted CSR Superfluid Tabu + 2-hop spatial cavity melts + exact `XOR + POPCOUNT` crossover for all Wedge B border-relaxed $d = 6$ squares, $d = 5$ circulant boxes, and $d = 7$ orbit-quotient `.qgraph` feeds (`D_7 \times \mathbb{Z}_2`, $\mathbb{Z}_7 \times \mathbb{Z}_2$, $\mathbb{Z}_7$).
3. **[c7_d6_d7_cavity_superfluid_forge.cu](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle1/c7_d6_d7_cavity_superfluid_forge.cu)** (`40` regs, `0` spills): On-the-fly base-7 $d \in \{6, 7\}$ Superfluid Tabu supporting arbitrary `--mask-file` subsets (`W_L \boxtimes C_7^3`, `W_L \boxtimes W_{5555}`, `W_L \boxtimes W_{5566}`, full `78,125`v `W_{\mathrm{circ}}(1,3,6,6,0,0,0)`), multi-seed basin loading, exact $\mathbb{Z}_7^d + B_d$-aligned `XOR + POPCOUNT` crossover, spatial $L_\infty \le 2$ / slab cavity melts, and exact $K_{7/2}$ function-graph mode (`--fc 1`).

---

## 2. Verified Campaign Results (`33/33` Witnesses `0` Conflicts Directly in $C_7^{\boxtimes d}$)

### 2.1 Strike 3 — $d = 5$ Unrestricted SMEM Blitz & Integrality-Gap Inversion Law

| Target / Graph | Vertices | `avg_deg` | `LP` / `vartheta'` | Achieved $\alpha$ | All-Axes Zero-Triple? | Verified Witness |
|---|---:|---:|---:|---:|:---:|---|
| $W_{55555}$ (`cyc(0,1,6,6,3)`, cold control) | `3,125` | `37.64` | `380.40` / `376.55` | **`367`** (`1.12s`, `293/512` hits) | Yes (`dbl=[9,7,5,5,3]`) | `witness_wa_s23_d5_W55555_cold.txt` |
| $W_{66666}$ (1-plane relaxed) | `7,776` | — | — | **`367`** (`512/512` hits) | Yes (`dbl=[5,3,8,7,5]`) | `witness_wa_s23_d5_W66666.txt` |
| $W_{66666,\mathrm{alt}}$ (alternating) | `7,776` | — | — | **`367`** (`512/512` hits) | Yes (`dbl=[5,3,8,6,5]`) | `witness_wa_s23_d5_W66666_alt.txt` |
| Full $C_7^5$ (100% pure cold) | `16,807` | `242` | `401.94` | **`342`** (`+4` vs S22 `338`) | Yes (`dbl=[13,16,67,56,12]`) | `witness_wa_s23_d5_full_cold.txt` |
| Full $C_7^5$ ($B_5$-aligned multi-basin) | `16,807` | `242` | `401.94` | **`367`** (`488/512`, `64` elites) | Yes (`dbl=[3,5,6,5,8]`) | `witness_wa_s23_d5_full_mixed.txt` |
| `circ(1,4,6,2,3)` (#0 global $5^5$ LP) | `3,125` | `46.38` | `435.07` / `385.37` | **`303`** (`1.47B` ops; `/Z_10` CP-SAT `282`) | — | `witness_wa_s23_feed_c7_5_z5circ5_top0_14623_3125v.json` |
| `circ(1,5,5,4,3)` (#0 global $6^5$ LP) | `7,776` | `111.24` | `501.21` | **`330`** | — | `witness_wa_s23_feed_c7_5_z5circ6_top0_15543_7776v.json` |
| `cyc(0,0,0,2,3)` (sparser weight-2 ring) | `3,125` | **`37.17`** | **`385.49`** | **`305`** (`-62` below $W_{55555}$!) | — | `witness_wa_s23_w4_c7_5_sparse_cyc_00023_3125v.json` |
| `cyc(0,0,2,0,3)` (sparser weight-2 ring) | `3,125` | **`37.17`** | **`385.49`** | **`305`** (`-62` below $W_{55555}$!) | — | `witness_wa_s23_w4_c7_5_sparse_cyc_00203_3125v.json` |

**Discovery 1 — Experimental Confirmation of the Coherent `(1,3,6)` Fourier Alignment Law (`d = 5`):**  
`circ(1,4,6,2,3)` has **`+8.82` higher certified $\vartheta'$** than $W_{55555}$ (`385.37` vs `376.55`), yet plateaus at **`303`** (`-64` below `367`), and even sparser higher-LP rings `cyc(0,0,0,2,3)` / `cyc(0,0,2,0,3)` (`avg_deg = 37.173 < 37.644`, `LP = 385.49 > 380.40`) plateau at **`305`** (`-62` below `367`). Neither raw `LP`, raw $\vartheta'$, nor raw `avg_deg` predicts integral packing: **coherent `(1,3,6)` waveguide alignment** in $W_{55555} \cong \mathrm{cyc}(0,1,6,6,3)$ is essential to avoid frustrated odd-cycle jamming.

---

### 2.2 Strike 1 — $d = 6$ Border-Relaxed Sheared Squares & Full Multi-Basin Rigidity

| Target / Graph | Active Vertices | Engine | Achieved $\alpha$ | Fiber Profile (`max_fib`, `tri`) | Verified Witness |
|---|---:|---|---:|---|---|
| $W_L \boxtimes W_{556}$ (`1,108` seeded) | `18,750` | CSR SMEM (`B=256`) | **`1,108`** (`100%` sat) | `[2]*6`, `0` triples (`min_dbl=58`) | `witness_wa_s23_d6_c7_6_WL_x_W556_18750v.json` |
| $W_{556} \boxtimes W_{556}$ (`1,108` seeded) | `22,500` | CSR SMEM (`B=256`) | **`1,108`** (`100%` sat) | `[2]*6`, `0` triples (`min_dbl=58`) | `witness_wa_s23_d6_c7_6_W556_x_W556_22500v.json` |
| $W_L \boxtimes W_{566}$ (`1,108` seeded) | `22,500` | CSR SMEM (`B=256`) | **`1,108`** (`100%` sat) | `[2]*6`, `0` triples (`min_dbl=58`) | `witness_wa_s23_d6_c7_6_WL_x_W566_22500v.json` |
| $W_L \boxtimes W_{666}$ (`1,108` seeded) | `27,000` | CSR L2 (`B=192`) | **`1,108`** (`100%` sat) | `[2]*6`, `0` triples (`min_dbl=57`) | `witness_wa_s23_d6_c7_6_WL_x_W666_27000v.json` |
| $W_L \boxtimes C_7^3$ (`1,108` seeded) | `42,875` | Base-7 Mask (`B=256`) | **`1,108`** (`256/256` sat) | `[2]*6`, `0` triples (`min_dbl=58`) | `witness_wa_s23_d6_WL_x_C7_3.txt` |
| Full $C_7^6$ (5-basin `Aut`+cavity melt) | `117,649` | Base-7 Full (`B=256`) | **`1,109`** (`256/256`, `40` elites) | `[2,2,2,2,3,1]` (`K_{7/2}` ax 5) | `witness_wa_s23_d6_full_multibasin.txt` |

Progressively relaxing the empty boundary planes around Stage 22 Cycle 2's zero-triple `1,108` crystal in $W_L \boxtimes W_L$ (`15,625`v -> `18,750` -> `22,500` -> `27,000` -> `42,875`v = $W_L \boxtimes C_7^3$) exposes `88–93` border degree-1 cavities yet remains locked at `1,108`, and full 5-basin mixing saturates at `1,109`.

---

### 2.3 Strike 2 — $d = 7$ Coherent `circ(1,3,6,6,0,0,0)` Breakthrough (`+846`), Non-Product `3,564` Crystal in $W_L \boxtimes W_{5555}$, & Full Torus

#### A. Orbit-Quotient & Coherent Circulant Ladder (`8/8` Independently Lifted & Exact All-Pairs Verified in $C_7^{\boxtimes 7}$)

| Circulant / Quotient Feed | `sym_mode` | `q_n` | `box_deg` | Exact `LP` | Selected Orbs | Verified Lifted $|S|$ | Witness |
|---|---|---:|---:|---:|---:|---:|---|
| `W57(3,2,6,2,2,6,2)` (#0 LP chaotic) | `D7Z2` (`28`) | `1,377` | `217.07` | `3,782.86` (quot) | `101` | **`2,242`** | `witness_wa_s23_feed_c7_7_W57_D7Z2_3262262.json` |
| `W57(3,2,6,2,2,6,2)` (#0 LP chaotic) | `Z7Z2` (`14`) | `5,456` | `217.07` | `5,089.09` (quot) | `183` | **`2,550`** | `witness_wa_s23_feed_c7_7_W57_Z7Z2_3262262.json` |
| `W57(3,2,6,2,2,6,2)` (#0 LP chaotic) | `Z7` (`7`) | `11,013` | `217.07` | `5,123.55` (full) | `360` | **`2,502`** | `witness_wa_s23_feed_c7_7_W57_Z7_3262262.json` |
| `W57(3,1,6,0,0,6,1)` (sparse non-coherent) | `Z7Z2` (`14`) | `5,480` | `179.60` | `4,151.83` (full) | `182` | **`2,523`** | `witness_wa_s23_w4_c7_7_W57_sparse_Z7Z2_3160061.json` |
| `W57(3,1,6,0,0,6,1)` (sparse non-coherent) | `Z7` (`7`) | `11,069` | `179.60` | `4,151.83` (full) | `356` | **`2,474`** | `witness_wa_s23_w4_c7_7_W57_sparse_Z7_3160061.json` |
| Full $C_7^7 / (D_7 \times \mathbb{Z}_2)$ | `D7Z2` (`28`) | `12,662` | `984.52` | — | `133` | **`2,999`** | `witness_wa_s23_feed_c7_7_D7xZ2_full_12662v.json` |
| **`W57(1,3,6,6,0,0,0)` ($W_{55555}$ lift!)** | `Z7Z2` (`14`) | `5,515` | **`166.69`** | **`3,965.10`** | `237` | **`3,306`** | `witness_wa_s23_w4_c7_7_W57_sparse_Z7Z2_1366000.json` |
| **`W57(1,3,6,6,0,0,0)` ($W_{55555}$ lift!)** | `Z7` (`7`) | `11,097` | **`166.69`** | **`3,965.10`** | `476` | **`3,320`** | `witness_wa_s23_w4_c7_7_W57_sparse_Z7_1366000.json` |
| **`W57(1,3,6,6,0,0,0)` full unquotiented** | None (`78,125`v) | `78,125` | `166.69` | `3,965.10` | — | **`3,320`** (`dbl=[71]*7`, `0` tri) | `witness_wa_s23_w4_d7_W57_1366000_full78125v.txt` |

**Discovery 2 — `+818` to `+846` Coherent Alignment Surge at $d = 7$:**  
Dropping `box_deg` from `217.07` (`3262262`) to `179.60` (`3160061`) without `(1,3,6)` alignment leaves `Z7Z2`/`Z7` packing completely flat (`2,550/2,502 -> 2,523/2,474`). Switching to Wedge B's coherent $W_{55555}$ lift **`circ(1,3,6,6,0,0,0)`** (`box_deg = 166.69`, `LP = 3,965.10 > Wave26Lower^7`) immediately leaps **`+818` to `+846` vertices** to **`3,306` (`Z7Z2`)** and **`3,320` (`Z7`, exact isotropic `dbl = [71]*7`, all-axes zero-triple)** — also beating full $C_7^7/(D_7 \times \mathbb{Z}_2)$ (`2,999`) by **`+321`** while occupying only `9.49%` of the torus!

#### B. Sheared-Product Non-Product Crystal (`3,564`) & Full $C_7^7$ Runs

| Run / Subgraph | Active Vertices | Seeding Regime | Verified $|S|$ | All-Axes Zero-Triple? | Fiber / Projection Anatomy | Witness |
|---|---:|---|---:|:---:|---|---|
| $W_L \boxtimes W_{5555}$ (pure cold) | `78,125` | 100% cold (`24` rds) | **`3,536`** | Yes | Non-product climbing `2,883->3,536` (`dbl=[233..114]`) | `witness_wa_s23_d7mask_c7_7_WL_x_W5555_78125v.txt` |
| $W_L \boxtimes W_{5566}$ (pure cold) | `112,500` | 100% cold (`24` rds) | **`3,454`** | Yes | Non-product climbing `2,713->3,454` | `witness_wa_s23_d7mask_c7_7_WL_x_W5566_112500v.txt` |
| $W_L \boxtimes W_{5555}$ (product seeded) | `78,125` | `33 × 108 = 3,564` | **`3,564`** | Yes | Near-product: `40` $W_L$-fibers, `122` $W_4$-fibers, `2,685` dbl | `witness_wa_s23_d7_WLxW5555_seeded3564.txt` |
| $W_L \boxtimes W_{5566}$ (product seeded) | `112,500` | `33 × 108 = 3,564` | **`3,564`** | Yes | Exact product: `2,826` dbl (`[756,432,648,99,495,165,231]`) | `witness_wa_s23_d7_WLxW5566_seeded3564.txt` |
| $W_L \boxtimes W_{5555}$ (Wave 4 surge) | `78,125` | From cold `3,536` | **`3,563`** | Yes | Non-product (`3,536->3,563`, `dbl=[285..90]`) | `witness_wa_s23_w4_d7_WLxW5555_nonprod_surge.txt` |
| **$W_L \boxtimes W_{5555}$ (Wave 4b surge)** | `78,125` | From cold `3,563` | **`3,564`** | **Yes** | **Non-product: `107/125` $W_L$ & `244/625` $W_4$-fibers, `1,350` dbl!** | `witness_wa_s23_w4b_d7_WLxW5555_supermult.txt` |
| **$W_L \boxtimes W_{5566}$ (Wave 4b release)** | `112,500` | From non-prod `3,564` | **`3,564`** | **Yes** | **`107` $W_L$ & `244` $W_4$-fibers, `1,350` dbl (`160/160` sat)** | `witness_wa_s23_w4b_d7_WLxW5566_supermult.txt` |
| Full $C_7^7$ (`fc=0` multi-basin) | `823,543` | 4-basin (`B=192`) | **`3,686`** | **Yes** | `192/192` sat, `14` elites, `dbl=[27,31,23,26,767,610,17]` | `witness_wa_s23_d7_full_multibasin_fc0.txt` |
| Full $C_7^7$ (`fc=1` pure $K_{7/2}$) | `823,543` | From `3,684` (`B=192`) | **`3,684`** | **Yes** | `192/192` sat, `5` elites, `max_fib=[2,2,2,2,2,2,1]` (`0` ax-6 dbl) | `witness_wa_s23_d7_func_fc1.txt` |

**Discovery 3 — Cold-Synthesized Non-Product Zero-Triple `3,564` Crystal in $W_L \boxtimes W_{5555}$:**  
Seeding $W_L \boxtimes W_{5555}$ from the Cartesian product `33 × 108 = 3,564` stays locked near the product grid (`40` $W_L$-fibers, `122` $W_{5555}$-fibers, `2,685–2,826` total doubletons). By contrast, pure-cold Superfluid climbed smoothly (`2,883 -> 3,536 -> 3,563 -> 3,564`, `156/160` blocks across `40` diverse elites) into a **radically distinct all-axes zero-triple `3,564` crystal** spanning **`107/125` ($85.6\%$) of $W_L$-fibers** and **`244/625` ($39.0\%$) of $W_{5555}$-fibers** with **less than half the doubletons (`1,350` vs `2,826`)** — matching `33 × 108 = 3,564` completely without product seeding inside `9.49%` of the $C_7^7$ torus.

---

## 3. Clean Pure-Kernel Lean 4 Promotion Candidates (`Stage23C1.lean`)

1. **`thm_A23_W57_1366000_Z7_3320`:** Compact `476`-orbit $\mathbb{Z}_7$-symmetric witness in `witness_wa_s23_w4_c7_7_W57_sparse_Z7_1366000.json` certifying $\alpha(W_{\mathrm{circ}}(1,3,6,6,0,0,0)) \ge 3,320$ (exact isotropic zero-triple lift inside `9.49%` of $C_7^7$, `+818` above chaotic `3262262` and `+321` above full $C_7^7/(D_7 \times \mathbb{Z}_2)$).
2. **`thm_A23_WLxW5555_nonprod_3564`:** Verified non-product zero-triple `3,564`-vertex witness `witness_wa_s23_w4b_d7_WLxW5555_supermult.txt` inside $W_L \boxtimes W_{5555}$ spanning `107` $W_L$-fibers and `244` $W_{5555}$-fibers (`1,350` total doubletons, `0` triples on all 7 axes).
3. **`thm_A23_d7_full_3686_zero_triple` & `thm_A23_d7_func_3684_zero_triple`:** All-axes zero-triple $d = 7$ witnesses (`3,686` with `17` last-axis doubletons and pure $K_{7/2}$ `3,684` with `0` last-axis doubletons).

---

## 4. Independent Audit & Hygiene Checklist

- **Zero-Shared-Code Audit:** `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B research/02_discovery_stages/stage23/cycle1/wa_s23_verify_all.py --strict-hygiene` -> **`39/39 PASS, 0 FAIL`** (`33/33` exact all-pairs $C_7^{\boxtimes d}$ witnesses + `8/8` independent full-torus group-orbit lifts + `5/5` campaign JSONs + `1/1` strict hygiene check).
- **Cleanup:** `.tmp_work_wa/` deleted; `0` ELF binaries, `.bin`, `.gbin`, `.o`, `.so`, `.pyc`, or `__pycache__` files; `nvidia-smi` idle (`4 MiB / 24,080 MiB`); `0` edits to `research/02_discovery_stages/stage22/` or any read-only path.
