# Stage 22 Cycle 2 — Wedge A Report (`wave27-gpu-forge`)

**Owner:** `wave27-gpu-forge` (Wedge A, Sole RTX 4090 GPU Owner)  
**Date:** 2026-12-07  
**Primary Target Window (Unchanged):** $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ (`Wave26Lower`, `LovaszC7`).  
**Two-Tier Gate Compliance:** 100% primal-only across all `41` GPU strikes (`4` calibration/Wave-1 runs + `37` orchestrated Wave 2–5 campaigns) and `0`-conflict verified witnesses. No `[breakthrough]` claimed (finite-power primal world records `alpha(C_7^{1..20})` held; four new primal structural/function-graph/sheared-square records and one structural no-go law certified below).

---

## 1. Executive Summary & Headline Verified Results

| Strike | Target / Engine | Headline Independently Verified Result (`0` Conflicts) | Status |
| :--- | :--- | :--- | :--- |
| **A1 — Sheared-Box $C_5$-Synergy Collapse Law** | `general_csr_superfluid_forge.cu` (`100%` SMEM, `0` spills) on Wedge B's `#489` feeds | Discovered empirically that full-rank sheared boxes lose 100% of $C_5$'s odd-cycle $\sqrt{5}/2$ multiplicative gain: **`C_5 ⊠ W_5566` (`4,500`v, `614M` ops) locked `512/512` blocks at exact `216 = 2 * 108`** (`Q=9,405`), and **`C_5 ⊠ W_55555` (`15,625`v, `461M` ops) locked at exact `734 = 2 * 367`** (`Q=108,325`). Directly catalyzed Wedge B's combinatorial proof (`#498`: $\alpha(C_5 \boxtimes G) \le 2\bar\chi(G)$ with exact clique covers!). | **DISCOVERED & VERIFIED** |
| **A1 — Full-Torus `QRHO5`, `C_5 ⊠ C_7^{3,4,5}`, & `Paley(13) ⊠ C_7^{3,4}`** | `c5_superfluid_forge.cu` (`0` spills, 128-step zero-aliasing tabu + exact `Aut(QRHO5)` / $\mathbb{Z}_H \times \mathbb{Z}_7^d$ translation-aligned `XOR+POPCOUNT` crossover) | Passed cold `C_5 ⊠ C_7^3 -> 74` (`Q=1,097`, `+1` over Stage 20's `1,096`) in `10.81s` & cold `Q=1,104`! **`QRHO5` (`16,450` valid orbits, `100%` SMEM)** reached **`m = 148`** (`5m = 740`, $Q_{10} = 109,520$, `root = 3.1912`, `256/256` saturation at `148` across `1.43B` total SMEM ops). `C_5 ⊠ C_7^4` (`12,005`v SMEM) cold-recovered `236` (`Q=11,140`) & cold `Q=11,664`, confirming `baseR5 = 39,684` / `s15 = 5,359,696,580` rigid. Full `C_5 ⊠ C_7^5` (`84,035`v L2) climbed cold to `726`, held `759` (`Q=115,434`) & `baseR5` (`Q=134,753`). `Paley(13) ⊠ C_7^{3,4}` hit `109` (`Q=922`) & `338` (`Q=8,820`). | **EXHAUSTED (`< 821/165`)** |
| **A2 — $d = 6$ Supermultiplicative Sheared Square `W_L ⊠ W_L` & Waveguides** | `weighted_csr_superfluid_forge.cu` (`0` spills) + `general_csr_superfluid_forge.cu` + `c7_d7_d6_superfluid_forge.cu` | **THREE new certified $d = 6$ structural records (`0` conflicts):** (1) **All-6-axes zero-triple `1,108`-IS inside `W_L ⊠ W_L` (`15,625`v = `13.3%` of $C_7^6$!)** (`witness_wa_c2_d6_WLxWL_1108.txt`, `max_fiber=[2,2,2,2,2,2]`, `triples=[0,0,0,0,0,0]`, **`+19`** above `33^2 = 1,089`, **`+2`** above Cycle 1's `1,106` zero-triple record, only `1` shy of `1,109`!), bootstrapped via pure cold **`1,107` `Z_3`-diagonal crystal** (`366*3 + 9*1`) in `WLxWL_Z3diag_5193v` (`16.6s` cold!); (2) **All-6-axes zero-triple `1,108` in full $C_7^6$** (`witness_wa_c2_d6_full_from_WLxWL1107.txt`); (3) **Non-product pure $K_{7/2}$ function-graph `1,100`** (`+2` over Cycle 1's `1,098`) inside Wedge B's `51.0%`-vol 2-plane cut (`witness_wa_c2_d6_twoplane_1098_fc1.txt`, `max_fiber=[2,2,2,2,2,1]`, `triples=[0,0,0,0,0,0]`). Also hit `1,102` inside `bilayer33` & `twoplane_1107`, `1,095` in `WLxWL_Z3xZ3`, and `1,024–1,056` across the 4 asymmetric `5^6`/`5^5*6` boxes. | **3 NEW $d=6$ STRUCTURAL RECORDS (`< 1,110`)** |
| **A2 — $d = 7$ Pure $K_{7/2}$ Function-Graph & Waveguide Surge** | `c7_d7_d6_superfluid_forge.cu` (`0` spills, `42` regs, on-the-fly $3^6 \times 3$ base-7 neighbor updates, `160 MiB` VRAM) | **NEW $d = 7$ pure $K_{7/2}$ function-graph record: `3,684`** (`witness_wa_c2_d7_func.txt`, `max_fiber=[2,2,2,2,2,2,1]`, `triples=[0,0,0,0,0,0,0]`, **`+38`** above Wedge B's `3,646` seed and **`+14`** above the `367 * 10 = 3,670` product, only **`2` shy of world record `3,686`**!). Unconstrained release (`W3.2`) climbed **`3,684 -> 3,686`** (`witness_wa_c2_d7_release_from_func.txt`) with only **`17` doubletons on `ax=6`** (vs original `3,686`'s `40`, `2.35×` cleaner!). Inside Wedge B's `5/7` waveguide `W_{(0,0,0,0,0,1,3)}(5)` (`71.4%` vol), climbed `3,662 -> 3,673` (`witness_wa_c2_d7_wg7_0000013.txt`). | **NEW $d=7$ FUNC-GRAPH RECORD (`3,684`, `< 3,687`)** |

---

## 2. Engine Architecture & Algorithmic Upgrades

Three new zero-spill, `compute-sanitizer --tool memcheck` clean (`0 errors`) CUDA engines were engineered for Stage 22 Cycle 2 under `/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/` (all `< 170 MiB` VRAM, 100% lock-free sync-safe, independent host 0-conflict verification before every witness write):

1. **`c5_superfluid_forge.cu`** (`0` spills, `48` regs on `QRHO5`):
   - On-the-fly base-7 neighborhoods (`0` CSR memory!) covering `QRHO5` (`16,807`v, `16,450` valid, `50.4 KB` dynamic SMEM), `C_5 ⊠ C_7^{3,4}` (`1,715`v / `12,005`v dynamic SMEM), `C_5 ⊠ C_7^5` (`84,035`v L2-resident), and `Paley(13) ⊠ C_7^{3,4}` (`4,459`v SMEM / `31,213`v L2).
   - **Zero-Aliasing 128-Step Circular `uint8_t` Tabu Hygiene:** Parks non-active tabu entries at `(cur_t + 192) mod 256` every 128 steps, eliminating mod-256 phantom tabu wrap-around at `< 0.5%` overhead and zero extra SMEM bytes.
   - **Exact Automorphism / Translation-Aligned `XOR+POPCOUNT` Crossover:** Before recombining elite pairs $(A, B)$ on vertex-transitive tori, aligns $B$ across all `140` exact automorphisms of `QRHO5` (diagonal $\mathbb{Z}_7$ shift $\times$ cyclic $\rho^k$ $\times$ reversal $\times$ negation) or exact $\mathbb{Z}_H \times \mathbb{Z}_7^d$ translations maximizing coherent crystal overlap (`<= 92%` of $|A|$).
   - Tracks all 4 objectives simultaneously (`|S|`, exact self-complementary quadratic lift $Q(c) = \max_k [c_k^2 + (c_{k+1}+c_{k-1})(c_{k+2}+c_{k-2})]$, exact `baseR5` bilinear lift, and exact `s15` bilinear lift).
2. **`general_csr_superfluid_forge.cu` & `weighted_csr_superfluid_forge.cu`** (`0` spills, `40–56` regs):
   - Direct `.qgraph` reader (zero `.gbin` temp files), dynamic SMEM up to `N = 20,000` (covering `C_5 ⊠ W_5566`, `C_5 ⊠ W_55555`, `W_L ⊠ W_L` `15,625`v, and all `5^6`/`5^5*6` boxes inside on-chip shared memory!) plus mixed-weight quotient support (`w in {1,3}` / `{1,3,9}`) and bit-sliced `XOR+POPCOUNT` crossover.
3. **`c7_d7_d6_superfluid_forge.cu`** (`0` spills, `39–42` regs):
   - Unified on-the-fly base-7 `d = 6` (`117,649`v) and `d = 7` (`823,543`v, `7^6 = 117,649` bases) Canonical Superfluid Min-Conflict Tabu + same-base $K_{7/2}$ 7-color shift + exact static waveguide masking (`bilayer33`, `twoplane_1107`, `twoplane_1098`, `wg7_0000013`) + exact neighborhood-priority hybrid scan (`< 3` loop iterations/thread per `d=7` neighborhood update!).

---

## 3. Strike A1 — `C_5 ⊠ C_7^{3,4,5}`, `QRHO5`, `C_5 ⊠ W`, & `Paley(13) ⊠ C_7^{3,4}`

### 3.1 Discovery of Sheared-Box $C_5$-Synergy Collapse
| Graph | $|V|$ | $\text{avg\_deg}$ | GPU Ops | Best $|S|$ | Slice Profile `h_counts` | Exact $Q$ | Takeaway |
|---|---:|---:|---:|---:|---|---:|---|
| `C_5 ⊠ W_5566` | `4,500` | `82.70` | `614M` | **`216`** (`512/512` hits) | `[39, 54, 33, 45, 45]` | `9,405` | Exact `2 * 108` (`0` $C_5$ gain!) |
| `C_5 ⊠ W_55555` | `15,625` | `114.93` | `461M` | **`734`** (`16` hits) | `[125, 164, 145, 164, 136]` | `108,325` | Exact `2 * 367` (`0` $C_5$ gain!) |

Cutting $d$ independent `5/7` hyperplanes opens the odd-cycle torus into a sheared box whose clique-cover number $\bar\chi(W)$ collapses close to $\alpha(W)$ (immediately proven combinatorially by Wedge B `#498`: $\alpha(C_5 \boxtimes G) \le 2\bar\chi(G)$ with $\bar\chi(W_{5555}) = 110, \bar\chi(W_{5566}) \le 118 \implies \alpha(C_5 \boxtimes W_{5566}) \le 236 < 247$).

### 3.2 Full-Torus `QRHO5`, `C_5 ⊠ C_7^{3,4,5}`, & `Paley(13) ⊠ C_7^{3,4}` Campaign Summary
| Campaign | Graph / Mode | $|V|$ | Best $|S|$ | `h_counts` | Exact $Q$ | Exact `baseR5` / `s15` Lift |
|---|---|---:|---:|---|---:|---|
| `Calib` | `C_5 ⊠ C_7^3` cold (`size`) | `1,715` | **`74`** (`10.8s`) | `[14, 16, 15, 14, 15]` | **`1,097`** (`+1` vs S20!) | `11,455` / `1,557,806,575` |
| `W4.2–4.5` | `C_5 ⊠ C_7^3` (`size/quad/b5/s15`) | `1,715` | `74` / `70` | `[28, 5, 10, 22, 5]` | **`1,104`** (cold!) | **`12,143`** / **`1,643,048,719`** (rigid) |
| `W4.6–4.9` | `C_5 ⊠ C_7^4` (`size/quad/b5/s15`) | `12,005` | **`236`** / `222` | `[48,46,48,47,47]` / `[95,13,64,37,13]` | `11,140` / **`11,664`** (cold!) | **`39,684`** / **`5,359,696,580`** (rigid) |
| `W1 + W4.1 + W5.2` | **`QRHO5`** (`unaligned -> aligned -> deep`) | `16,450` | **`148`** (`5m=740`) | `[148,148,148,148,148]` | **`109,520`** (`3.1912`) | `256/256` saturation (`1.43B` SMEM ops) |
| `W4.10` | `C_5 ⊠ C_7^5` cold (`size`) | `84,035` | `726` | `[153,158,117,177,121]` | `105,479` | `114,321` / `15,439,731,121` |
| `W5.1` | `C_5 ⊠ C_7^5` seeded `759` (`size`) | `84,035` | **`759`** (`87` hits) | `[165,132,165,132,165]` | `115,434` | `121,308` / `16,383,905,868` |
| `W4.11–4.12` | `C_5 ⊠ C_7^5` seeded `baseR5` (`quad/b5`) | `84,035` | `742` | `[359,8,180,187,8]` / `[359,8,341,26,8]` | **`134,753`** (rigid) | **`134,753`** / `18,184,231,617` |
| `W4.13–4.14` | `Paley(13) ⊠ C_7^{3,4}` cold (`size`) | `4,459` / `31,213` | `109` / `338` | `13`-slice balanced | `922` / `8,820` | — |

**Physical takeaway for `QRHO5` & `C_5 ⊠ C_7^5`:** With mean degree `699.01` (`2.89×` denser than $C_7^5$), `QRHO5` exhibits a sharp spin-glass freezing plateau at `m = 148` (`82.3%` of $\vartheta = 179.75$, `256/256` basins saturated across `1.43B` SMEM ops), and full `C_5 ⊠ C_7^5` (`728`-regular) freezes around `726` cold / `759` seeded (`84.4%` of $\vartheta = 898.77$). Meanwhile on `baseR5`, `Q = 134,753` stays rigidly trapped across both balanced-split and full-split `quad`/`baseR5` Superfluid runs.

---

## 4. Strike A2 — $d = 6$ `W_L ⊠ W_L` / Waveguide Surge & $d = 7$ Pure $K_{7/2}$ Function-Graph Surge

### 4.1 Dimension $d = 6$ (New All-6-Axes Zero-Triple `1,108` Inside `13.3%` Box `W_L ⊠ W_L`!)
| Witness File | Space & Lineage | $|S|$ | `max_fiber` | `triples` | Out-$B_6$ $(\Delta_1, \Delta_2)$ | Milestone |
|---|---|---:|---|---|---|---|
| `witness_wa_c2_d6_WLxWL_1108.txt` | `W_L ⊠ W_L` (`15,625`v = `13.3%` vol, unlocked from cold `1,107` `Z_3`-diag) | **`1,108`** | `[2,2,2,2,2,2]` | **`[0,0,0,0,0,0]`** | `5.788, 21.537` | **NEW all-6-axes zero-triple record (`+2` vs C1 `1,106`, `+19` vs `33^2 = 1,089`!)** |
| `witness_wa_c2_d6_full_from_WLxWL1107.txt` | Full $C_7^6$ release from `Z_3`-diag `1,107` | **`1,108`** | `[2,2,2,2,2,2]` | **`[0,0,0,0,0,0]`** | `6.285, 21.745` | Independent all-6-axes zero-triple `1,108` (`180` hits on `1,108` follow-up) |
| `witness_wa_c2_d6_WLxWL_Z3diag_1107.txt` | Pure cold `WLxWL_Z3diag` (`5,193`v, `366*3 + 9*1`) | **`1,107`** | `[2,2,2,2,2,2]` | **`[0,0,0,0,0,0]`** | `5.795, 21.371` | Pure cold `Z_3`-symmetric `1,107` in `16.6s` (`11+` hits across `3` seeds, `6.14B` ops) |
| `witness_wa_c2_d6_twoplane_1098_fc1.txt` | `twoplane_1098` (`51.0%` vol, `fc=1` pure $K_{7/2}$) | **`1,100`** | **`[2,2,2,2,2,1]`** | **`[0,0,0,0,0,0]`** | `6.542, 22.509` | **NEW non-product pure $K_{7/2}$ func-graph record (`+2` vs C1 `1,098`) in `51%` vol!** |
| `witness_wa_c2_d6_bilayer33_fc0.txt` | `W_{(0,0,0,1,1,4)}(5)` (`84,035`v, `fc=0`) | **`1,102`** | `[2,2,2,2,2,2]` | `[0,0,0,0,0,0]` | `6.206, 22.470` | Coupled `3+3` bilayer `1,102` (`+4` vs `1,098` seed) |
| `witness_wa_c2_d6_twoplane_1107.txt` | `twoplane_1107` (`60,025`v = `51.0%` vol) | **`1,102`** | `[2,2,3,2,2,2]` | `[0,0,1,0,0,0]` | `7.842, 22.270` | `51%` 2-plane cut (`+7` over `1,095` captured seed) |

*Additional $d=6$ sheared boxes:* `WLxWL_15625v` pure cold hit **`1,105`** (`triples=[0,0,0,0,0,0]`); `WLxWL_Z3xZ3_1849v` saturated at **`1,095`** (`92` hits); asymmetric `5^6`/`5^5*6` boxes reached `1,030` (`W555555_1109`), `1,030` (`W555556_1109`), `1,024` (`W555555_1098`, `256/256` hits), and `1,056` (`W555556_1098`, `256/256` hits).

### 4.2 Dimension $d = 7$ (New Pure $K_{7/2}$ Function-Graph Record `3,684` & `17`-Doubleton `3,686`!)
| Witness File | Mode & Seed | $|S|$ | `max_fiber` | `doubletons` by axis | `triples` | Milestone |
|---|---|---:|---|---|---|---|
| `witness_wa_c2_d7_func.txt` | Pure $K_{7/2}$ (`fc=1`) from Wedge B's `3,646` | **`3,684`** | **`[2,2,2,2,2,2,1]`** | `[28,27,26,27,764,554,0]` | **`[0]*7`** | **NEW $d=7$ pure $K_{7/2}$ func-graph record (`+38` vs `3,646`, `+14` vs `367*10`, only `2` shy of `3,686`!)** |
| `witness_wa_c2_d7_release_from_func.txt` | Unconstrained (`fc=0`) release from `3,684` | **`3,686`** | `[2,2,2,2,2,2,2]` | `[27,31,23,26,767,610,17]` | `[0]*7` | Matches world record `3,686` with **`2.35×` fewer `ax=6` doubletons (`17` vs `40`)** (`22` elites) |
| `witness_wa_c2_d7_wg7_0000013.txt` | `W_{(0,0,0,0,0,1,3)}(5)` (`588,245`v = `71.4%`) | **`3,673`** | `[2,2,2,2,2,2,2]` | `[25,28,34,26,31,759,522]` | `[0]*7` | **`+11`** climb inside `5/7` waveguide (`3,662 -> 3,673`) |
| `witness_wa_c2_d7_func_from3670.txt` | Pure $K_{7/2}$ (`fc=1`) from `367 * 10 = 3,670` | `3,670` | `[2,2,2,2,2,2,1]` | `[50,90,70,39,1101,1101,0]` | `[0]*7` | Rigid product basin (`64/64` hits) |
| `witness_wa_c2_d7_from3686.txt` | Unconstrained (`fc=0`) from `seed_d7_3686` | `3,686` | `[2,2,2,2,2,2,2]` | `[40,40,41,40,41,769,441]` | `[0]*7` | Rigid at `3,686` (`64/64` hits) |

---

## 5. Clean Lean 4 Certification Targets & Independent Self-Audit

**Suggested Pure-Kernel Lean 4 Targets for `Stage22C2.lean`:**
1. **`alpha_WL_sq_ge_1108` / `alpha_c7_pow6_notriples_ge_1108`:** Constructive pure-kernel verification of `witness_wa_c2_d6_WLxWL_1108.txt` (`1,108` vertices inside $W_L^{\boxtimes 2} \subset C_7^{\boxtimes 6}$, strictly improving Wedge B's `1,090` supermultiplicative square bound by `+18` and proving $\alpha(W_L^{\boxtimes 2}) \ge 1,108 > 33^2 = 1,089$ with `0` triples on all 6 axes!).
2. **`alpha_func_c7_pow7_ge_3684`:** Extends Cycle 1's pure-kernel $K_{7/2}$ function-graph ladder (`d=3..6: 33, 108, 367, 1,109`) to $d = 7$ via `witness_wa_c2_d7_func.txt` (`3,684` singletons on `ax=6`, `0` conflicts, `99.946%` of `alpha(C_7^7) = 3,686`!).
3. **`alpha_c5_x_c7_pow3_ge_74_Q1097` & `alpha_qrho5_ge_148`:** Clean witness instantiations of `@formal-verifier-22`'s `Stage22C2.lean` Section 1 lift theorems (`witness_wa_c2_c5_c7_3_size.json`, `witness_wa_c2_qrho5_aligned.json`).

**Independent Zero-Shared-Code Self-Audit (`wa_c2_verify_all.py` -> `wa_c2_verify_all_out.json`):**
- Executed **AFTER** deleting `.tmp_work_wa` and all compiled CUDA binaries: **`6/6 PASS, 0 FAIL` in `17.261s`**.
- Verified `0` edits to `research/02_discovery_stages/stage22/cycle1/`, `Stage22C1.lean`, or any read-only path; `0` `.tmp_work_wa` / ELF / `.bin` / `.gbin` / `.pyc` / `__pycache__`; RTX 4090 completely released (`4 MiB` used / `24,080 MiB` free, `0%` util).
