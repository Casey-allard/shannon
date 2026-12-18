# Stage 4 Track 2 Report — `LB-Q1` (Negacyclic Bragg Phason-SAT) & $B_4$ Orbit Handoff

- **Lead:** `wave-harmonics`
- **Verdict:** **$B_4$ Handoff DELIVERED (`#121`); `LB-Q1` CLEANLY PRUNED** — both falsifiable kill-switches (`B_4: 113 -> 108` calibration AND `LB-W2` $r_{\min} \ge 1.85$ pre-filter for irreducible $p_6(T)$ in $d = 6$) triggered decisively, while quantitatively confirming both `Theorem LB-2` (`ref367` = `0.06s` exact `K=2` phason crystal of $B_5$!) and `Theorem LB-W2` ($L_2$-isotropy trap on $B_6^*$).
- **Artifacts:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track2_bragg/` (`export_b4_orbits.py`, `run_lb_q1_calib.py`, `run_lb_w2_prefilter.py`, `scan_bragg_lattices.cpp`, `deep_scan_lattices.cpp`, `p6_prefilter_results.json`, `track2_summary.json`, `track2.log`) and `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/b4_t4_orbits.json`.

---

## 1. Completed Immediate Handoff to Track 1 (`b4_t4_orbits.json`)

Exported exact $B_4 = 3 I + T_4 - T_4^2$ ($T_4(x_0,x_1,x_2,x_3) = (x_1,x_2,x_3,-x_0) \bmod 7$, $|\det| = 113 = 1 + 14 \times 8$) with exact odd-symmetric nearest-integer rounding $\lfloor x + 0.5 \rfloor \bmod 7$ (zero half-integer ties, 100% $T_4$-invariant):
- Continuous $r_{\min} = 1.920354$ (`8` short vectors $< 2$); only `36` total $C_7^{\boxtimes 4}$ edges across all `113` rounded vertices.
- **`14/15` $T_4$-orbits internally independent** (all except orbit `5`); **`13/14` free 8-orbits self-loop-free for both $A_1$ and $A_3$** in `AC-8`.
- Max $T_4$-invariant IS inside rounded $B_4$ = **`89`** (`[0,1,3,4,6,7,8,9,10,12,13,14]`).
- Delivered `244` exact `size_24`, `244` exact `size_25`, and `519` exact `size_32` mutually independent $T_4$-orbit warm-starts for `AC-8`'s $A_0$ (`#121`).

---

## 2. Hard Calibration Kill-Switch Results (`B_4 -> 108` & `B_5 -> 367`)

| Scaffold | $|\det|$ | Exact $r_{\min}$ | `K=1` Edges | `K=1` Opt | `K=2` Opt | `K=3` Opt | `K=4` Opt | Target & Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`B_4` (`3+T-T^2`)** | `113` | `1.920354` | `36` (`0.32/pt`) | `93` (`0.01s`) | `100` (40 blind $\phi$) | `101` (10 $\phi$) | `102` (`2.0s`, `K=8 -> 102`) | **MISS (`102 < 108`) — KILL #1** |
| **`B4_toep` (`c7Pow4Trie` X-ray)** | `109` | `1.926606` | `7` (at $\phi_{4,\mathrm{opt}}$) | `103` (`0.00s`) | `106` (`0.01s`) | `106` (`0.03s`) | — | **MISS (`106 < 108`)** |
| **`B_5` (`3T+T^2-T^3-T^4`, $\phi_{\mathrm{opt}}$)** | `382` | **`1.979058`** | **`35` (`0.09/pt`)** | `355` (`0.01s`) | **`367` (`0.06s`!)** | **`367` (`1.24s`)** | `367` (`ub=369`) | **EXACT `367` at $\phi_{\mathrm{opt}}$!** |
| **`B_5` (100 blind random $\phi$)** | `382` | `1.979058` | `35–37` | `355` | **`366`** (`8.4s`) | — | — | `1` shy of `367` (razor-thin $\phi$) |

**Key Structural X-Ray Findings:**
- **Polak–Schrijver `ref_exact_d5_N367` vs. $\Lambda_{B_5} + \phi_{\mathrm{opt}}$:** `367/367` points match 1-to-1 with unique sites of $\Lambda_{B_5}$; **`96.2%` sit within $L_\infty \le 0.5$** (`K=1`) and **`100.0%` within $L_\infty \le 0.5194$** (`K=2`), enabling OR-Tools CP-SAT (`linearization_level=0`) to recover **exact `367` [OPTIMAL] in `0.06s`**! This works in $d=5$ because $7^5 + 1 = 44 \times 382$ creates an accidental `1%`-close resonance ($r_{\min} = 1.9791$, `0.09` edges/site).
- **Lean `c7Pow4Trie` (`108`) vs. $\Lambda_{B_{4,\mathrm{toep}}} + \phi_{4,\mathrm{opt}}$:** X-raying `c7Pow4Trie` (`SmallPowers.lean`) revealed its actual Bragg star is the $4 \times 4$ Toeplitz truncation of $B_5$ ($|\det|=109$), not negacyclic $B_4$ (`113`), and `22.2%` of its points have multi-axis phason displacements up to $L_\infty = 0.8022$, exceeding `K=2, 3`.

---

## 3. `LB-W2` Algebraic Pre-Filter & Direct $d = 6$ Phason-SAT Probes (KILL-SWITCH #2 TRIGGERED)

Exhaustive scans across four distinct 6D Bragg families (`p6_prefilter_results.json`, `scan_bragg_lattices.cpp`, `deep_scan_lattices.cpp`):

| 6D Lattice Family | Search Scope | Best Irreducible $r_{\min}$ | `K=1` Edges | `K=1` Opt | `K=2` Opt | Verdict vs `1,198` |
|---|---|---:|---:|---:|---:|---|
| **`B_6^* = [2,2,-1,0,-1,1]`** | Explicit (`det=1,261`, `cond=1.57`) | **`1.393339`** | `3,896` | `459` | `509` (`15s`) | **CONFIRMS `LB-W2` $L_2$-Isotropy Trap!** |
| **Negacyclic $p_6(T) \in \mathbb{Z}[T]/(T^6+1)$** | `29,929` polys (`93` unique in `[1200,1340]`) | **`1.781818`** (`det=1,210`) | `858` | `800` | `917` (`15s`) | **`0` irreducible $\ge 1.85$ — KILL #2!** |
| **Reducible Negacyclic `[1,0,-3,0,-1,0]`** | `5` hits at `det = 1,296 = 36^2` ($B_3 \oplus B_3$) | `1.944444` | `500` | `1,089` | `1,089` (`0.29s`) | Exact $33^2 = 1,089 \ll 1,198$ |
| **6×6 Banded Toeplitz (`t0=3`)** | `59,049` matrices (`2,974` in `[1198,1340]`) | `1.944444` (`TOEP6_1296_n38`) | `585` | `1,049` | `1,091` (`6.6s`) | All 20 hits $\ge 1.90$ at `det=1,296`, $\le 1,091$ |
| **Power-Cyclic $d=6$ (`N in [1198,1380]`)** | 100% exhaustive in C++ (`0.4s`) | `< 1.88` (`0` hits $\ge 1.88$) | — | — | — | **ZERO hits $\ge 1.88$!** |
| **General-Cyclic `S1_d6_1109`** | `N=1,109`, `k=[1,370,107,373,335,380]` | `1.956718` | `140` | `987` | `1,032` (`0.15s`) | Provably $\le 1,032$ at `K=2` |
| **General-Cyclic `S1_d6_1198`** | `N=1,198`, `k=[1,399,337,542,363,33]` | `1.910684` | `400` | `961` | `1,022` (`0.71s`) | Provably $\le 1,022$ at `K=2` (`<< 1,198`) |
| **General-Cyclic `Cyc_d6_1199`** | C++ hill-climb (`a=[1,1012,981,327,3,337]`) | `1.909091` | `396` | `955` | `1,004` (`0.19s`) | Provably $\le 1,004$ at `K=2` (`<< 1,198`) |

*(Exhaustive C++ power-cyclic scans also confirmed $B_4$ (`113`, `r_min=1.9204`) and $B_5$ (`382`, `r_min=1.9791`) are the **unique** power-cyclic champions in $d=4,5$, and $N=3,985$ (`r_min=1.8866`, `3,040` edges) is the unique $d=7$ power-cyclic hit $\ge 1.88$.)*

---

## 4. Scientific Conclusion & Reallocation of Compute

`LB-Q1` is cleanly pruned under both falsifiable kill-switches. The physics is completely transparent: single-lattice displacive phason SAT requires an extreme accidental resonance ($r_{\min} \ge 1.97$, `< 0.1` edges/site, as uniquely occurs at $7^5 + 1 = 44 \times 382$ in $d = 5$); in $d = 6$, the `LB-W2` $L_2$-isotropy trap (`B_6^* -> 1.3933`) and the cyclic Farey ceiling (`r_min <= 1.911`, `>= 400` edges) cap `K=2` phason-SAT provably at `1,022–1,091 << 1,198`. This confirms that **non-lattice overlapping co-graph blow-ups (Tracks 1 & 3)** are the decisive direct-hit path past `3.258839`.
