# Socratic Step 16 — Track 2 Report: Exact Decision $\alpha(\mathrm{Z4\_H150\_152\_4D}) = 26$ & Non-SDP Gap X-Ray

**Verdict:** **PROVED EXACT — $\alpha(\mathrm{Z4\_H150\_152\_4D}) = 26$ (`52 / 52` orbits closed, `0` conflicts on `26`-vertex witness $\to 104$ vertices in $C_7^{\boxtimes 4}$, `0` independent sets of size $\ge 27$ exist).**
**Immediate 5D Corollary:** Strictly closes BOTH highest-LP open Order-8 flip-axis $B_5$-subgroups of $C_7^{\boxtimes 5}$ — **`cls 150` ($Q_8$)** and **`cls 152` ($\mathbb{Z}_8$)** — at **$\le 363 < 367$** (improving Stage 23's `<= 407` and Step 12's `<= 395`).

---

## 1. Solver Breakthrough & Complete 52/52 Exact Closure

Building on Step 14's verified `47/52` checkpoint (`k51..k5` closed), Step 16 Track 2 closed the final 5 hardest orbits (`k4..k0`, `rem = 442..487`) in **47.4 minutes total wall-clock** on 16 CPU cores (`CUDA_VISIBLE_DEVICES=""`) via two compounding algorithmic breakthroughs:

1. **`SCIP-Turbo` (`1T` per worker, ~3.8x–4.2x faster than default SCIP & >10x faster than HiGHS/CP-SAT on the flat `28.75` face):**
   - Disabled all 38 primal heuristics (`freq = -1`), cut separation (`maxroundsroot = 0, maxrounds = 0`), and probing (`freq = -1`), switched to pure pseudocost branching (`branching/pscost/priority = 100000`, eliminating wasted strong-branching LPs on the flat `28.75` face) with DFS warm-basis node selection (`nodeselection/dfs/stdpriority = 500000`).
2. **Exact $N/H$ Symmetry-Broken $U_3$ Closure + Unified Rolling-Window 16-Core LPT Pool:**
   - Directly closed `k4_u81` (`rem=442`, `120` leaves, `4389.6s` CPU / `575.8s` wall) and `k3_u233` (`rem=450`, `225` leaves, `2776.7s` CPU / `184.3s` wall, `15.1x` speedup on 16 cores).
   - Once `k51..k3` are closed, every independent set $S$ of size $\ge 27$ must intersect $U_3 := O_0 \cup O_1 \cup O_2$ (`48` vertices). Decomposing by $|S \cap U_3| = 1$ (**3 canonical singles**, `rem = 448..451`, `target_rem = 26`) versus $|S \cap U_3| \ge 2$ (**69 canonical non-edge pair-orbits** under $|N/H|=16$, `rem = 384..408`, `target_rem = 25`, with exact minimum-rank canonical ordering and virtual conflict edges `ve`) cut the remaining work dramatically.
   - Running all `69` pair-orbits in a rolling-window (`window=6`) unified 16-core LPT max-heap eliminated per-PO tail stalls while checkpointing every closed PO atomically (`15,793s` CPU / `1,219s` wall = `13.0x` average efficiency across 16 cores).

### Closure Tally Across All 52 $N/H$-Orbits (`z4_step16_master_cert.json`)

| Orbit Band | Method / Proof Certificate | Leaves Closed | Wall Time | Status |
| :--- | :--- | ---: | ---: | :--- |
| `k51..k15` (37 orbits) | Exact HiGHS LP (`max 1+LP = 26.92442 < 27`) | 37 | `< 1s` | **LP_PRUNED** |
| `k14..k10` (5 orbits) | Step 12 exact CP-SAT proof trees | 20 | prior | **INFEASIBLE** |
| `k9..k7` (3 orbits) | Step 12 + Step 14 CP-SAT / HiGHS / SCIP trees | 87 | prior | **INFEASIBLE** |
| `k6_u227`, `k5_u74` (2 orbits) | Step 14 SCIP proof trees | 127 | prior | **INFEASIBLE** |
| `k4_u81` (`rem=442`) | Step 16 `SCIP-Turbo 16x1T` | 120 | `575.8s` | **INFEASIBLE** |
| `k3_u233` (`rem=450`) | Step 16 `SCIP-Turbo 16x1T` | 225 | `184.3s` | **INFEASIBLE** |
| `U3_single_k2,k1,k0` (`rem=451,451,448`) | Step 16 `SCIP-Turbo 16x1T` (`|S∩U_3|=1`) | 1,800 | `864.5s` | **INFEASIBLE** |
| `U3_po000..po068` (69 POs, `rem=384..408`) | Step 16 unified 16T LPT pool (`|S∩U_3|>=2`) | 3,550 (`1` LP) | `1,219.0s` | **INFEASIBLE** |
| **TOTAL (`52 / 52` orbits)** | **Exact $\alpha(\mathrm{Z4\_H150\_152\_4D}) = 26$** | **5,929 + 37 LP** | **47.4 min (Step 16)** | **100% CERTIFIED** |

---

## 2. Standalone Zero-Shared-Code Independent Verification (`verify_step16_track2.py`)

`verify_step16_track2.py` imports **zero** project files and independently verified the entire proof chain in `491.58s` (`-B -W error` clean):

1. **Elementary $C_7$ Cut Lemmas:** Independently proved $\alpha(C_7) = 3$, $\alpha(C_7^2) = 10$, $\alpha_{-I}(C_7^2 \setminus \{0\}) = 10$, and $\alpha_{-I}(C_7^3 \setminus \{0\}) = 32$ via exact CP-SAT (with $\alpha(C_7^3) = 33$ certified in pure-kernel Lean 4 `ShannonC7/`).
2. **Graph & Symmetry Reconstruction:** Rebuilt `Z4_H150_152_4D` directly from $g_{\mathbb{Z}_4} = ((2,3,0,1),(-1,1,1,-1))$ on $\mathbb{Z}_7^4$, confirming `566` independent 4-orbits, `21,007` exact edges matching Stage 23 spec, all `16` automorphisms in $N/H$, exact `52`-orbit partition, and all `3,056` cliques (every clique valid and covering `21,007/21,007` edges).
3. **First-Principles Cut Soundness:** Verified every single geometric inequality in `z4_instance_data.txt` (`8/8` 3D-slabs, `76/76` 2D-slabs, `344/344` 1D-tubes) directly from `orb_pts` and valid GCD floor-rounding.
4. **Lower-Bound Witness:** Verified `wit26` has `0` conflicts on all $\binom{26}{2}$ pairs in `Z4_H150_152_4D` and lifts to a `104`-vertex `0`-conflict $\mathbb{Z}_4$-invariant independent set in $C_7^{\boxtimes 4}$.
5. **100% Proof-Tree & Symmetry-Bijection Audit:** Re-solved `k51..k15` (`37` orbits) from scratch via `scipy` HiGHS LP (`max = 26.92442 < 27`); audited every internal split clique, child partition, forced-set independence, virtual conflict edge (`ve`), `LP_PRUNED` leaf, and `INFEASIBLE` leaf across `k14..k3`, all `3` $U_3$ singles, and the independently recomputed `69`-pair-orbit bijection (`5,929` leaves total, `0` open leaves).
6. **3-Solver Independent Cross-Check (ZERO SCIP):** Re-solved **12 diverse `INFEASIBLE` leaves** across `k4`, `k3`, all 3 `U_3` singles, and `U_3` pair-orbits (with `ve = 0, 2, 5, 7, 17` and `rem` up to `326`) using **BOTH `HiGHS 1.16.0` MIP AND `OR-Tools CP-SAT`** — **`12 / 12` confirmed `INFEASIBLE` across all 3 independent solvers (`SCIP == HiGHS == CP-SAT`)**.

---

## 3. Exact 5D Closure Corollary for `cls 150` ($Q_8$) & `cls 152` ($\mathbb{Z}_8$)

Verified directly against `enumerate_b5_subgroups()`:
- Both `cls 150` ($Q_8$) and `cls 152` ($\mathbb{Z}_8$) flip axis `4` ($S_t \leftrightarrow S_{-t}$), have index-2 stabilizer $H \cong \mathbb{Z}_4$ acting freely on $\mathbb{Z}_7^4 \setminus \{0\}$ (`{1: 1, 4: 600}` orbits, `566` independent = `Z4_H150_152_4D`), and have full Order-8 action on $S_0$ acting freely on $\mathbb{Z}_7^4 \setminus \{0\}$ (`{1: 1, 8: 300}` orbits).
- Writing $|S_t| = 4 k_t + f_t$ ($f_t \in \{0, 1\}$, $k_{-t} = k_t$, and **$2 \mid k_0$** since $S_0 \setminus \{0\}$ is a union of size-8 orbits):
  - Adjacent pairs satisfy $k_t + k_{t+1} \le \alpha(\mathrm{Z4\_H150\_152\_4D}) = 26 \implies 2\sum_{t=0}^6 k_t \le 182 \implies \sum_{t=0}^6 k_t \le 91$.
  - Since $\sum_{t=0}^6 k_t = k_0 + 2(k_1 + k_2 + k_3)$ is even, $\sum_{t=0}^6 k_t \le 90$.
  - On the fixed line $\{(0,0,0,0,t)\}$, $\sum_{t=0}^6 f_t \le \alpha(C_7) = 3$.
  - Therefore **$|S| = 4\sum_{t=0}^6 k_t + \sum_{t=0}^6 f_t \le 4 \cdot 90 + 3 = \mathbf{363 < 367}$.**

---

## 4. Algebraic & Combinatorial X-Ray of the `30.1959 -> 28.75 -> 26` Non-SDP Gap (`xray_z4_non_sdp_gap.py`)

For cross-pollination into Track 3 (non-SDP / non-submodular upper bounds), `Z4_H150_152_4D` is now a **clean, exact 566-vertex benchmark with a large certified non-SDP / non-LP gap**:

| Invariant / Relaxation on `Z4_H150_152_4D` (`566`v, `21,007`e) | Exact Value | Gap Above $\alpha = 26$ |
| :--- | ---: | ---: |
| Canonical finite-field fitting ranks `rk_F2(I+A)`, `rk_F7(I+A)`, `rk_R(I+A)` | `558, 560, 563` | — |
| Cvetković adjacency inertia (`eigs +/0/- = 187/0/379`) | `187` | — |
| $\mathbb{Z}_4$-projected Lovász matrix $Q_B = \frac{1}{4}\Pi^\top B_1^{\otimes 4}\Pi$ (`rank = 156`, PSD) | `156` (rank) / `30.2109` (`1^T Q_B^+ 1`) | `+4.2109 (+16.2%)` |
| Fractional clique cover LP (`3,056` cliques only) | `35.6447` (`< 3.5^4/4 = 37.5156`) | `+9.6447 (+37.1%)` |
| Exact Lovász $\vartheta(\mathrm{Z4\_H150\_152\_4D})$ (Stage 23 SDP) | `30.1959` (`< vartheta_7^4/4 = 30.2880`) | `+4.1959 (+16.1%)` |
| Exact Schrijver $\vartheta' + 3,056$ cliques (Stage 23 SDP) | `30.1370` | `+4.1370 (+15.9%)` |
| Exact Geometric LP (`cliques + 8 3D-slabs + 76 2D-slabs + 344 1D-tubes + 1-slices`) | **`28.750000`** (`= 230/8` exact!) | **`+2.7500 (+10.6%)`** |
| **Exact $\alpha(\mathrm{Z4\_H150\_152\_4D})$ (Step 16 certified)** | **`26`** | **`0`** |

### Key Structural Diagnostics for Track 3
1. **Simultaneous 3D-Slab Saturation vs. Integer $\mathbb{Z}_4$-Frustration:** The `28.75 = 230/8` LP optimum saturates **all 8** 3D-slabs simultaneously at `[33, 33, 33, 32, 33, 33, 33, 32]` (neither 2D-slabs, 1D-tubes, nor 1-slices move `28.75` by even `1e-6`!). By contrast, the optimal `26`-IS (`104`v in $C_7^4$) achieves `[28, 29, 32, 30, 29, 29, 31, 30]` (deficits `[5, 4, 1, 2, 4, 4, 2, 2]`), with 1-slice loads `[16, 12, 17, 15, 15, 17, 12]` on `ax=0,2` and `[16, 13, 16, 15, 15, 16, 13]` on `ax=1,3`. Because $g_{\mathbb{Z}_4}$ rotates `ax=0 <-> ax=2` and `ax=1 <-> ax=3` simultaneously (and $g_{\mathbb{Z}_4}^2 = -I$ forces even weight on the `{3,4}` slabs and `x_ax = 0` slices), integer packing cannot align Dual-Bohr Bragg frames across two orthogonally coupled 3D-slab stacks at once.
2. **Exact Spectral Leakage Signature of `wit26`:** In $\mathbb{Z}_7^4$, `wit26`'s top 4 non-DC Fourier modes are the $\mathbb{Z}_4$-orbit of **`(1, 1, 1, 3)`** (`|f_hat|^2 = 1682.4` each), with **97.72%** of non-DC energy leaking outside the Lovász `{0, ±3}^4` cone (`[2.28%, 15.23%, 47.36%, 30.27%, 4.86%]` by `# of non-{0,±3} coords`). Exact Lovász Parseval gives `|S| = 104.0000 = 89.2761 (DC = 104^2/vartheta_7^4) + 14.7239 (non-DC leakage)`, i.e. **`14.16%` $\mathbb{Z}_4$-enforced spectral leakage** — a clean finite testbed for any candidate non-SDP upper bound aiming to beat $\vartheta$ and $\vartheta'$ without relying on `Las_k` SDP hierarchies.

---

## 5. Artifacts Produced
- Master decider: `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider/z4_step16_master_decider.py`
- Complete 52/52 exact certificate: `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider/z4_step16_master_cert.json`
- Standalone zero-shared-code verifier: `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider/verify_step16_track2.py`
- Non-SDP gap X-ray script: `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider/xray_z4_non_sdp_gap.py`
- This report: `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider/TRACK2_REPORT.md`
