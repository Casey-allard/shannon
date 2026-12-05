# Stage 6 GPU Strike Report — `opus-gpu-strike` (RTX 4090, sole GPU owner)

**Bottom line:** no witness beats `Wave25Lower.lean` at d=10 (`>= 135,092`). The best 10D set is still the known
**134,753** (C2_S3B on baseR5), and it was re-verified with two independent zero-edge checks. Every GPU strike
(full graph, product cores, fiber/letter, BPZ realisation, X-port searches) ended with a **0 net gain** record.
Two rigorous ϑ kills came out of this lane:
1. The **hole-ϑ rigidity law**.
2. **ϑ(E0K3_744) = 367.00**, which gives **α(E0K3⊠E0K3) = 134,689** exactly.

All code, logs and seeds are in `stage6/exp6b1_d9_d10/gpu_hole_strike/`. Compile settings: `nvcc -O3 -arch=sm_89`,
`TMPDIR=stage6/.tmp_build`, blocking sync (1 CPU thread), zero `/tmp`. Peak VRAM was ≈12.7 GiB of the 15 GiB budget,
alongside `butterfly-v4`.

---

## 0. Audit of the pre-existing Stage 6 10D files (`build_10d_csr.cpp`, `phase2_10d_manifold.cu`, `phase2_manifold_driver.py`)
| Finding | Severity |
|---|---|
| Every seed is a Cartesian 367×367 = **134,689**. The known 10D record 134,753 (C2_S3B) is **not** in the manifold, so the run starts below the record. | high |
| The manifold is a union of products truncated to 285k sites (`max_sites`), out of 1250² cross-crystal pairs (see wave-harmonics #178). Most of the S1×S1/S1×S2 pocket sites are adjacent to nearly everything. | high |
| "E8/Icosian transport": the 64 bit-masks come from an E8 potential evaluated on coordinates. They have no relation to the graph, so the transport is a random crossover. | medium (no structural content) |
| CSR builder: correct (243 neighbour buckets are distinct mod 7; per-row sort; no duplicates). E is an int32 count (fine at M=285k). | ok |
| Tabu kernel: degS updates are race-free (each CSR row has unique neighbours). Memory ≈ 250 MB. | ok |
**Decision:** not run. It is superseded by the full-graph engine in §1, which contains the phase2 manifold as a subgraph.

## 1. Full-graph C_7^{⊠10} ILS (`ils10d.cu`): 282,475,249 vertices, closed degree 59,049
- **State:** one `u64` word per vertex, `W[v] = (cnt<<52) | Σ ids of S-vertices in N[v]`. One `atomicAdd` per neighbour per add/remove.
  - A 1-tight vertex's unique blocker is `W[v] & mask`, read in O(1).
  - The `atomicAdd` return values on removal give the newly-free and newly-1-tight vertices (with their blockers) at no extra cost.
  - 2.26 GB per replica.
- **Episode:** kick (force-insert a 1-, 2- or 3-tight vertex, sampled from per-class lists that are refreshed every batch) → free refill → (1,2)-swaps around fresh 1-tight vertices (partner scan over N[y]) → ejection chains up to depth 3 → **undo if net < 0**. Plateau moves (net = 0) are kept.
- **Exactness:** add and remove both test-and-set the bit, every insert is verified after a fence, and the host does a global |S| / edge audit plus a free-hole refill after each batch.
  - A 64-walkers-per-replica variant produced *spurious* "gains". These were cross-walker accounting races: the netsum looked positive while the true |S| drifted down. That variant was dropped. Production runs use 1 walker (1024 threads) per replica.
- **Structural telemetry (non-S cnt histogram):**

| seed | 1-tight | 2-tight | 3-tight | ≥15 |
|---|---|---|---|---|
| C2rec 134,753 | **3,246** | 144,981 | 984,547 | 252.1M |
| ref×ref 134,689 | 7,440 | 196,040 | 1,142,310 | 250.6M |
| ref×C367_B | 9,325 | 185,276 | 1,152,524 | 250.9M |
| C367_B×CAL5 | 8,179 | 173,514 | 1,143,756 | 251.3M |

  The plateau is microscopic: about 1 vertex in 87,000 is 1-tight.
- **Production run (`run_main/ils10d.log`, 5 replicas: C2rec ×2, ref×ref, ref×C367_B, C367_B×CAL5):** 27.29M episodes in 6,224 s; see §6. **0 net improvement on all replicas.**

## 2. Hole-ϑ rigidity law (rigorous; `hole_theta.py`, `probe_core.py`, `hole_theta.log`)
Take J = X \ D (X a 367-crystal) and H = {v : N[v] ∩ J = ∅}. On (J∪H)^{⊠2} the following is an exact identity:
α = (m+a)² + [α(H⊠H) − a²], with m = |J| and a = α(H). Since α(H⊠H) ≤ ϑ(H)², the gain is at most ϑ(H)² − a².
- Every box hole of ref367 has **ϑ(H) = α(H)** (to SDP precision): (2,1,1,1,1) k=7 through (2,2,2,2,2) k=72, |H| ≤ 457.
- Layer holes do too: one layer k=53–55, two layers **k=107 (|H|=724)**.
- So does every lab core: `base_B` (H=16: 3·P4 + 2·K2, ϑ=α=8), `b10_B` (H=20, ϑ=α=10), `base_N` (H=104, ϑ=α=45).
- ⇒ **Frozen-core hole repairs give exactly zero gain.** The 64-vertex BPZ gain is not a hole effect: it comes from different fibres on different rows (`N×V`, `V×N∪A`, …).

## 3. ϑ caps on the wave-harmonics cores (#182) (`core_theta.py`, `he0_theta.py`)
| core | |V| | ϑ | cap α(H⊠H) ≤ ϑ² | verdict |
|---|---|---|---|---|
| E0K3_744 | 744 | **367.00** (SCS 366.996) | 134,689 (= 367², since H ⊇ ref+e0) | **dead (rigorous, margin 0.55 ≫ solver error 0.004)** |
| HE0_2541 = C_7 ⊠ K4 (exact) | 2541 | 3.3177 × ϑ(K4)=113.98 → **378.16** | 143,003 | open; GPU SA ≤ 134,689 |
| MAX_THETA | 2526 | not computed (the "theta_lb 396" in the JSON is a proxy, not a bound; see #195) | ≤ 412.16² (χ̄_f) | open; cold SA only |

## 4. Product SA engine (`prod_sa.cu`): weighted MIS on G1 ⊠ G2 with bit-sliced AND+POPCOUNT
Conflict(x,y) = Σ_{x'∈N1[x]} w(z[x'] & N2[y]), where z[x] is a bitset over V(G2). One warp per replica.
Throughput: 9.2e7 moves/s (744-core), 1.2e7 moves/s (2541-core), 2.4–3.2e7 moves/s (C_7^5 ⊠ letters).
| strike | object | moves | result |
|---|---|---|---|
| E0K3⊠E0K3 | 553k vertices | 5.6e9 | 134,689 (= ϑ-cap; optimal) |
| HE0⊠HE0 | 6.46M vertices, 4 seeds ref+te0 | ≈1.2e10 | 134,689 (no gain) |
| MAX_THETA⊠MAX_THETA | 6.38M vertices, cold (no crystal translate fits) | see §6 | cold SA far below 134,689 (uninformative) |
| **Fiber strike** C_7^5 ⊠ L′ (L′ = 7-letter BPZ non-sep graph, weights |P_b|) | 117,649 weighted vertices; every weighted IS lifts to ∪{x}×P_b | 1.7e9 | **134,753** (C2 is a strict local optimum even with a free 5D x-side) |
| **BPZ realisation** C_7^5 ⊠ Γ_sep ({B,N,A,D,H,V}, weights = finite-difference gradient of `eval_bpz_tower_rate`) | every weighted IS is a valid letter realisation; all 256 replica bests scored with the exact tower rate | 2.8e9 + T40 run | **all return baseR5 (3.2588202)** |
| **X-port search** (opus-lb #187/#191/#192): fixed ports, X ∩ F = ∅, weights (N,D,A) = (21,20,19) and mirror, FFT placement seeds (all 3840 signed perms × 16807 translations of 17 crystals) | 16 q2 port pairs | see §6 | see §6 |
| baseR5 X-search, weight 20 on |X| (+1 for N) | 15,851 vertices | 2.06e10 | max (367, N=322) = baseR5; no (367, N≥323) / (366, N≥343) |

## 5. Verification
- `verify10.py` runs (a) an independent 5D-bucket exact check and (b) the standalone `stage5/audit/verify_stage5_witness.py --direct 10`.
- Calibrated on `seeds/C2rec.i32`: **0 edges, card 134,753, valid, beats_wave25 = false** (independent check 2.0 s; standalone 19 m 51 s).
- No new best above any seed was ever produced, so there was nothing new to verify. Every ILS seed load also passes the GPU global edge audit (0 edges).

## 6. Final telemetry
**Full-graph ILS (`run_main/ils10d.log`):** stopped cleanly at **t = 6,224 s** on the coordinator's request (#196).
- 5 replicas: **27.29M episodes**, **48.9M kicks**, **1.19M (1,2)-swaps executed**, 9.11M plateau moves kept, 18.18M episodes undone.
- conflicts 0, refill 0, netsum 0. **NEW-BEST events: 0.**
- Final |S| = [134,753, 134,753, 134,689, 134,689, 134,689], identical to the seeds.
- Throughput ≈ 4.4k episodes/s total, with the GPU shared with butterfly-v4 at 100% util.

**Product-SA runs (`run_core/*.log`, `run_fiber/*.log`, `run_realize/*`, `run_x/*.log`, `run_xc/`):**
| run | replicas | moves | best | seed |
|---|---|---|---|---|
| E0K3⊠E0K3 test + long (T 0.6→0.02, period 2e7) | 512 | 5.6e9 + **9.5e10** | 134,689 | 134,689 (= ϑ cap) |
| HE0⊠HE0 seeded (4× ref+te0) | 512 | 1.16e10 | 134,689 | 134,689 |
| MAX_THETA⊠MAX_THETA cold | 512 | ≈1.2e10 | 55,359 (cold SA ineffective) | none |
| MAX_THETA 5D α-estimate | 1024 | 6.6e9 (2.1e8 moves/s) | α ≥ 361 (no image of any of the 5 crystals under 3840 signed perms × 16807 translations lies inside; CP-SAT 300 s: [254, 474]) | — |
| Fiber C_7^5 ⊠ L′ (T 6→0.3, T 1.5→0.05) | 512 | 1.7e9 | 134,753 | 134,753 |
| BPZ realisation C_7^5 ⊠ Γ_sep (T 150→4, T 40→2) | 256 | ≈5e9 | baseR5 rate 3.2588202 (all replicas) | 3.2588202 |
| baseR5 X-search (weight 20 on \|X\|, +1 for N; T 1.5→0.15 and 8→0.3) | 1024 | 2.6e9 + 2.06e10 | (367, N=322) | (367, 322) |

**X-port search over the 16 q2 port candidates (`run_xc/SUMMARY.log`; 75 s × 2 weightings each; 512 replicas; all replica bests scored with the exact tower rate):**
| cand | best (c, N, A, D) | BPZ rate | beat window (opus-lb #192) |
|---|---|---|---|
| b00 (b=8) | (367, 322, 19, 26) = baseR5 | 3.2588202 | needs (367, ≥323, 8, 36) or (366, ≥343) |
| b01 (b=9) | (366, 317, 23, 26) | 3.2585319 | — |
| b02 (b=10) | (365, 312, 26/27, 27/26) | 3.2583079 | needs (366, ≥322) or (365, ≥343) |
| b10 (b=14) | (353, 353, 0, 0) | 3.2573916 | needs (365, ≥327) or (364, ≥341) |
| b03–b09, b11–b15 | (345–355, N=c, 0, 0): B-type placements | 3.2567–3.2575 | — |
None crosses. The SA found no high-c set with the required lopsided A/D split for any port pair.

**Hole-ϑ (`hole_theta.log`):** every box hole k=7..72 and every layer hole k=53..107 (|H| up to 724) has ϑ(H) − α(H) within ±0.21, i.e. within SCS tolerance; the ϑ values are integral.

## 7. Verdict and pointers
- **No `[BREAKTHROUGH]`.** The d=10 record stays at 134,753 (rate 3.2580207). Every strike-space tested here returns either a seed or a proven optimum:
  - full graph (ILS);
  - E0K3/HE0/MAX_THETA cores;
  - the fiber / letter layer C_7^5 ⊠ L′;
  - the BPZ realisation layer C_7^5 ⊠ Γ_sep;
  - the X-port layer, both baseR5 and the 16 q2 candidates.
- **New rigorous walls:**
  - (i) the hole-ϑ law: ϑ(H) = α(H) for every hole, so frozen-core 5+5 repairs are worthless;
  - (ii) ϑ(E0K3) = 367.00, so its product is capped at 367².
- **New exact objects for future runs (GPU-ready):**
  - α_w(C_7^5 ⊠ L′), the fiber layer: a free 5D x-side over any letter library;
  - C_7^5 ⊠ Γ_sep, the realisation layer: every weighted IS is a valid BPZ realisation;
  - a generic `prod_sa` with host-side nonlinear (tower-rate) scoring of all replicas.
- **Highest remaining upside (not reached here):** opus-lb's open item, a *jointly grown* (I0, I1, X) three-phase B_5(φ, φ′, ψ) search under the lopsided BPZ objective. `realize_prob.py` + `prod_sa` already encode it as C_7^5 ⊠ Γ_sep. What is missing is better than linearised weights, e.g. an iterated re-linearisation targeting the (367, 323, 8, 36) window.
