# Stage 8 Door 3 (`LB`) Report — `d=6` (`1,109`) & Cold Non-`H_705` 5D Core GPU Strikes

## 1. Direct-Hit Hypotheses Tested
1. **Track 3A ($d=6$ Non-Lattice Basin Strike):** Starting directly from the certified non-slab Lean 4 `1,109`-vertex solution in [Pow6Lower.lean](file:///home/callard/shannon/ShannonC7/Pow6Lower.lean) (`7`-slice structure) and multi-slice twisted/mixed `367`-crystals (`WIT_CAL5`, `C367_B`, `ref367`), can high-throughput RTX 4090 multi-blocker destruction + exact `c==0` greedy free-refill overcome the Wall 10/13 single-lattice ceiling (`1,102`) to break `1,109` (targeting `>= 1,198` to beat `Wave25`)?
2. **Track 3B (Cold Non-`H_705` High-`b` 5D Cores):** Starting completely outside `baseR5`'s 705-vertex hull `H_705` (`alpha(H_705) = 367`) with cold maximal 5D independent sets and crossed `(WIT_CAL5, C367_B)` triples at high mismatch `b = 10..45`, can joint 3-phase `(I_0, I_1, X)` GPU simulated annealing discover a fundamentally new $(B, N)$ core beating `Wave25` (`3.2588391806`)?

Files & logs:
- Track 3A: [extract_d6_seeds.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/lb_d6_and_cold_cores/extract_d6_seeds.py), [c7_d6_1109_gpu.cu](file:///home/callard/shannon/research/02_discovery_stages/stage8/lb_d6_and_cold_cores/c7_d6_1109_gpu.cu), [d6_1109_gpu.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/lb_d6_and_cold_cores/d6_1109_gpu.log)
- Track 3B: [run_cold_cores.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/lb_d6_and_cold_cores/run_cold_cores.py), [cold_cores.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/lb_d6_and_cold_cores/cold_cores.log), [run_cold_best.json](file:///home/callard/shannon/research/02_discovery_stages/stage8/lb_d6_and_cold_cores/run_cold_best.json)

---

## 2. Track 3A Results: `2.13e+09`-Move $d=6$ RTX 4090 Strike

- **Exact Certified Seed Extraction (`extract_d6_seeds.py`):**
  - Parsed `d6_1109_Slice0..6` directly from [Pow6Lower.lean](file:///home/callard/shannon/ShannonC7/Pow6Lower.lean) (`card = 1109, verified 0 edges in C_7^6!`).
  - Built `21` verified zero-edge $d=6$ seeds (`d6_seeds.bin`): the Lean `1,109` witness, 4 coordinate/sign/shift automorphisms, 8 drop-and-refill twisted derivatives, and 8 non-slab 3-slice `(0, 2, 4)` combinations of mixed 367-crystals (`WIT_CAL5`, `C367_B`, `ref367`) with greedy completion.
- **CUDA Engine (`c7_d6_1109_gpu.cu`, `nvcc -O3 -arch=sm_89`):**
  - Stores the entire $117,649$-vertex state bitset (`1,839` 64-bit words = `14.4 KB`) per replica in warp-shared memory `__shared__ uint64_t s_bits[WORDS6]`, paired with exact global `uint16_t` neighbor conflict counters `cnt[117649]` over the `729`-element closed neighborhood and up to `3`-blocker destruction + `c == 0` greedy free-refill scan.
  - `5s` calibration (`9.47e+06` moves) verified clean (`cal_d6_best.bin` `1,109`, `0` edges).
- **Production RTX 4090 Strike (`300.04s`, `R = 256` parallel temperature-cycled replicas, `4,161` epochs, `2.13e+09` moves):**
  - **Best Independent Set Found:** **`card = 1109`** (`r = 0`), verified `VERIFIED run_d6_best.bin: card= 1109 0 edges in C_7^6!`.
  - Despite `2.13 billion` non-local multi-blocker moves across 256 active basins reaching down to `min_cur = 819..967` and refilling greedily, not a single basin reached `1,110` (let alone `1,198`).

---

## 3. Track 3B Results: `6.84e+08`-Move Cold Non-`H_705` 5D Core Strike

- **Cold Seed Bank (`run_cold_cores.py`):**
  - Generated `64` verified zero-edge $(I_0, I_1, X)$ 5D triples completely disjoint from `baseR5` and `H_705`: `24` from cold random maximal 5D independent sets (with `18..44` drops between `I_0` and `I_1`) and `40` from crossed non-`baseR5` 367-crystals (`WIT_CAL5`, `C367_B`) with `10..25` random drops.
- **Joint Asymmetric BPZ RTX 4090 Engine (`joint_asym_bpz`, `180.10s`, `R = 512`, `668` epochs, `6.84e+08` moves):**
  - **Best Verified Winner:** **`rate = 3.2578659668`** (`B = 367, N = 255, A = 0, D = 0, O = 0, H = 0, V = 0, F = 0`, exact CPU check: `ok_indep = true`, `verified_info = "id:S3b_30_60_45_C2_id(d=270)=3.2578659668"`, `diff = 4.84e-13`, `beats_wave25 = false`).
  - Notice `367^{1/5} = 3.2578659668`: without `baseR5`'s coherent Shared-$S_1$ cavity alignment (`|Stab| = 40`), two randomly or coarsely coupled `367`-crystals lose all boundary/shared ports (`A = D = 0`) and immediately lock onto the pure $d=5$ baseline `B = 367` (`3.257866 < 3.258839`).

---

## 4. Verdict
- **Stage 8 Door 3 (`LB`) Closures Added to Wall 18:**
  1. $d=6$ non-slab/twisted crystal perturbations around `Pow6Lower.lean` (`2.13e+09` GPU moves) remain pinned at `1,109 << 1,198`.
  2. Cold non-`H_705` / unaligned `(WIT_CAL5, C367_B)` 5D core pairs (`6.84e+08` GPU moves) lack shared-port coherence and collapse directly to `367^{1/5} = 3.2578659668`.
- **What Remains Open Under `LB`:** Only an **explicit algebraic or group-theoretic construction** for $d \ge 6$ (`>= 1,198` at $d=6$, `>= 3,904` at $d=7$), OR a deliberately co-designed $d=5$ triple $(B, N, A)$ outside `H_705` engineered algebraically to share large non-bipartite ports rather than random maximal sets.
