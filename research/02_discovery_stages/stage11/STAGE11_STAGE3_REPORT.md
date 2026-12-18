# Stage 11 Stage 3 Report — Door `LB` Execution & Verification

**Date:** 2026-12-06  
**Scope:** Full sequential execution and exact zero-float verification of all 5 ranked Stage 11 Stage 3 `Door LB` experiments (`S1-A1`, `S1-A2`, `S1-B*`, GPU `Rank #1B`, GPU `Rank #2` $d=6,7$), adhering to Stage 3 kill-switches (`UB-1` and `UB-2` compute remain parked per [STAGE11_CONVERGENCE_MEMO.md](file:///home/callard/shannon/research/02_discovery_stages/stage11/STAGE11_CONVERGENCE_MEMO.md)).  
**Ground Truth Targets:**  
- Asymptotic corridor lower bound ([Wave26Lower.lean](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean)): $D = 340$, `M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441`, rate **`3.258840066218353`**.  
- Finite powers: $\alpha(C_7^{\boxtimes 6}) \ge 1,109$ ([Pow6Lower.lean](file:///home/callard/shannon/ShannonC7/Pow6Lower.lean)), $\alpha(C_7^{\boxtimes 7}) \ge 3,686$ ([witness_k7_3686.json](file:///home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json)).

---

## 1. Executive Summary & Kill-Switch Verdict

| Rank | Experiment | Method & Hardware | Best Verified Result | Baseline Target | Beats Baseline? | Kill-Switch Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **#1** | `S1-A1` Asymmetric `{B,N,A,D,H,V}` Codes | Multiplicative 1D LP + OR-Tools 16-worker CP-SAT (`q=3..6`, `D=170..450`) | `3.258840066218353` (`449` words at `D=340`, `diff = 0`) | `3.258840066218353` (`M340_W26`) | **No** | Pruned into **Wall 24** |
| **#2** | `S1-A2` Exact `Sep18` / `hetGao` Decomposition | 18-block LP (`3.260705`) + Lovász $\vartheta$ (`3.258946`) + `q=2,3` Code & 5-clique `Subst(18^3 -> 6)` | `3.258840066218353` (`816` block-letter pairs, `3` FW iters) | `3.258840066218353` (`M340_W26`) | **No** | Pruned into **Wall 24** |
| **#3** | `S1-B*` Optimal `J_d` & Two-Sided $N/B > 1/2$ `hetGao` | `6^3=216` CP-SAT on `J_{20..45}` + `4^6=4,096` sweep + `13,824` `S3b -> C2` chains | `3.258840066218353` (`combo=(0,0,0,0,0,0)` & `W26` triple) | `3.258840066218353` (`M340_W26`) | **No** | Pruned into **Wall 24** |
| **#4** | `LB Rank #1B` Asymmetric Joint `(I_0, I_1, X)` | RTX 4090 `1.201e9` moves (`XOR+POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$, `k<=6`) + 9950X `U_X` CP-SAT (`19` masks) | `3.258819792881694` (`baseR5` `(359,322,26,19,8,8)`, `D=270`) | `3.258840066218353` (`s2a` ref: `3.258819792881694`) | **No** | Pruned into **Wall 24** |
| **#5a** | `LB Rank #2` Uncropped $d=6$ $\pm 3$ `Cl(0,6)` | RTX 4090 `6.002e8` moves (`108.93s`, `5.51e6` m/s), unconstrained `k<=8` ruin & refill | **`1,109`** (`0` edges, `min_cur=740..762`) | `1,109` (need `>= 1,198`) | **No** | Kill-Switch #5a pruned (<`5e9`) |
| **#5b** | `LB Rank #2` Uncropped $d=7$ $\pm 3$ `Cl(0,6)` | RTX 4090 `1.563e8` moves (`180.02s`, `8.68e5` m/s), L2-resident `uint8_t cnt <= 128`, `k<=8` | **`3,686`** (`0` edges, `min_cur=2,232..2,334`) | `3,686` (need `>= 3,904`) | **No** | Kill-Switch #5b pruned (<`5e9`) |

> **Milestone Verdict:** **NO Lean 4 Wave 27 PR is triggered.** Wave 26 (`3.258840066218353`) and finite benchmarks (`d=6: 1,109`, `d=7: 3,686`) remain unbroken across all 5 Stage 11 Stage 3 mechanisms, sealing **Wall 24**.

---

## 2. Detailed Experiment Logs & Findings

### Experiment 1 (`S1-A1`): Asymmetric `{B, N, A, D, H, V}` Codes over Wave 26 Building Blocks
- **Artifacts:** [exp1_s1a1_asym_code.py](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp1_s1a1_asym_code.py), [exp1_s1a1.json](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp1_s1a1.json), [exp1_s1a1.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp1_s1a1.log).
- Exact multiplicative 1D clique-LP upper bounds (`0.002s`) give `3.260705003225` for `(R40, R75, R55)` combinations and `3.260235852192` for `R75^q`.
- CP-SAT results over the exact `6^q` clique formulation of $G_{\mathrm{conf}}^{\boxtimes q}$:
  - `q3_R40_R75_R55` (`D=170`): **`OPTIMAL`**, `21` words, exact rate `3.258831988222408` (`dual_ub = 3.258831988222`, `0.6s`).
  - `q4` runs (`D=245..300`, 4 slot tuples): `FEASIBLE`, best `q4_R75_all` (`47` words, `3.258823665953330`, `dual_ub = 3.259055435462`), vs `3.258760008979301` (`q4_R40_R75_R55_R75`), `3.258814651886734` (`q4_R75_R75_R55_R55`), `3.258765489489275` (`q4_R40_R75_R55_R75s`).
  - `q5` runs (`D=300, 375`): `FEASIBLE`, `q5_R40_R75_R55_R75_R55` (`99` words, `3.258762113016748`), `q5_R75_all` (`82` words, `3.258793592431511`).
  - `q6_W26_d340` (`D=340`): `FEASIBLE`, `449` words (warm-started with Wave 26 unfolded `S3b -> C2` Code), exact cardinality matches `M340_W26` bit-for-bit (`diff = 0`, `rate = 3.258840066218353`, `dual_ub = 3.264900445937`, `122.6s`).
  - `q6_W26_halfsig_d340` (`64` words, `3.258634455709746`) and `q6_R75_all_d450` (`64` words, `3.258709738045358`) remained below `W26`.

### Experiment 2 (`S1-A2`): Exact `Sep18` / `hetGao` 18-Block Decomposition & `Subst(18^3 -> 6)`
- **Artifacts:** [exp2_s1a2_sep10plus.py](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp2_s1a2_sep10plus.py), [exp2_s1a2.json](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp2_s1a2.json), [exp2_s1a2.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp2_s1a2.log).
- Verified all 18 block weights `(B0..B4, N0, NH, NV, A0, AH, D0, DV, OL, OR, HL, HR, VL, VR)` against [Wave26Lower.lean](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) `R40_w26_w`, `R55_w26_w`, and `R75_w26_w` bit-for-bit (`|E_conf^{(18)}| = 29 / 153`, `124` universal separable pairs, `K = 21` maximal cliques).
- `Sep18` `D=340` product ceilings: clique LP = `1.344686 * 367^{68}` (`3.260705003225`), Lovász $\vartheta$ (CLARABEL) = `1.119244 * 367^{68}` (`3.258945587290`). Component $\vartheta$ multipliers: `R40 = 1.014046`, `R55 = 1.018511`, `R75 = 1.024328`.
- Exact `Sep18` Codes: `q2` `OPTIMAL` (`53` words: `D=115` `3.258787539226396`, `D=130` `3.258802980162807`, `D=150` `3.258816632553953`) and `q3_R40_R75_R55_d170` (`FEASIBLE`, `371` words, `3.258733557830276`).
- Exact **multi-label `Subst(18^3 -> 6)` -> `C2_s3b`** (`SUBST_CLIQUES6 = [('B','H'),('B','V'),('N','A','D'),('N','A','H'),('N','D','V')]`, `46,305` cliques): reproduced exact `M340_W26` (`3.258840066218353`), and all 3 Frank-Wolfe CP-SAT iterations (`816` active block-letter pairs) stayed locked at `3.258840066218353`.

### Experiment 3 (`S1-B*`): Optimizing `J_{20..45}` & Two-Sided $N/B > 1/2$ `hetGao` Chains
- **Artifacts:** [exp3_s1b_hetgao_chains.py](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp3_s1b_hetgao_chains.py), [exp3_s1b.json](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp3_s1b.json), [exp3_s1b.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp3_s1b.log).
- Exhaustive CP-SAT optimization over all `6^3 = 216` 3-letter Codes on `J_{20..45}` confirmed `C21List` already attains the **exact maximum total weight** (`ratio = 1.000000` at every `d in {20, 25, 30, 35, 40, 45}`).
- Re-running the Wave 26 tree confirmed `C21_baseline` (`3.258840066218353`) strictly beats `OPT_tot` (`3.258840053185146`), `OPT_out` (`3.258823003909633`), and `OPT_in` (`3.258758724490134`), and all `4^6 = 4,096` per-node combinations (`best = (0,0,0,0,0,0)`).
- Across `69` unique two-sided `hetGao` realizations (`37` with $N/B > 1/2$) and `13,824` `S3b -> C2` triples (`elapsed = 8.54s`), Wave 26 `('R40_w26', 'R75_w26', 'R55_w26')` remained the unique maximum (`3.258840066218353`).

### Experiment 4 (`LB Rank #1B`): RTX 4090 Asymmetric `(I_0, I_1, X)` + 9950X `U_X` CP-SAT
- **Artifacts:** [exp4_rank1b_seed_gen.py](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp4_rank1b_seed_gen.py), [exp4_rank1b_asym_gpu.cu](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp4_rank1b_asym_gpu.cu), [exp4_rank1b_cpsat.py](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp4_rank1b_cpsat.py), [exp4_rank1b.json](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp4_rank1b.json), [exp4_rank1b_gpu.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp4_rank1b_gpu.log), [exp4_rank1b_cpsat.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp4_rank1b_cpsat.log).
- Note on exact Wave 26 `baseR5.npz`: `base_{I0,I1,X}.txt` represented an earlier `(364, 349, 3, 15, 3, 3)` triple (`3.2581841`), whereas `baseR5.npz`'s `(B|H, B|V, X)` recovers the exact Wave 25/26 `baseR5` core `(359, 322, 19, 26, 8, 8, 0)` (`3.258819792881694` under `s2a -> S3b -> C2(30,60,45)`).
- RTX 4090 (`R = 512`, `180.091s`, `1,201,152,000` moves, `~6.67e6` moves/s) using bit-sliced ternary `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ across 64 harmonic bitplanes and `k <= 6` superfluid blocker removal exported `56` zero-float verified distinct `F = 0` masks (including asymmetric candidates such as `(364, 349, 3, 15, 3, 3)` and `(360, 327, 14, 25, 7, 7)`).
- 9950X exact 16-worker CP-SAT over the `16,807` 32-vertex box-cliques on `U_X = Z_7^5 \ (N[H] \cap N[V])` evaluated the top `19` diverse masks (`240s` cap): best remained `(359, 322, 26, 19, 8, 8)` (`baseR5` $\sigma$-dual) at `3.258819792881694` (`< 3.258840066218353`, `beats_w26 = false`).

### Experiment 5 (`LB Rank #2`): Uncropped $d=6$ & $d=7$ $\pm 3$ `Cl(0,6)` Superfluid GPU Strike
- **Artifacts:** [exp5_seed_gen.py](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp5_seed_gen.py), [exp5_rank2_d6d7_gpu.cu](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp5_rank2_d6d7_gpu.cu), [exp5_rank2.json](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp5_rank2.json), [exp5_d6.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp5_d6.log), [exp5_d7.log](file:///home/callard/shannon/research/02_discovery_stages/stage11/stage3/exp5_d7.log).
- Extracted and verified `0`-edge base witnesses for $d=6$ (`1,109`, `Pow6Lower.lean`) -> `64` seeds (`1,078..1,109`) and $d=7$ (`3,686`, `witness_k7_3686.json`) -> `32` seeds (`3,567..3,686`), 50% warm automorphisms and 50% $\pm 3$ `Cl(0,6)` skew-bivector trough melts (`5%..15%`) + greedy refills.
- Using L2-resident conflict counts `uint8_t cnt <= 2^d` (`d=6: <= 64`, `d=7: <= 128`), `free_bits` + `sh_freed` O(1) scans, unconstrained `k <= 8` ruin-and-refill, and 64 $(\pm 3)$-Hoffman / `Cl(0,6)`-bivector bitplanes scored via `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$:
  - **`d=6` (`R = 256`):** `600,192,000` moves in `108.93s` (`5.51e6` moves/s, melting down to `min_cur = 740..762`) -> verified `best_card = 1,109` (`0` edges). Pruned by Kill-Switch #5a.
  - **`d=7` (`R = 64`, `NV = 823,543`, `DEG = 2,187`):** `156,288,000` moves in `180.023s` (`8.68e5` moves/s, melting down to `min_cur = 2,232..2,334`) -> verified `best_card = 3,686` (`0` edges). Pruned by Kill-Switch #5b.

---

## 3. Updated Research Frontier After Wall 24

All computable local/combinatorial `LB` doors explored in Stage 11 Stage 3 (`S1-A1`, `S1-A2`, `S1-B*`, GPU `Rank #1B`, GPU `Rank #2` $d=6,7$) are now closed into **Wall 24**. Along with parked `UB-1` and `UB-2` compute (**Wall 23**), advancing $\Theta(C_7)$ from here requires a **genuinely new algebraic or analytic construction** (non-`baseR5` explicit $d \ge 6$ construction breaking `1,109`/`3,686`, or a non-quadratic $\eta_0 > 0$ `UB-1` separator / non-matrix `[GAP-UB2]` functional passing `M1–M4` & `W32.3` on paper before running compute).
