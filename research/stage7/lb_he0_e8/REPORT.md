# Stage 7 Priority #3 Report: RTX 4090 `HE0_2541` Coupled GPU Backup (`lb_he0_e8`)

**Verdict:** **Negative (`no breakthrough`).** Across **`7.65e+09`** (`7.65 billion`) warp-parallel bit-sliced `N_H[x] x N_H[y]` swap + immediate `N_H[bx] x N_H[by]` greedy free-refill moves on RTX 4090 (`300.03s`, `512` replicas, `7,473` epochs), `HE0 x HE0` (`2541 x 2541`, 10D cap `theta^2 = 143,003`) did not exceed `134,689` (`0` edges verified on CPU).

## Structural Gate & Non-Product Coupled Seeds (`check_he0_gate.py`)
1. **3,840-symmetry FFT embedding scan (`2.29s`):**
   - Full `baseR5`'s `I_0` (`B|H`): **`0`** complete 367-vertex embeddings in `HE0`; maximum overlap is `365 / 367` (`perm=(0,2,4,1,3)`, `signs=(1,-1,1,1,-1)`, `shift=(0,2,0,0,2)`), giving partial `C2_S3B` seed **`129,419`**, which greedy 10D completion extends to **`132,435`** (`+3,016` coupled pairs).
   - `base_X.txt` (`ref367`): **`7`** exact translates `[0, 2401, 4802, 7203, 9604, 12005, 14406]` along coordinate `0` lie completely inside `HE0` (since `HE0 = C_7 x K_4`). Neither `CRYSTAL367_tid6` (`max=344`) nor `WIT_CAL5` (`max=343`) embeds completely.
2. **16-seed bank (`he0_problem.bin`, all CPU-verified `0` edges):**
   - Seed 0: greedy-completed non-product `C2_S3B` (`132,435`).
   - Seeds 1–4: asymmetric `(ref_0 x ref_k)` products across the `7` `s_0`-translates (`134,689`).
   - Seeds 5–15: interleaved multi-translate coupled fiber splits (`114,856..116,452`).

## 300s RTX 4090 GPU Run & Audit (`he0_coupled_gpu.cu`, `he0_backup.log`)
- **Pre-launch 5s calibration:** Caught and fixed a subtle warp-divergence bug in `rot_r` (broadcasting via `__shared__ sh_rot`), then verified `cal1_best.bin` = `134,689` with `0` CPU edges.
- **300s production run:** `7,473` epochs, `7.65e+09` moves (`~2.55e7` moves/s); interleaved coupled seeds climbed from `114,875` to `120,560`, and the global best stayed **`134,689`** (`run_he0_best.bin` verified `0` edges on CPU). Together with Stage 6's `1.16e10` Cartesian-seeded moves and Priority #1's `H_705` ceiling, `HE0_2541` fails to support `baseR5`'s `B/H/V/N/A/D` `C2_S3B` separation pattern (`max 6,301` without permutation, `129,419 -> 132,435` with best permutation) and jams at `367^2 = 134,689`.
