# Stage 13 Stage 3 Gate 2 Report (`H-C1` Shifted Co-Packing & Exact König/CP-SAT MIS Pruning)

**Directory:** `/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/`  
**Kill-Switch 2 Verdict:** **`PRUNE G310/G28 & STOP`** (`G310` winner `M_pruned = 103,586 < 135,093`; `G28` winner `M_pruned = 9,702 < 12,721`; Wave26 threshold `3.258840066218353`). No `Wall 24` `S1-A1/A2` fallback pursued.

---

## 1. Setup & Canonical `R`-Basis Flavor Parameterization

### `G310` (`d = 10`, `k = 3`, `L_sz = 343`, `N = 7^7 = 823,543`, `K_corr_min = 398`)
- Canonical RREF generator matrix over $\mathbb{F}_7$ (`[I_3 | R_np]`, pivots `[0, 1, 2]`):
  $$R_{G310} = \begin{pmatrix} 1 & 0 & 0 & 6 & 1 & 4 & 0 & 2 & 4 & 5 \\ 0 & 1 & 0 & 1 & 2 & 6 & 3 & 2 & 3 & 4 \\ 0 & 0 & 1 & 0 & 4 & 5 & 6 & 2 & 2 & 0 \end{pmatrix}$$
- Local vertices `idx in 0..342` correspond lexicographically to `(u0, u1, u2) in {0..6}^3` (`idx = 49*u0 + 7*u1 + u2`).
- Base point: `base = (u0*R[0] + u1*R[1] + u2*R[2]) mod 7`.
- Exact `0`-leak `R`-basis shared-$\alpha$ linear forms:
  - `t05 = (u1 + 5*u2) mod 7` on axis pair `(0, 5)` with multipliers `(1, 2)`
  - `t18 = (u0 + 2*u2) mod 7` on axis pair `(1, 8)` with multipliers `(1, 1)`
  - `pi = [0, 3, 6, 1, 5, 4, 2]` (`|pi(x)-pi(y)|_7 >= 2` iff `x != y`)
- Five `0`-intra-edge flavors (`f0..f4`):
  - `f0 = rig`: `base`
  - `f1 = bin05`: `base + b05*(e_0 + 2*e_5) mod 7`, `b05 = 1_{t05 == 0}`
  - `f2 = bin18`: `base + b18*(e_1 + e_8) mod 7`, `b18 = 1_{t18 == 0}`
  - `f3 = pi05`: `base + pi[t05]*(e_0 + 2*e_5) mod 7`
  - `f4 = pi18`: `base + pi[t18]*(e_1 + e_8) mod 7`
- Coset ID `cid in [0, 823542]` decodes base-7 big-endian into 7 digits `c[0..6]` added at non-pivot coordinates `[3..9]`; full vertex point is `(flavor_pt[local_idx] + [0,0,0, c0..c6]) mod 7` excluding `deleted_local`.

### `G28` (`d = 8`, `k = 2`, `L_sz = 49`, `N = 7^6 = 117,649`, `K_corr_min = 263`)
- Canonical RREF generator matrix over $\mathbb{F}_7$ (`[I_2 | R_np]`, pivots `[0, 1]`):
  $$R_{G28} = \begin{pmatrix} 1 & 0 & 4 & 2 & 1 & 2 & 5 & 2 \\ 0 & 1 & 5 & 3 & 1 & 5 & 3 & 1 \end{pmatrix}$$
- Local vertices `idx in 0..48` correspond to `(u0, u1) in {0..6}^2` (`idx = 7*u0 + u1`), `t = (u0 + u1) mod 7`:
  - `f0 = rig`, `f1 = bin_c0` (`+(t==0)*e_0`), `f2 = bin_c1` (`+(t==0)*e_1`), `f3 = pi_c0` (`+pi[t]*e_0`), `f4 = pi_c1` (`+pi[t]*e_1`).
- Coset ID `cid in [0, 117648]` decodes base-7 big-endian into `[c0..c5]` at non-pivot coordinates `[2..7]`.

---

## 2. Upfront Table & Flavor Verification (`gate2_gpu.log`)

- **`G310` (`d = 10`) flavors `f0..f4`:** all 5 verified with `intra_edges = 0`, `max1D_dev = 0.000000`, `max2D_dev = 0.000000`.
- **`G28` (`d = 8`) flavors `f0..f4`:** all 5 verified with `intra_edges = 0`, `max1D_dev = 0.000000`, and `max2D_dev = [0.000000, 0.020408, 0.020408, 0.061224, 0.061224]`.
- **Exact bipartite minimum vertex cover (`vc`) tables:** `All 15 ordered-table / 150 brute-force vc checks PASSED!` for both `d = 10` (`N = 823,543`, `5 x 5` packed `uint4`) and `d = 8` (`N = 117,649`).

---

## 3. GPU Search + CPU LNS / Exact König MIS Results

- **GPU Search (`g310_gate2_hc1_gpu.cu`, `R = 64` replicas, RTX 4090):**
  - `G310-HC1` (`276.77s`, `3,032,387` moves): `best_Score = 103,586 (K = 302, sum_vc = 0)`, `corr_Score = 75,803 (K = 407, sum_vc = 63,798)`.
  - `G28-HC1` (`55.20s`, `5,091,204` moves): `best_Score = 9,702 (K = 198, sum_vc = 0)`, `corr_Score = 8,036 (K = 263, sum_vc = 4,851)`.
- **CPU `30s` CP-SAT `H-C1` LNS (`gate2_mis_and_verify.py`, `31.71s`):** `best_Score = 103,586 (K = 302, sum_vc = 0)` — zero improvement over the Gate 1 `K = 302` rigid packing even with all 5 flavors unlocked.
- **Exact MIS Pruning + Independent 0-Edge Verification + `rfftn` Spectral Audit (`cpu_mis_verify_sec = 62.76s`):**

| Candidate | `d` | `K_raw` | `M_raw` | `flav_hist [f0..f4]` | Edges (`bip / nonbip`) | `coll_pairs` | `d_cos` | `d_v` | `M_pruned` | `rate = M^{1/d}` | `maxF/M` | `effMult` | `1D+2D AC%` | `012-leak%` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`G310_best_LNS`** | 10 | 302 | 103,586 | `[302, 0, 0, 0, 0]` | `0` (`0 / 0`) | 0 | 0.000 | 0.0000 | **103,586** | **3.173439** | 0.730826 | 4.529401 | `1.89e-16%` | 1.595766% |
| `G310_corr_398` | 10 | 407 | 139,601 | `[407, 0, 0, 0, 0]` | `63,798` (`63,798 / 0`) | 186 | 0.914 | 0.9140 | 75,803 | 3.075875 | 0.718636 | 4.537606 | `7.64e-17%` | 2.317972% |
| **`G28_best`** | 8 | 198 | 9,702 | `[198, 0, 0, 0, 0]` | `0` (`0 / 0`) | 0 | 0.000 | 0.0000 | **9,702** | **3.150342** | 0.728218 | 4.520169 | `1.40e-15%` | 2.859970% |
| `G28_corr_263` | 8 | 263 | 12,887 | `[167, 60, 36, 0, 0]` | `4,851` (`4,851 / 0`) | 118 | 0.897 | 0.7529 | 8,036 | 3.077018 | 0.595846 | 4.493880 | `0.002390%` | 3.998741% |

*(Every pruned witness passed independent spatial `find_all_edges_spatial == 0` and exact uniqueness assertions in `gate2_mis_and_verify.py`.)*

---

## 4. Structural Findings & Pruning Verdict

1. **`G310` Rigid Bottleneck Unbreakable via `H-C1` Shifts:** Forcing `K >= 398` cosets (`M_raw >= 136,514`) on `G310` produces `186` colliding coset pairs (`63,798` isolated matching edges at `d_cos = d_v = 0.9140`), collapsing `M_pruned` to `75,803 << 135,093`. Even with zero-leak shift flavors `f1..f4` available in both GPU (`276.77s`) and CPU CP-SAT LNS (`31.71s`), neither `Score(S)` nor `M_pruned` beats Gate 1's rigid `K = 302` (`103,586`, `rate = 3.173439`).
2. **`G28` Corridor Diagnostic Confirms Shift Mechanism & Structural Ceiling:** In `G28_corr_263`, the solver genuinely exploited mixed shift flavors (`[167, 60, 36, 0, 0]`) and lowered vertex conflict degree from `d_cos = 0.897` to `d_v = 0.7529` (`4,851` edges across `118` colliding pairs instead of `118 * 49 = 5,782`) while reducing `maxF/M` to `0.595846`; however, `M_pruned = 8,036` remains far below rigid `G28_best` (`9,702`, `rate = 3.150342`) and `Wave26` (`12,721`, `rate = 3.258840`).
3. **Verdict (`Kill-Switch 2`):** **`PRUNE G310/G28 & STOP`**. Both `G310` and `G28` linear-quotient coset families fail cleanly and permanently to reach `3.258840`.

---

## 5. Retained Files

- [g310_gate2_hc1_gpu.cu](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/g310_gate2_hc1_gpu.cu)
- [gate2_mis_and_verify.py](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/gate2_mis_and_verify.py)
- [best_g310_hc1_cosets.json](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/best_g310_hc1_cosets.json)
- [best_g28_hc1_cosets.json](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/best_g28_hc1_cosets.json)
- [gate2_summary.json](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/gate2_summary.json)
- [gate2_gpu.log](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/gate2_gpu.log)
- [gate2_cpu.log](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/gate2_cpu.log)
- [GATE2_REPORT.md](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1/GATE2_REPORT.md)
