# Team `Beta-F1c-C72xK1-Killshot` — Chunk 13 Report

**Reference parameters (`chunk6/beta_f1c_k4_exact/script.py` / `CLARABEL`):**
- `VARTHETA_C7 = 3.3176672074`, `THETA_LB_C23 = 3.2588407547`, `r_0 = 0.30685758380295836`, `1/r_0 = 3.2588407547`
- `r_0^2 = 0.0941615767`, `r_0^-2 = 10.6200430607`, `9/r_0^2 = 95.5803875831`, `r_0^-3 = 34.6090291567`
- `H_1 = Cbar_9`, `H̄_1 = C_9` (`ϑ(C_9) = 4.36008957`, `ϑ(H_1) = 2.06417777`), `K_1 = H_1 ⊠ C_9` (`81` verts, `α = Θ = ϑ = 9`)

**Deliverables (strictly inside `chunk13/beta_f1c_c72xk1/`, zero compiled binaries, zero `__pycache__`, zero `* 2.*` files):**
- [script.py](script.py) (`95.650 s` full reproducible run; `py_compile` clean with `-B -W error`; `--verify-only` passed in `0.012 s`)
- [results.json](results.json) (`87,577` bytes, strict RFC 8259 JSON, `allow_nan=False`, full witness vertex lists, full IEEE-754 `y*` dual vectors, all `CLARABEL` certification residuals)
- C++ sources (all binaries built in `mktemp -d` and deleted): [exact_c72_h1_partition.cpp](exact_c72_h1_partition.cpp), [c72_k1_and_c73_h1_hunt.cpp](c72_k1_and_c73_h1_hunt.cpp), [tabu_ils_c72k1_c73h1.cpp](tabu_ils_c72k1_c73h1.cpp)
- Raw JSON receipts: `exact_c72_h1_partition_out.json`, `c72_k1_and_c73_h1_out.json`, `tabu_ils_out.json`

---

## Executive Summary

| Goal | Target | Exact Verdict | Headline Result |
|---|---|---|---|
| **A** | Exact `α(C_7^2 ⊠ H_1) ∈ {21, 22}` (`441` verts) | **`α(C_7^2 ⊠ H_1) = 21` EXACT** | **Proved by 3 independent exact methods:** Python `10`-IS pattern decomposition (`6.053 s`), C++ direct 4-fiber partition (`0.650 s`, `SELFTEST_21` passed in `0.046 s`), and pure-graph `HiGHS` MILP with `K_16` clique cuts (`P0..P4`, no time limit; see table below). |
| **A (Cor.)** | `D_dyn^(2)(K_1)` survival of `u = (1/9)1_81` & `e_v` | **`SURVIVES_EXACTLY`** | Hamiltonian `C_9` cycle bound gives **`α(C_7^2 ⊠ K_1) ≤ ⌊9·21/2⌋ = 94 < 95.580388 = 9/r_0^2`** ⇒ `max r_0^2 m(I)^T u ≤ 0.983465 < 1` (slack `0.016535`), `max r_0^2 m(I)^T e_v ≤ 10 r_0^2 = 0.941616 < 1`. Therefore **`h_{D_dyn^(2)(K_1)}(1_81) = φ_{D_dyn^(2)(K_1)}(K_1) = 9.0` EXACT**. |
| **B** | `α(C_7^2 ⊠ C_9)` (`441` verts, `H̄_1 = C_9`) | **`α(C_7^2 ⊠ C_9) = 44` EXACT** | Verified `44`-IS (`0` edges, `m=[6,4,6,4,6,4,5,5,4]`, `h_{TH(Cbar_9)} = 10.16949231`, `r_0^2 h = 0.95757543`). `45`-IS (forced `m=[5]*9`) ruled out in `0.909 s` by exact bidirectional `9`-walk search over `60,760` `5`-subsets of `10`-ISs (`7`-cycle `False`, `8`-cycle `True`, bonus `11`-cycle `False`). |
| **B** | `α(C_7^2 ⊠ K_1)` (`3,969` verts) & non-uniform `D_dyn^(2)(K_1)` | **`90 ≤ α ≤ 94` (no `k=2` cut found)** | `11/11` witnesses verified `0` edges; `Z_3` quotients (`d=1,2`) and `skew_c9_01` hit `90`; `skew_h1_08` (`|I|=88`, supported on `a ∈ {0,8}`) achieved `h_{TH(K1bar)} = 10.20045557` (`r_0^2 h = 0.96049098 < 1`). `0/11` cut off `u81`, `y_dyn_1`, or `z_cb7`. |
| **B** | `C_7^2 ⊠ Cbar_7` (`343` verts) & `C_7^3 ⊠ H_1` (`3,087` verts) | **`α(C_7^2 ⊠ Cbar_7) ≤ 22` exact; `67 ≤ α(C_7^3 ⊠ H_1) ≤ 73`** | Ruled out `23`-IS of `C_7^2 ⊠ Cbar_7` (`12,600` partitions) and certified all `20` `D_7` classes at `sum=22` (`max h_D = 10.517682 < 10.620043`, `0` beat `F1c`). On `C_7^3 ⊠ H_1`, broke trivial `66` with **`|I|=67`** (`h_{TH(C_9)} = 32.62303370`, `r_0^3 h = 0.94261626`); `α(C_7^2 ⊠ H_1)=21` sharpens UB `74 → 73` (`polytope max = 35.45101729 > 34.609029`). |

---

## 1. Goal A — Exact Proof of `α(C_7^2 ⊠ H_1) = 21` & `k=2` Survival of `u = (1/9)1_81`

### Exact 4-Clique Fiber System
In `H_1 = Cbar_9`, every `Q_q = {q, q+2, q+4, q+6} (mod 9)` is a `K_4` clique, so for any IS `I ⊂ C_7^2 ⊠ H_1` with fiber sizes `m_0..m_8`:
$$S_q := m_q + m_{q+2} + m_{q+4} + m_{q+6} \le \alpha(C_7^2) = 10 \qquad (\forall q \in \mathbb{Z}_9).$$
If `∑ m_h = 22`, then `s_q := 10 - S_q ≥ 0` satisfies `∑ s_q = 2`, and `m_q - m_{q-1} = S_q - S_{q+2} = s_{q+2} - s_q` uniquely determines `m` from `s`. Up to `D_9` symmetry there are **exact 5 profiles (`P0..P4`)**.

By row-by-row DP (cross-checked against clique-cover branch-and-bound), `C_7^2` has exact **`980`** `10`-ISs (`200` containing `(0,0)`), splitting into **3** `Aut(C_7^2)` orbits of sizes **`[392, 392, 196]`**.

### Three Independent Exact Proofs (`0` solutions for `P0..P4`)

| Profile | `m` | `S` | `q_fixed` | C++ 4-Fiber Partitions (`0.650 s`) | C++ Nodes | Python `10`-IS Pattern (`6.053 s`) | Pure-Graph `HiGHS` MILP (`K_16` cuts) |
|---|---|---|---:|---:|---:|---:|---|
| `SELFTEST_21` | `[3,2,1,1,3,3,2,3,3]` | `[9,9,9,10,10,10,8,10,9]` | `3` | `5,851` (**`FOUND`, `0.046 s`**) | `1,418,639` | — | **`Optimal` (`3.346 s`)** |
| **`P0`** | `[2,2,2,2,2,2,2,4,4]` | `[8,10,10,10,10,10,10,10,10]` | `1` | `56,700` (`0.093 s`) | `1,838,117` | `108,122` nodes (`NO`) | **`Infeasible` (`65.314 s`)** |
| **`P1`** | `[3,2,2,2,2,2,2,3,4]` | `[9,9,10,10,10,10,10,10,10]` | `2` | `56,700` (`0.167 s`) | `7,095,637` | `61,079` nodes (`NO`) | **`Infeasible` (`338.446 s`)** |
| **`P2`** | `[3,3,2,2,2,2,2,3,3]` | `[9,10,9,10,10,10,10,10,10]` | `3` | `75,600` (`0.135 s`) | `3,291,054` | `113,765` nodes (`NO`) | **`Infeasible` (`179.096 s`)** |
| **`P3`** | `[2,3,3,2,2,2,2,3,3]` | `[9,10,10,9,10,10,10,10,10]` | `1` | `75,600` (`0.156 s`) | `3,861,645` | `41,842` nodes (`NO`) | **`Infeasible` (`344.377 s`)** |
| **`P4`** | `[2,2,3,3,2,2,2,3,3]` | `[9,10,10,10,9,10,10,10,10]` | `1` | `75,600` (`0.099 s`) | `2,480,265` | `77,047` nodes (`NO`) | **`Infeasible` (`268.551 s`)** |

*(Exact partition counts match `3 × 10!/(2!2!2!4!) = 56,700` and `3 × 10!/(3!3!2!2!) = 75,600` with zero skipped partitions. Pure-graph `HiGHS` MILP total proof time: `1,199.168 s`, zero `time_limit` cap, `HiGHS Status 8: Infeasible` on all 5 classes `P0..P4`.)*

### Immediate Exact Corollaries
1. **Hamiltonian `C_9` cycle bound (`C_7^2 ⊠ K_1`):** Partitioning any `I ∈ IS(C_7^2 ⊠ K_1)` by `b ∈ Z_9` into `G_0..G_8`, every pair `{b, b+1}` is an edge of `C_9`, so `|G_b| + |G_{b+1}| ≤ α(C_7^2 ⊠ H_1) = 21`. Summing gives `2|I| ≤ 9·21 = 189 ⇒` **`α(C_7^2 ⊠ K_1) ≤ 94 < 95.580388 = 9/r_0^2`**.
2. **`u = (1/9)1_81` and all `81` `e_v` survive `D_dyn^(2)(K_1)` unconditionally:**
   - `r_0^2 m(I)^T u ≤ (94/9) r_0^2 = 0.9834653570 < 1` (slack `0.0165346430`).
   - `r_0^2 m(I)^T e_v ≤ 10 r_0^2 = 0.9416157674 < 1` (slack `0.0583842326`).
   - Hence **`h_{D_dyn^(2)(K_1)}(1_81) = φ_{D_dyn^(2)(K_1)}(K_1) = 9.0` EXACT**.
3. **No `TH(C_9) ⊗ e_b` slice cut at `k=2`:** Even on the relaxed integer polytope `{m ≥ 0, ∑ m ≤ 21, S_q ≤ 10, K_3 ≤ 10}`, `max h_{TH(C_9)}(m) = 10.34362071` (`m=[1,1,1,7,7,1,1,1,1]`), giving `r_0^2 h = 0.97397163 < 1`.
4. **Sharpened `C_7^3 ⊠ H_1` upper bound:** Consecutive `C_7` slices give `2|I| ≤ 7·21 = 147 ⇒` **`α(C_7^3 ⊠ H_1) ≤ 73`** (sharpening `4`-clique UB `74` and beating `ϑ = 75.38`).

---

## 2. Goal B — `C_7^2 ⊠ C_9`, `C_7^2 ⊠ K_1`, `C_7^2 ⊠ Cbar_7`, and `C_7^3 ⊠ H_1`

### `C_7^2 ⊠ C_9` (`441` verts, `H̄_1 = C_9`) — Exact `α = 44`
- **Verified `44`-IS (`0` edges):** `m = [6,4,6,4,6,4,5,5,4]`, `h_{TH(Cbar_9)}(m) = 10.16949231`, `r_0^2 h = 0.95757543 < 1` (`optimal`).
- **Exact `45`-IS impossibility (`0.909 s`):** `m_b + m_{b+1} ≤ 10` forces `m = [5]*9`, requiring a closed `9`-walk in the `60,760`-vertex `5`-subset complement graph of `10`-ISs. Exhaustive bidirectional meet-in-the-middle across all `3 × C(10,5) = 756` orbit starts returned **`False`** (self-tests: `7`-cycle `False`, `8`-cycle `True`; bonus `11`-cycle `False`).

### `C_7^2 ⊠ K_1` (`3,969` verts; `90 ≤ α ≤ 94`, `11/11` Verified `0` Edges)

| Tag | `\|I\|` | `nz` | `max_m` | `r_0^2 m·u81` | `r_0^2 m·y_dyn_1` | `r_0^2 m·z_cb7` | `h_{TH(K1bar)}(m)` | `r_0^2 h` | `min_eig(M)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`skew_h1_08`** | `88` | `18` | `6` | `0.920691` | `0.920692` | `0.438368` | **`10.20045557`** | **`0.96049098`** | `-3.6e-09` |
| `skew_emb_cb7` | `81` | `33` | `6` | `0.847454` | `0.847450` | `0.920573` | `10.17187324` | `0.95779962` | `-2.1e-08` |
| `skew_zcb7` | `73` | `28` | `7` | `0.763755` | `0.763752` | `0.920573` | `10.16353411` | `0.95701440` | `-2.2e-08` |
| `z3_q_d1` | `90` | `63` | `2` | `0.941616` | `0.941616` | `0.306858` | `10.00000044` | `0.94161581` | `-4.7e-09` |
| `product_90` | `90` | `9` | `10` | `0.941616` | `0.941616` | `0.876736` | `10.00000028` | `0.94161579` | `-2.8e-09` |
| `skew_c9_01` | `90` | `9` | `10` | `0.941616` | `0.941616` | `0.876736` | `10.00000028` | `0.94161579` | `-2.8e-09` |
| `z3_q_d2` | `90` | `—` | `3` | `0.941616` | `0.941616` | `0.394531` | — | — | — |
| `free_sa_400k` / `warm84_sa_300k` | `88` | — | `4` | `0.920691` | `0.920692` | `0.350694` | — | — | — |
| `z7_q_c2` / `z7_q_c3` | `63` | — | `7` | `0.659131` | `0.659131` | `0.306858` | — | — | — |

*(Note: `skew_h1_08` sits entirely on the two non-adjacent `H_1` fibers `a ∈ {0,8}`, i.e. two copies of `C_7^2 ⊠ C_9`, giving `2 × 44 = 88` and `h_{TH(K1bar)} = 10.200456 > 10.169492`. `tabu_ils_c72k1_c73h1.cpp` (`31.05 s`) found no hits at `K=91,92` for `C_7^2 ⊠ K_1` or `K=68,69,70` for `C_7^3 ⊠ H_1`.)*

### `C_7^2 ⊠ Cbar_7` (`343` verts) — Exact `α ≤ 22`, Zero `k=2` `D(Cbar_7)` Cuts
- `3`-clique bound `S_h = m_h+m_{h+2}+m_{h+4} ≤ 10 ⇒ α ≤ 23`. Size `23` uniquely forces `m = [3,3,3,3,3,4,4]`, ruled out across all `3 × 4,200 = 12,600` partitions in `4.020 s`.
- Across **all `20`** exact `D_7` classes of `∑ m = 22, S_h ≤ 10`, **`max h_{D(Cbar_7)}(m) = 10.517682`** (`m=[2,2,2,2,6,6,2]`, `r_0^2 h = 0.990361 < 1`) and **`max h_{TH(C_7)}(m) = 10.586959`** (`r_0^2 h = 0.996885 < 1`). `0/20` classes beat `r_0^-2 = 10.620043`.

### `C_7^3 ⊠ H_1` (`3,087` verts; **`67 ≤ α ≤ 73`**, `u_H` threshold `71.44 → 72`)

| Tag | `\|I\|` | Fiber Profile `m` | `h_{TH(C_9)}(m)` | `r_0^3 h` (vs `1.0`) | Status |
|---|---:|---|---:|---:|---|
| **`free_sa_400k`** | **`67`** | `[7,9,11,7,6,7,8,6,6]` | `32.62303370` | `0.94261626` | `optimal` |
| **`warm66_sa_400k`** | **`67`** | `[10,6,5,5,7,10,8,6,10]` | `32.57257606` | `0.94115833` | `optimal` |
| `skew_y_c9` | `66` | `[18,3,0,0,11,11,3,4,16]` | `33.00000075` | `0.95350842` | `optimal` |
| `skew_h01` | `66` | `[33,33,0,0,0,0,0,0,0]` | `33.00000014` | `0.95350840` | `optimal` |
| *Polytope UB (`sum≤73, S_q≤33`)* | *`73`* | *`[7,7,7,12,12,7,7,7,7]`* | *`35.45101729`* | ***`1.02432857`*** | *`optimal`* |

*(The `C_7^3 ⊠ H_1` polytope bound shows `k=3` on `H_1` is the sharpest remaining target on `K_1`: `|I| ≥ 72` unconditionally beats `r_0^-3 = 34.609029`, and `67` already breaks the trivial `33×2=66` product bound.)*
