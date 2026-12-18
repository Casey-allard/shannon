# Stage 4 Track 3 — Shard C Report (`@algebra-complexity`)

**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/alg_shard/`  
**Target:** `K5` ($G_v^{(5)} \to d=9$, need `b >= 113 -> |I_9| = 41,471` [`3.258988 > 3.258839`]), strictly zero overlap with `track3_highdim` and `wave_shard/`.

## Summary of Results (Zero Witnesses `b >= 113`)

### 1. Shard C1 — Antipodal `-I` Quotient $G_v^{(5)} / \langle -I \rangle$ (`0`-pinned, `N_pairs ~ 7,250`, Target `56` pairs = `b = 113`)
*Note:* Because `0` is the unique fixed point of `x -> -x` in $\mathbb{Z}_7^5$, every `-I`-invariant IS of odd size `113` necessarily contains `0`.

| Shift $v$ | Class | $N_{\text{pairs}}$ | Edges $M$ | Cold BLS Best | Quotient-Seeded Deep BLS (75s) | Implied $\|I_9\|$ | Rate |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `(2,2,2,2,3)` | Trap-free `{2,3}^5` | `7,286` | `3,671,129` | **`51` pairs (`b=103`)** | **`51` pairs (`b=103`)** | `37,801` | `3.2256` |
| `(2,2,2,3,3)` | Trap-free `{2,3}^5` | `7,248` | `3,697,116` | `50` pairs (`b=101`) | — | `37,067` | `3.2186` |
| `(2,2,3,3,3)` | Trap-free `{2,3}^5` | `7,238` | `3,717,668` | `47` pairs (`b=95`) | — | `34,865` | `3.1968` |
| `(2,3,3,3,3)` | Trap-free `{2,3}^5` | `7,251` | `3,756,336` | `47` pairs (`b=95`) | — | `34,865` | `3.1968` |
| `(1,3,3,3,3)` | Weight-5 (`#128`) | `7,295` | `3,628,086` | `51` pairs (`b=103`) | **`52` pairs (`b=105`)** | `38,535` | `3.2325` |
| `(1,2,2,3,3)` | Weight-5 | `7,226` | `3,732,426` | — | **`52` pairs (`b=105`)** | `38,535` | `3.2325` |
| `(1,1,1,1,1)` | Weight-5 (`#128`) | `7,365` | `3,595,515` | `50` pairs (`b=101`) | **`52` pairs (`b=105`)** | `38,535` | `3.2325` |
| `(1,2,2,2,2)` | Weight-5 (`#128`) | `7,266` | `3,766,531` | `49` pairs (`b=99`) | — | `36,333` | `3.2114` |

Every solution was unrolled into $\mathbb{Z}_7^5$ and explicitly verified to have **0 edges** in $G_v^{(5)}$.

### 2. Shard C2 — Irreducible MDS `[5,2,>=3]_7` `2,401`-vert Quotients $G_v^{(5)} / \langle w \rangle$ & `-I` Double-Quotient
Scanned `27` lowest-degree irreducible `[5,2,>=3]_7` planes across 8 weight-5 shifts (including all 4 trap-free `{2,3}^5` shifts and `#128` benchmarks):
- **6 planes reached `full_k = 15 (b = 105)`**, including trap-free `v=(2,2,2,3,3), w=(5,2,4,0,0)` (`dmin=3, qdeg=830`) and MDS `[5,2,4]_7` `v=(1,1,1,1,1), w=(0,1,2,3,5)` (`dmin=4, qdeg=1080`). **0 / 27** planes reached `k >= 16 (b >= 112)`.
- **4 planes reached `pair_k = 15 (b = 105)`** (`7` antipodal pairs + `0` in `(G_v^(5)/<w>)/<-I>`):
  - `v=(1,1,1,1,1), w=(0,1,2,3,5)` (`Np=382`): `CaDiCaL` proved `k_pair = 8 (b = 119)` **EXACT UNSAT in `4.87s`**.
  - `v=(1,1,1,1,1), w=(5,0,6,1,6)` (`Np=458`): `CaDiCaL` proved `k_pair = 8 (b = 119)` **EXACT UNSAT in `20.68s`**.
  - `v=(1,3,3,3,3), w=(0,6,5,2,2)` (`Np=498`) & `v=(1,2,2,3,3), w=(0,5,1,1,1)` (`Np=525`): `k_pair = 8` timed out at `25s` (BLS capped at `7` pairs = `b = 105`).

### 3. Shard C3 — `Theorem LB-T1` Slice Check on `K5`
- Proved `alpha(C_7^c ⊠ C_7^2) in {21, 22}` (`21` SAT in `0.01s`; `23` double-certified EXACT UNSAT in Track 1 `AC-6-micro`; `HiGHS` 12-clique-cut MILP gave `21` primal / `23` dual in `30s`).
- Thus `Theorem LB-T1` gives $b \le 22 \cdot 3.5^3 / 7 = 134.75$ (or `128.6` if $\alpha = 21$), confirming `K5` (`target b >= 113`) is **not** killed by `Theorem LB-T1` slice averaging — the difficulty of hitting `b >= 113` in $G_v^{(5)}/\langle -I\rangle$ and $G_v^{(5)}/\langle w\rangle$ is genuine 5D packing / Wall 4 rigidity near `93.3%` of $\vartheta(G_v^{(5)}) = 121.152$.

## Files
- `alg_shard.log`, `shard_c1_results.json`, `shard_c2_results.json`, `shard_c_deep_results.json`
- `run_shard_c1.py`, `run_shard_c2.py`, `run_shard_c_deep.py`
