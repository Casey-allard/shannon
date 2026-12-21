# `r2_p3_w01` — Exact `d=4` `Z_7^4` Orbit & `H_0` Stabilizer Census on `C_7^{boxtimes 4}`

**Pod:** `pod3_globald` · **Status:** `computer-assisted (exact arithmetic)` · **Candidate:** `false` (symmetry/orbit census for downstream `d=4` 3-point Terwilliger/Lasserre-2 SDP seats; not an upper-bound functional)

## Definitions

- Graph: $C_7^{\boxtimes d}$ on $V = \mathbb{Z}_7^d$ ($d=4$: $N = 7^4 = 2401$ vertices). Distinct $u, v$ are adjacent iff $(u-v) \bmod 7 \in \{0, 1, 6\}^d \setminus \{0\}$.
- Origin partition: $\{0\}$ ($1$), $N(0)$ ($3^d - 1 = 80$), $\overline{N}(0) = V \setminus N[0]$ ($7^d - 3^d = 2320$).
- Full automorphism group: $G = D_{14}^d \rtimes S_d = \mathbb{Z}_7^d \rtimes (\{\pm 1\}^d \rtimes S_d)$, $|G| = 14^4 \cdot 4! = 921{,}984$.
- Origin stabilizer: $H_0 = \operatorname{Stab}_G(0) = B_d = \{\pm 1\}^d \rtimes S_d$ (hyperoctahedral group), $|H_0| = 2^4 \cdot 4! = 384$.

## Exact Results (`d=1..4` Cross-Dimension Table)

| $d$ | $N$ | $\|H_0\|$ | $\|\overline{N}(0)\|$ | $V/H_0$ (`N0`, `Nbar0`) | $\overline{N}(0)^2 / H_0$ ord (`diag`, `edge`, `nonedge`) | $\overline{N}(0)^2 / H_0$ unord (`edge`, `nonedge`) | $G$-triple orbits (`I3`, `1edge`, `P3`, `K3`) | $1 + \|\overline{N}(0)/H_0\| + \|I_3/G\|$ | $B_d$ irreps (nonzero on $\overline{N}(0)$), max block |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2 | 4 | 4 (1, 2) | 8 (2, 3, 3) | (2, 2) | (1, 2, 1, 0) | 4 | 2 (2), `2×2` |
| 2 | 49 | 8 | 40 | 10 (2, 7) | 208 (7, 39, 162) | (23, 89) | (35, 23, 4, 1) | 43 | 5 (5), `10×10` |
| 3 | 343 | 48 | 316 | 20 (3, 16) | 2,388 (16, 220, 2,152) | (124, 1,121) | (406, 124, 11, 3) | 423 | 10 (10), `27×27` |
| **4** | **2,401** | **384** | **2,320** | **35 (4, 30)** | **18,543 (30, 866, 17,647)** | **(474, 9,010)** | **(3,130, 474, 24, 6)** | **3,161** | **20 (19), `58×58`** |

## Exact `d=4` Key Numbers

- **Vertex / pair orbits:**
  - $H_0$-orbits on $V$ (= ordered $G$-pair orbits): **35** (`1` origin + `4` in $N(0)$ + `30` in $\overline{N}(0)$).
  - Unordered distinct $G$-pair orbits: **34** (`4` edges + `30` non-edges).
- **Pair orbits inside $\overline{N}(0)^2$ (`5,382,400` ordered pairs) under $H_0$:**
  - Ordered: **18,543** (`diag`: `30` / `2,320` pairs; `edge`: `866` / `181,440` pairs; `nonedge`: `17,647` / `5,198,640` pairs).
  - Self-transpose ordered orbits: `diag=30`, `edge=82`, `nonedge=373`.
  - Unordered: **9,514** incl. diag (**9,484** distinct: `edge=474`, `nonedge=9,010`).
- **Other $(V \setminus \{0\})^2$ regions under $H_0$:**
  - $N(0)^2$: `61` ordered (`diag=4`, `edge=22`, `nonedge=35`; unordered distinct `P3=24`, `K3_H0=13`).
  - $N(0) \times \overline{N}(0)$ (`185,600` pairs): `901` ordered (`edge=35` / `4,160` pairs, `nonedge=866` / `181,440` pairs), matching the exact re-centering $H_0$-bijections with $N(0)^2_{\text{nonedge}}$ and $\overline{N}(0)^2_{\text{edge}}$.
- **Full $G$-orbits of all unordered triples in $C_7^{\boxtimes 4}$ ($\binom{2401}{3} = 2{,}303{,}999{,}600$):**
  - `I3` (0 edges, independent 3-sets): **3,130** orbits, **2,080,322,440** triples.
  - `1edge` ($K_2 \sqcup K_1$): **474** orbits, **217,818,720** triples.
  - `P3` (2 edges): **24** orbits, **4,994,080** triples.
  - `K3` (3 edges): **6** orbits, **864,360** triples.
  - Total: **3,634** orbits, **2,303,999,600** triples (exact).
- **Burnside-only count of 3-subsets $\{u, v, w\} \subseteq \overline{N}(0)$ ($\binom{2320}{3} = 2{,}078{,}504{,}240$) under $H_0$:** **5,650,514** orbits (not explicitly enumerated).
- **Symmetry-reduced Terwilliger / Lasserre-2 SDP dimensions on $\overline{N}(0)$ (`2320×2320`):**
  - Free scalar variables ($G$-symmetric $\vartheta_3$): $1 + 30 + 3{,}130 = \mathbf{3{,}161}$.
  - Edge-zero constraints ($H_0$-unordered): **474**.
  - $B_4$ Wedderburn decomposition: **20** irreps, **19 nonzero** on $\overline{N}(0)$ (the irrep $((), (1,1,1,1))$ has multiplicity `0` by pigeonhole on the 3 nonzero Lee distances $\{1,2,3\}$). Sum of block sizes `= 485`, max block size **`58 × 58`** (irrep `([2,1], [1])`, dim `8`), $\sum m_\rho^2 = 18{,}543$, $\sum \binom{m_\rho+1}{2} = 9{,}514$.

## Verification Summary

| Category | Status | Details |
|---|---|---|
| Exact arithmetic (`script.py`, 0.754 s) | **Verified** | Exact `B_1..B_4` character row/col orthogonality; all 15 Burnside checks per dimension (`H0`, `H0×S2`, `H0×S3`); orbit-stabilizer theorem on every row; Wedderburn $\sum m_\rho^2 = 18{,}543$ and $\sum \binom{m_\rho+1}{2} = 9{,}514$; exact $\binom{2401}{3}$ triple partition; exact re-centering $H_0$-bijections. |
| Independent cross-check (`orbits_d4.json`) | **Verified** | Re-checked all 35 vertex rows, all 18,543 ordered $\overline{N}(0)^2$ rows (membership, adjacency code, Lee profile, diff orbit, transpose involution, size/stabilizer), all 3,130 `g_i3` rows, and $N(0)^2$/$N(0)\times\overline{N}(0)$ totals with zero shared code. |
| Cross-dimension calibration (`d=3`) | **Matched** | $1 + 16 + 406 = 423$ variables and `10` $B_3$ irreps match prior Bucket 27 `exp129`–`exp130` exact `d=3` Terwilliger SDP parameter count. |
| Proved (Lean) / Numerical / Killed | **None** | Pure exact finite-group orbit enumeration; no SDP solved and no $\Theta(C_7)$ upper-bound claim made. |

## Files & Schemas

- `script.py` — Standalone exact Python 3.15 + NumPy census & Burnside/Wedderburn verifier.
- `output.json` (34,633 bytes) — Cross-dimension table (`d=1..4`), all `d=4` vertex orbits, `B_4` irrep block sizes, stabilizer histograms, and Burnside verification ledger.
- `orbits_d4.json` (1,008,508 bytes) — Compact positional-array tables for direct downstream `d=4` SDP assembly:
  - Encoding: base-7 big-endian integer $v = \sum_{i=0}^3 c_i \cdot 7^{3-i}$.
  - `adj_codes`: `0=diag`, `1=edge`, `2=nonedge`.
  - `h0_nbar_ordered_rows` (18,543 rows): `[h0_pair_id, u, v, u_oid, v_oid, diff_oid, adj_code, size_H0, stab_order_H0, transpose_h0_id, h0_unord_pair_id, g_triple_id]` (`g_triple_id` indexes `g_i3_rows` when `adj_code=2`, `1edge` group id when `adj_code=1`, `-1` when `adj_code=0`).
  - `g_i3_rows` (3,130 rows): `[g_i3_id, u, v, dist_oid_0, dist_oid_1, dist_oid_2, g_unordered_size, stab_order_G, n_h0_ordered_orbits]`.
  - `h0_n0_ordered_rows` (61 rows) and `h0_n0_x_nbar0_rows` (901 rows): `[u, v, u_oid, v_oid, diff_oid, adj_code, size_H0, stab_order_H0]`.
- `submission.json` — Tournament metadata record.

Re-run command:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
