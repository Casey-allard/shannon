# qd-p4-w09 — Symmetry quotient of C7^⊠3 (343 vertices): orbits, Fourier/Wedderburn blocks, θ- and θ₃-SDP reduction

**Agent:** `qd-pod4/qd-p4-w09` (Pod 4 upper frontiers, frontier `B-Lasserre-symmetry`)
**Directory:** `runs/round1/pod4_upper_frontiers/agents/qd-p4-w09/`
**Status:** exact combinatorial/symmetry tables + reusable np/scipy reduction code; finite-`d` sanity checks only — **no Θ(C7) corridor move, no new asymptotic upper bound**.

---

## 1. Group-order correction (important — do not propagate the brief's label)

`Aut(C7) = D7` is the **dihedral** group of order 14 (`7` rotations + `7` reflections).

| group | structure | order | reflections? |
|---|---|---:|---|
| **C7 wr S3** = `Z7^3 ⋊ S3` | translations only | `7^3·6 = 2058` | no (index 8 in full group) |
| **D7 wr S3** = `D7^3 ⋊ S3 = Z7^3 ⋊ B3`, `B3 = C2^3 ⋊ S3` | rotations + reflections + coordinate permutations | `14^3·6 = 16464` | yes |

The brief/target phrase **“D7 wr S3 (order 2058)” is a mislabel**: 2058 = `|C7 wr S3| = |Z7 wr S3|` (cyclic group `C7 = Z7` of order 7), while `|D7 wr S3| = 16464` and `D7 wr S3` is the full automorphism group of `C7^⊠3`. The 2058-group is the index-8 subgroup of 16464-group obtained by dropping the `2^3` independent coordinate sign-flips.

**Computational validation** (`outputs/group_orders.json`, `orbit_blocks.py::validate_groups`):
- Parametrised elements: 2058 / 16464 distinct vertex permutations, all bijections of `V=Z7^3`, all order-preserving for the graph adjacency (checked on every element: image of `N[0]` = `N[g(0)]`).
- BFS closure from explicit generators (3 translations + 2 coordinate transpositions, plus 1 sign-flip for the full group) generates exactly 2058 / 16464 permutations = the parametrised set (so the abstract group orders are exactly those).
- `C7 wr S3` is contained in `D7 wr S3` with index 8; stabiliser orders of a vertex: 6 (S3) and 48 (B3).

---

## 2. Orbit tables (machine-readable in `outputs/`)

### 2.1 Vertices (`vertex_orbits.json`)
Both groups are transitive (translations act regularly): **1 vertex orbit, size 343**; `Σ sizes = 343`. Stabiliser orders 6 / 48.

### 2.2 Ordered pairs of vertices (`pair_orbits_*.json`)
Orbits on `V×V` ↔ orbits of `H = point stabiliser` on difference vectors `d = v−u ∈ Z7^3`; orbit size on pairs = `343·|H·d|`.

| group | H | # pair orbits | # edge orbits | sum of sizes | orbit-size histogram |
|---|---|---:|---:|---:|---|
| C7 wr S3 (2058) | S3 | **84** | 9 | 117649 = 343² | `1:7, 3:42, 6:35` |
| D7 wr S3 (16464) | B3 | **20** | 3 | 117649 = 343² | `1:1, 6:3, 8:3, 12:3, 24:9, 48:1` |

- 84 = `C(7+3−1,3)` multisets of size 3 from `Z7`; 20 = `C(4+3−1,3)` multisets from `{|d|∈{0,1,2,3}}`.
- Each JSON lists every orbit: representative difference, orbit size, pair-orbit size, edge flag, and all difference members.
- Note the 84 vs 20 count is for **ordered** pairs / differences (and for Fourier characters, §3). For a **symmetric** translation-invariant matrix `X[u,v]=f(v−u)`, `f` is even; even + S3-invariant = B3-invariant, so the space of C7 wr S3-invariant symmetric matrices is already the 20-dimensional B3-invariant space (§3.2).

### 2.3 Ordered tuples of vertices (`tuple_orbits.json`, `tuple_orbits_k3_*.npz`)
`G`-orbits on ordered `k`-tuples of `V` ↔ `H`-orbits on `(k−1)`-tuples of differences. `k=3` explicitly enumerated (direct count matches Burnside), `k=4,5` by Burnside; distinct tuples by Möbius inversion on the partition lattice (`s(k,j)` signed Stirling numbers of the first kind).

| k | all tuples: C7 wr S3 | all tuples: D7 wr S3 | distinct: C7 wr S3 | distinct: D7 wr S3 |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 84 | 20 | 83 | 19 |
| 3 | **20825** | **2925** | **20575** | **2867** |
| 4 | 6784540 | 862924 | 6660508 | 845588 |
| 5 | 2309764401 | 289442201 | 2242643700 | 280914360 |

`k=3` files also give the full representative `(d1,d2)` list (`tuple_orbits_k3_*.npz`, ordered differences; not sorted) and orbit sizes.

### 2.4 Terwilliger / θ₃ triple orbits (`terwilliger_triple_orbits_*.json`)
Rooted distinct triples `(0,u,v)`, quotient by `H × S3(vertex permutations)` (three rootings `(u,v)`, `(−u,v−u)`, `(−v,u−v)` then `H`). Independent = pairwise non-adjacent.

| quotient | 2-pt indep. orbits `n2_ind` | 3-pt indep. orbits `n3_ind` | total vars | all distinct triples |
|---|---:|---:|---:|---:|
| **D7 wr S3 (H=B3)** | **17** | **406** | **423 = 17+406** | 530 |
| C7 wr S3 (H=S3) | 75 | 2706 | 2781 | 3453 |

`423 = 17 + 406` **matches the Bucket-27 `exp130` / prior Round-2 exact count** (17 orbits on `W₊={0}∪S0`, 406 on independent triples).

---

## 3. Symmetry-adapted block structure

### 3.1 Translations `Z7^3` → 343 Fourier character blocks (1×1)
In the orthonormal character basis `e_χ(v)=7^{-3/2} ω^{χ·v}` (`χ∈Z7^3`, `ω=e^{2πi/7}`) every translation-invariant matrix `X[u,v]=f(v−u)` is diagonal:
`F* X F = diag(λ_χ)`, `λ_χ = Σ_d f(d) ω^{χ·d}`. Hence `X ⪰ 0 ⇔ λ_χ ≥ 0 ∀χ` (343 scalar blocks).

- **S3 orbits of characters: 84** (`orbit_size_histogram {1:7, 3:42, 6:35}`; `outputs/character_orbits_S3.json`).
- **Reflections refine 84 → 20 B3 orbits** (`orbit_size_histogram {1:1, 6:3, 8:3, 12:3, 24:9, 48:1}`; `outputs/character_orbits_B3.json`); each S3 orbit maps to the B3 orbit of its coordinate-wise absolute values `sorted(|χ_i|)` in `{0,1,2,3}` (`outputs/character_orbit_refinement.json`, full 84→20 map).

### 3.2 Reduced Lovász-θ LP and sanity check `θ(C7)^3`
With `f` constant on H-orbits of differences, variables are 84 (H=S3) or 20 (H=B3); objective `343·Σ_d f(d)`; equalities `f(0)=1/343` and `f(d)=0` for the edge orbits (9 under S3, 3 under B3); inequalities `λ_χ ≥ 0` (84 or 20 character orbit rows). Solved with `scipy.optimize.linprog(method="highs")` (`outputs/theta_fourier_lp_B3.json`, `..._S3.json`):

| formulation | vars | LP optimum | `θ(C7)^3` exact | abs diff |
|---|---:|---:|---:|---:|
| H=B3 | 20 | 36.5172832691836 | 36.51728326918374 | 1.4e-13 |
| H=S3 (Im λ=0 rows) | 84 | 36.51728326918354 | 36.51728326918374 | 2.1e-13 |

**Numerical correction to the assignment's quoted value:** `(7cos(π/7)/(1+cos(π/7)))^3 = 36.51728326918374…`, **not** `36.517666…` (the cube root of 36.517666 is 3.3176788 ≠ θ(C7)=3.3176672073940958; the quoted digits are off by 3.8e-4). The exact LP value reproduces the correct cube to 2e-13. (Prior prose sometimes writes 36.517 / 36.51728.)

### 3.3 Stabiliser Wedderburn blocks for moment matrices (`outputs/wedderburn_blocks_*.json`)

**Full group (H = B3, order 48; 10 irreps).** `W₊ = {0}∪S0` (non-neighbours of 0 plus 0), `|W₊| = 317`; `V = Z7^3`, `|V| = 343`. A stabiliser-invariant symmetric matrix on a module `M` decomposes as `I_{d_ρ} ⊗ B_ρ` with `B_ρ` a PSD block of size `m_ρ` (multiplicity of irrep ρ). Multiplicities independently computed by character theory `m_ρ = (1/|H|)Σ_h χ_ρ(h) fix_M(h)` and verified by the rank of the explicit (0,0)-entry central projector `E00 = (d_ρ/|H|) Σ_h D_ρ(h)[0,0] Π_M(h)` (idempotency error < 1e-10).

| irrep ρ (B3) | dim | Fourier parity w | `m_ρ(M⁺)` on W₊ (317) | `m_ρ(M⁻)` on V (343) |
|---|---:|---:|---:|---:|
| 1_triv | 1 | 0 | 17 | 20 |
| 1_p (perm sign) | 1 | 0 | 4 | 4 |
| 1_s (s1s2s3) | 1 | 3 | 9 | 10 |
| 1_ps | 1 | 3 | 1 | 1 |
| 2_std | 2 | 0 | 18 | 20 |
| 2_std_s | 2 | 3 | 8 | 8 |
| 3_vec | 3 | 1 | 27 | 30 |
| 3_vec_p | 3 | 1 | 17 | 18 |
| 3_vec_s | 3 | 2 | 22 | 24 |
| 3_vec_ps | 3 | 2 | 12 | 12 |

- **M⁺ blocks (W₊, 317): `[17, 4, 9, 1, 18, 8, 27, 17, 22, 12]`**
- **M⁻ blocks (V, 343): `[20, 4, 10, 1, 20, 8, 30, 18, 24, 12]`**
- max block size **30**; `Σ_ρ d_ρ m_ρ = 317` (W₊) and `343` (V); total 20 PSD blocks for the θ₃ SDP.
- `w ∈ {0,1,2,3}` = number of odd/sin coordinates = number of sign-flip eigenvalues −1 in the `C2^3` character (Fourier parity sector).
- These 10+10 block sizes **independently reproduce** the exact `exp130` / `r2_p3_w05` structure.

**C7 wr S3-only quotient (H = S3, order 6; 3 irreps: triv 1, sign 1, std 2):**
`M⁺` blocks `[75, 34, 104]` on W₊ (`75+34+2·104 = 317`); `M⁻` blocks `[84, 35, 112]` on V (`84+35+2·112 = 343`).

---

## 4. θ₃ (3-point Terwilliger) SDP sanity check

`check_theta3.py` (built only from the orbit tables and block sizes above; cvxpy+CLARABEL, no scalar cuts) solves the exact H₀=B3-reduced 3-point Terwilliger SDP with `n2_ind=17`, `n3_ind=406`, `423` variables and 20 PSD blocks. Output: `outputs/theta3_sdp_check.json`, captured log `outputs/captured_theta3.txt`.

| quantity | value |
|---|---:|
| our independent reduced SDP optimum `θ₃(C7^⊠3)` | **35.1273078016367** (status `optimal`, solve 22.8 s) |
| prior exact-Clarabel rerun `r2_p3_w05` (`no scalar cuts`) | 35.1273078014991 (diff 6.4e-10) |
| prior `r2_p3_w05` with scalar cuts | 35.127321012 |
| Bucket-27 `exp130` quoted value | 35.127881 (diff 5.73e-4; older solver/precision) |
| `θ₃ / θ(C7)^3` | 0.9619365 (Bucket-27 rounds to 0.9620) |
| `θ₃^{1/3}` | 3.2750275 |
| dual objective / duality gap | 35.1273077997 / 1.96e-9 |
| min primal eig / min dual eig | −1.40e-9 / +8.80e-10 |
| relative dual stationarity violation | 1.96e-9 |
| `p_opt = z₀` | 0.1024119761 |

So Bucket-27's `35.127881` is reproduced to `5.7e-4`, and the tighter exact-Clarabel value `35.1273078` is reproduced to `6.4e-10` (the remaining difference from `35.127881` is the prior solver/precision/scalar-cut convention, not a model discrepancy). This is a finite-`d` reproducibility check only, not a new Θ bound; Bucket-27's fixed-level asymptotic kill (`θ_k(C7^d)/θ^d → 1`) is untouched.

---

## 5. Files

| file | contents |
|---|---|
| `orbit_blocks.py` | reusable pure numpy/scipy module: groups, orbit tables, Fourier orbits, θ LP, Wedderburn blocks, θ₃ triple orbits; `python3 -B -W error orbit_blocks.py` regenerates all tables |
| `check_theta3.py` | reduced θ₃ SDP sanity solve (cvxpy + CLARABEL), receipts |
| `outputs/group_orders.json` | orders, BFS validation, containment, order-correction record |
| `outputs/vertex_orbits.json` | vertex orbit table |
| `outputs/pair_orbits_C7wrS3.json`, `outputs/pair_orbits_D7wrS3.json` | full pair-orbit tables (84 / 20), edge flags |
| `outputs/character_orbits_S3.json`, `outputs/character_orbits_B3.json`, `outputs/character_orbit_refinement.json` | Fourier character orbits (84 → 20) |
| `outputs/tuple_orbits.json`, `outputs/tuple_orbits_k3_*.npz` | ordered tuple counts k=1..5 and k=3 representatives |
| `outputs/terwilliger_triple_orbits_B3.json`, `..._S3.json` | 17 / 406 / 423 and S3-only 75 / 2706 / 2781 tables |
| `outputs/wedderburn_blocks_B3.json`, `outputs/wedderburn_blocks_S3.json` | 10-irrep and 3-irrep block tables + projector-rank validation |
| `outputs/theta_fourier_lp_B3.json`, `..._S3.json` | reduced θ LP values (36.5172832691836 / …354) |
| `outputs/theta3_sdp_check.json`, `outputs/theta3_orbits_used.json` | reduced θ₃ SDP value, receipts, and the 2-/3-point orbit index tables used |
| `outputs/captured_orbit_tables.txt`, `outputs/captured_theta3.txt` | captured stdout/stderr logs |
| `submission.json` | structured submission (verdict, key numbers, calibration, limitations) |

## 6. Limitations / honest scope
- This is an exact-combinatorics + numerical-sanity deliverable. It proves no new upper bound on Θ(C7) and moves no corridor bound.
- The 2058-group tables are for `C7 wr S3` (translations + S3), not the full automorphism group; using 2058 as “the” symmetry group would be an incomplete quotient.
- θ₃ numbers are float SDP values (CLARABEL), not exact rational certificates; prior exp130's `35.127881` and the tighter `35.1273078` differ at 5.7e-4 (solver/precision/scalar-cut conventions), so quote `≈35.127` finite-`d` only.
- `θ(C7)^3 = 36.51728326918374…`; the `36.517666…` figure in the assignment text is arithmetically wrong (corrected above).
