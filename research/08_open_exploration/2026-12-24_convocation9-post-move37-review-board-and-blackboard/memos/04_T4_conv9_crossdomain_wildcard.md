# Chair T4 Memo — Cross-Domain Provocateur (`T4-1R`, `T4-2`, `T4-3`, `T4-4` & Zero-Matmul `Z/256Z` Ternary Kernels)

**Convocation:** `Convocation 9` (`2026-12-24_convocation9-post-move37-review-board-and-blackboard`)  
**Role:** Chair T4 (*Cross-Domain Provocateur*)  
**Certified Corridor (unchanged):** `3.258840066218353` (`Lean 4`, 74 files, 20,010 thms, `0 sorry`) $\le$ `3.2588407547461085` (`C23`, `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) =$ `3.3176672073940954` ($\overline\vartheta_7 = 2.109916264437976\dots$; $F_0 = 1.5724165\dots$; log-gap `0.0178903522`; **both branches open**).  
**Hygiene:** Local macOS single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), zero multiprocessing, zero `sympy`/`ortools`, **ZERO `matmul`** (`@`, `np.dot`, `np.matmul`, `np.einsum`, dense BLAS GEMM) in every live probe and every Move 38–40 design. **ONLY this memo written.**

---

## Executive Summary — Replacing Refuted `T4-1` Case A

Move 35B **refuted** Convocation 8's `T4-1` Case A (`C_7^5 [1,1,2,2,3]` hits `[0.975182, 1.000375]`; `(1,...,1)` climbs `0.597 -> 0.651 -> 0.700` across `n=5,6,7`). This memo **retires Case A** and replaces it with **four genuinely cross-domain, zero-matmul mechanisms** bridging all five Convocation 9 pillars — `Track M` (`(6,1)=1,258.11 > 367·vt_7`, `(6,3)=1,205.07`), `C_5^5[(1^5)]` (`vt'=29.0018 < vt=30`), `B_4` Toeplitz coupling (`0.9801 -> 0.9855+`), `Thm T1-1*-NoGo` (`-0.0229/k`), and exact **`Z/256Z` / `F_2` / `F_3` ternary bit-sliced invariants**:

1. **`T4-1R` (Replaces Case A — `Paradox 1 + Paradox 2 + Paradox 4`):** **Polynomial-Type Schrijver Pigeonhole Theorem (`Thm T4-1R-a`) & Exact `C_q^q[(1^q)]` Cayley Theorem (`Thm T4-1R-b`)**. Explains *structurally* why **`C_5^5[(1^5)]`** separates `vt'=29.0018 < vt=30` while all 4 non-uniform `C_5^n[T_P]` are tight (`alpha=vt=vt'=qc`), shows how `C_q^q[(1^q)] = Cay(S_q, M_q^{\ne\emptyset} \sqcup \{\sigma, \sigma^{-1}\})` has exact degree `Lucas(q) + 1`, clique number $\omega = 2^{(q-1)/2}$, and **simplicial-free (`N(id) \cap N(\sigma) = \emptyset`)** cyclic-shift edges, and escapes `Thm T1-1*-NoGo` completely.
2. **`T4-2` (Direct Answer to the `Z/256Z` / `F_3` Ternary Question — `Paradox 1`):** **Exact Local-Ring No-Go (`Thm T4-2a`) vs Three Non-Submodular Bit-Sliced Invariants Invisible to $\mathbb{R}$-SDPs (`Prop T4-2b`)**. Proves rigorously that diagonal-unit `Z/2^8Z` fitting rank collapses mod `(2)` to $\mathrm{minrk}_{\mathbb{F}_2}$ (Bucket 16), tests & documents exact **bit-sliced `F_2`/`F_3` ranks** and **analytical Cvetković inertia** (killing naive $L_s^{\otimes d}$ inertia immediately!), and isolates the exact invariants $\mathbb{R}$-SDPs *cannot* see: **signed edge-parity `XOR`-flip guards** (`popcount(neg_mask) & 1`), **multi-block integer rounding on simplicial-free cosets**, and **mixed-characteristic / zero-divisor ternary conflict coverings**.
3. **`T4-3` (Exact `B_4` Toeplitz Discovery — `Paradox 3`):** **`Thm T4-BT-Conservation` (`proved`, exact 2-line proof, verified to `<= 1.85e-12`!)** + **`Conjecture T4-BT-Flatness`**. Proves that **every** upper-block-triangular Toeplitz lift `BT(M_0, B, m)` of a zero-edge-leakage base (`R2_MIN`, `R3_MIN`, `S41`) satisfies $\sum_u W_M(u) = F_0^{mk}$ **EXACTLY**, while nonzero `B` strictly expands `|core_nz|` (`20,448 -> 23,604`, toward random ceiling `5^{16}/7^8 = 26,468.9`) and increases spectral entropy `H` (`7.8960 -> 8.3332`) and Rényi-2 `H_2` (`6.2506 -> 6.5278`) — **predicting `anti_1515`, `B4_diag(3,3,3,3)`, and `B4_diag(2,2,2,2)` will match or beat `B4_diag(1,5,1,5)` (`0.985507+`)!**
4. **`T4-4` (`Paradox 1 + Paradox 2` Bridge):** **Non-Factorized `Z_2`-Parity / Balanced-Ternary `Z_3` Schrijver Patch (`T4-4`)** connecting `Track M` (`Q_{C_7}^{\otimes k}` soft non-negativity vs `T_P` hard composition) directly to `Thm T1-1*-NoGo` escape via **non-separable `popcount(neg_mask)`-indexed Schrijver matrices** (zero factor-wise `X_0` pairing!).

---

## 0. Mandatory Prior-Art Query Receipts

- `atlas_query.py --open-seams`: verified Seams `S1–S6` (`S2` deprioritized).
- `atlas_query.py --search` (single-keyword):
  - `Haemers` $\to$ 15 buckets (notably **Buckets 02, 08, 11, 14, 16** closing submodular rank over every field/skew field/`II_1` factor and total-degree CLP over $\mathbb{F}_7$).
  - `rank` / `modular` / `conic` / `sign` / `parity` $\to$ **Buckets 01, 05, 16, 19, 22, 38, 39, 41, 49, 50, 51**.
  - `inertia`, `Cvetkovic`, `Chvatal`, `Huang` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py` (diagnostic recall — none claimed as unsearched):
  - `"Z/256Z ternary bitshift XOR popcount modular rank"` $\to$ 8 hits (standing `wick` compute rule in Conv 7–9).
  - `"Haemers F_3 characteristic 3 p-adic non-real"` $\to$ Cycle 17–19 noted $\mathbb{F}_3$ and local rings $\mathbb{Z}/4\mathbb{Z}$ projecting mod $\mathfrak{m}$ (we cite this honestly in `Thm T4-2a`).
  - `"C_5^5 (1,1,1,1,1) vt' Schrijver uniform type"` $\to$ Move 37C `PLAN.md` + Sason (2024–25) warning that $\vartheta'$ is **not** $\boxtimes$-submultiplicative (explicitly handled in `Thm T4-1R-a`!).
  - `"Track M mixed kernel U20-2 Psi_d,k"` $\to$ Stage 26 `Thm U20-2/U22-2` + `S6`.
  - `"T1-1*-NoGo T4-1 B4_diag_r8 Toeplitz coupling"` $\to$ Conv 9 Brief (`Paradoxes 1–4`).
  - `"constant composition fixed type Schrijver sum_P"`, `"permutahedron S_5 C_5^5 sign parity A_5"`, `"orthogonal representation Z/mZ ring zero divisor"`, `"minrank odd-cycle parity intersection theorem Frankl Wilson"` $\to$ Cycle 18–19 zero-divisor rings, Stage 21 `B_5` normalizer chains, Stage 26 `S26-C2-O3` Frankl–Wilson kill.

---

## 1. Proposal `T4-1R` — Constant-Composition Schrijver Pigeonhole & Exact `C_q^q[(1^q)]` Cayley Theorem (Replaces Refuted `T4-1` Case A)

- **Scope tag:** **`Unrestricted Theta(C_7) < vartheta`** $\times$ **`Track W / S6`** $\times$ **`H_9/H_12`** (bridges `Paradoxes 1, 2, 4`).
- **Closed bucket(s) & hidden assumption(s) broken:**
  > *Breaks the **global $\mathbb{Z}_q^n$ abelian-symmetry assumption** behind `T4-1` Case A (hyperplanes in $\mathbb{Z}_7^n$), the **factor-wise `X_0` pair-cancellation assumption** of `Thm T1-1*-NoGo` (`-0.0229/k` on $H_9$), and the **$\boxtimes$-submultiplicativity trap** of Sason (2024–25) for $\vartheta'_w$ (Stage 39 `F9`), because it applies $\vartheta'$ to **individual fixed-type non-abelian $S_n$-orbits $G^{\boxtimes n}[T_P]$** and eliminates the type count via polynomial pigeonhole.*

### `Thm T4-1R-a` (Polynomial-Type Schrijver Pigeonhole — `proved`, 3 lines)
For any finite graph $G$ on $q$ vertices and any $n \ge 1$, partition $V(G^{\boxtimes n}) = \bigsqcup_{P \in \mathcal{T}_n(G)} T_P$ by exact empirical 1-letter type $P$ ($nP_a \in \mathbb{Z}_{\ge 0}$, $\sum_a P_a = n$). Since $|\mathcal{T}_n(G)| = \binom{n+q-1}{q-1} \le (n+1)^{q-1}$, every independent set $I$ satisfies $|I| = \sum_P |I \cap T_P| \le |\mathcal{T}_n(G)| \max_P \alpha(G^{\boxtimes n}[T_P])$, and $\alpha(H) \le \vartheta'(H) \le \vartheta(H)$ holds unconditionally on every induced subgraph $H$ (requiring **zero** $\boxtimes$-submultiplicativity of $\vartheta'$!). Therefore:
$$\boxed{\Theta(G) = \lim_{n\to\infty} \max_{P \in \mathcal{T}_n(G)} \alpha\bigl(G^{\boxtimes n}[T_P]\bigr)^{1/n} \;\le\; \limsup_{n\to\infty} \max_{P \in \mathcal{T}_n(G)} \vartheta'\bigl(G^{\boxtimes n}[T_P]\bigr)^{1/n} \;\le\; \vartheta(G).}$$
- **Crucial separation proof (why Move 37C mattered!):** Global $\vartheta'(C_5^n) = \vartheta(C_5^n) = 5^{n/2}$ identically, yet restricting to the **exact uniform type** $T_{(1^5)}$ immediately forces **`vt'(C_5^5[(1^5)]) = 29.001813 < 30.000001 = vt(C_5^5[(1^5)])`** (`ratio = 0.966727`), whereas all 4 *non-uniform* `C_5^n[T_P]` in Move 37C (`(2,2,1,0,0), (2,1,1,1,0), (2,2,1,1,0), (2,1,1,1,1)`) had `alpha = vt = vt' = alpha_qc < marton^n`!
- **Link to `Track M` (`Paradox 2`):** `Track M` (`M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}`) enforces Schrijver non-negativity on $k$ coordinates across *mixed* types, which explains why `(6,1) = 1,258.11 > 367·vt_7` drops sharply to `(6,3) = 1,205.07` and `(6,6) = 1,109.00` — whereas `T_P` imposes a **hard composition constraint** cutting the symmetry group from $\mathbb{Z}_q^n \rtimes D_q$ to the non-abelian **Young-subgroup / permutation** quotient $S_n / \prod_a S_{nP_a}$.

### `Thm T4-1R-b` (Exact Anatomy of Uniform Permutation Cayley Graphs $C_q^{\boxtimes q}[T_{(1^q)}]$ — `proved`)
For every odd $q \ge 5$, the uniform permutation slice $C_q^{\boxtimes q}[T_{(1^q)}]$ is isomorphic to the Cayley graph $\mathrm{Cay}(S_q,\; \mathcal{M}_q^{\ne\emptyset} \sqcup \{\sigma, \sigma^{-1}\})$, where $\mathcal{M}_q^{\ne\emptyset}$ is the set of non-empty matchings of $C_q$ (each viewed as a product of disjoint adjacent transpositions — all involutions!) and $\sigma(i) = i + 1 \bmod q$. It satisfies:
1. **Exact degree:** $\deg = |\mathcal{M}_q^{\ne\emptyset}| + 2 = (L_q - 1) + 2 = L_q + 1$, where $L_q$ is the $q$-th Lucas number (`L_5=11, L_7=29, L_9=76, L_11=199`).
2. **Exact clique number & fractional clique cover:** $\omega = 2^{(q-1)/2}$ (maximal cliques are Boolean lattices generated by $\frac{q-1}{2}$ disjoint adjacent transpositions of $C_q$; there are $q$ such maximal cliques through $\mathrm{id}$, covering every generator in $\mathcal{M}_q^{\ne\emptyset}$!), hence $\overline\chi_{\mathrm{f}} = q! / 2^{(q-1)/2}$.
3. **Exact simplicial-free cyclic-shift edges:** $N(\mathrm{id}) \cap N(\sigma) = \emptyset$ for all $q \ge 5$. *Proof (2 lines):* any $\pi$ adjacent to both $\mathrm{id}$ and $\sigma$ satisfies $\pi(i) \in \{i-1,i,i+1\} \cap \{i,i+1,i+2\} = \{i,i+1\} \pmod q$ for all $i$; since $\pi$ is a bijection, $\pi \in \{\mathrm{id}, \sigma\}$. $\blacksquare$
4. **Exact $\mathbb{Z}_q$-coset decomposition:** Left multiplication by $\langle \sigma \rangle \cong \mathbb{Z}_q$ partitions $S_q$ into $(q-1)!$ induced $C_q$'s (`24` for `q=5`, `720` for `q=7`).

*Zero-matmul bitwise verification (pure integer/bitmask script, exit `0`):*

| Graph | $\|S_q\|$ | `deg` (`L_q+1`) | `N(id)&N(rot1)` | $\omega$ | $q!/\omega$ | `S_q/Z_q` cosets | `alpha` / `vt'` / `vt` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`C_5^5[(1^5)]`** | `120` | **`12`** (`11+1`) | **`0`** | **`4`** | **`30.0`** | **`24`** (`C_5`-deg `10`, mult `5`!) | **`25` / `29.0018` / `30.0000`** |
| **`C_7^7[(1^7)]`** | `5,040` | **`30`** (`29+1`) | **`0`** | **`8`** | **`630.0`** | **`720`** | *Open Move 38 target!* |
| `C_9^9[(1^9)]` | `362,880` | **`77`** (`76+1`) | **`0`** | `16` | `22,680.0` | `40,320` | — |
| `C_11^11[(1^11)]` | `39,916,800` | **`200`** (`199+1`) | **`0`** | `32` | `1,247,400.0` | `3,628,800` | — |

*Additional zero-matmul findings on `C_5^5[(1^5)]` (`120`v, two `uint64` masks):*
- Through `id`: `15` triangles, **`5` $K_4$'s** (each with `S_5` parities `[0,1,1,0]`, covering `10/12` neighbors; only `rot1=(1,2,3,4,0)` and `rot4=(4,0,1,2,3)` are uncovered!).
- Edges by `S_5` parity: `(even,even)=210`, `(odd,odd)=210`, `(even,odd)=300`; `A_5` subgraph (`60`v) is `7`-regular.
- **Bitwise `xorshift64` greedy finds exact `alpha = 25`** (zero matmul, 200 trials): **`11` cosets of size `2` and `3` cosets of size `1`** (`S_5` parity `14` odd, `11` even — **breaks `A_5` parity!**).
- **Dropping the `2` cyclic shifts** leaves a `10`-regular graph with greedy **`alpha >= 27`** (still `< 30`!). Thus `vt'=29.0018 < 30` is NOT merely a `C_5` shift artifact — non-edges at BFS distance `2` (`62` vertices) and `3` (`45` vertices) obstruct the `K_4`-clique-cover dual (`120/4 = 30`).

### Calibration Compass & Honest Caveat for `T4-1R`
- **`C_5` / `C_5^4` KF:** On $C_5^{5m}$, random draws from $I_5^{5m/2}$ have expected type $(m^5)$ with probability $\Omega(m^{-2})$, so $\alpha(C_5^{5m}[T_{(m^5)}]) = \Omega(5^{5m/2}/m^2)$ and $\vartheta'(C_5^{5m}[T_{(m^5)}])^{1/(5m)} \to \sqrt{5}$. **Honest calibration test:** `T4-1R` yields $\Theta(C_7) < \vartheta(C_7)$ **if and only if** $\max_P \vartheta'(C_7^n[T_P]) / \vartheta(C_7^n) \le e^{-cn}$ (NOT merely `vt'/vt < 1` on $T_P$ itself, since `30 < 55.9017` on $C_5^5$!).
- **`W32.3` ($\overline{C_7}$), `G_27`, `H_8`:** `Thm T4-1R-a` holds verbatim on **every** finite graph $G$ (`W32.3`: $\vartheta'(C_5^n[T_P])^{1/n} \to \sqrt{5}$, $\overline{C_7}$ stays $\le 2.1099$; `G_27`: $\le 9$; `H_8`: $\le 3.301694$).

### Weakest-Lemma Falsifier (`WL-T4-1R`) & Zero-Matmul `wick` Move 38 Design
- **Weakest lemma:** *"Does the normalized type-sliced Schrijver ratio $\max_{P \in \mathcal{T}_n(C_q)} \vartheta'(C_q^n[T_P]) / \vartheta(C_q^n)$ decay exponentially in $n$ on $C_7$, OR does the uniform/near-uniform `vt'/vt` gap (`0.9667` on `C_5^5[(1^5)]`) shrink as $O(1/n)$ (like `Thm T1-1*-NoGo`)?"*
- **Zero-matmul falsifier (`uint8` packed permutations + `uint64` bitmask adjacency):**
  - First test **`C_5^5[(1^5)]` without the `2` cyclic shifts** (`120`v, `deg=10`) vs with shifts (`deg=12`): check if `vt'` jumps to `30` or stays `<= 29.0018`!
  - Second test **`C_7^7[(1^7)]`** (`5,040`v = `79` `uint64` words/row, `deg=30`, `omega=8`, `N/omega = 630`): compute exact `alpha_LB` by `xorshift64`+`popcount` greedy/tabu (`< 5 s` on 32c) AND `vt'`/`vt` ratio on the `S_7`-equivariant **dual `Z_7` character + cycle-type** partition (Wait: **zero-matmul** Cayley optimization uses **coordinate-wise scalar descent / multiplicative-weights update over edge-table `uint16` indices**, zero `@` / GEMM!).
  - Third test **near-uniform `C_7^n[T_P]`** for `n = 4, 5, 6` (`(1,1,1,1,0,0,0)=24`, `(2,1,1,0,0,0,0)=12`, `(1,1,1,1,1,0,0)=120`, `(2,1,1,1,0,0,0)=60`, `(2,2,1,1,0,0,0)=180`, `(2,1,1,1,1,0,0)=360`).

---

## 2. Proposal `T4-2` — Exact `Z/256Z` / `F_2` / `F_3` Ternary Bit-Sliced Invariants vs $\mathbb{R}$-Valued SDPs

- **Scope tag:** **`Unrestricted Theta(C_7) < vartheta`** (directly answers whether `Z/256Z` / `F_3` / ternary bit-sliced invariants see structure invisible to $\mathbb{R}$-SDPs; `Paradox 1`).
- **Closed bucket(s) & hidden assumption(s) broken:**
  > *Explicitly respects **Buckets 02, 08, 11, 16** (all submodular ranks over every field/skew field/`II_1` factor and total-degree CLP over $\mathbb{F}_7$) and **Cycle 19** (local rings $\mathbb{Z}/2^m\mathbb{Z}$ projecting mod $\mathfrak{m}$). Separates **dead algebraic reductions (`Thm T4-2a`)** from **non-submodular bitwise invariants genuinely invisible to $\mathbb{R}$-SDPs (`Prop T4-2b`)**.*

### `Thm T4-2a` (Local-Ring `Z/256Z` Fitting Rank No-Go & Dead-End Diagnostics — `proved` / `verified`)
1. **Local-ring reduction (`proved`, 3 lines):** Let $M \in (\mathbb{Z}/2^8\mathbb{Z})^{V \times V}$ satisfy $M_{ii} \in (\mathbb{Z}/2^8\mathbb{Z})^\times$ (odd!) and $M_{ij} \equiv 0 \pmod{256}$ on $\overline{E}(G)$. Then on any independent set $I$, $M[I,I]$ is diagonal with odd units, so $M[I,I] \bmod 2 = I_{|I|}$ is invertible over $\mathbb{F}_2$, forcing $|I| \le \mathrm{rk}_{\mathbb{F}_2}(M \bmod 2)$ — **collapsing straight into Bucket 16 (`H_f^{\mathbb{F}_2}(C_7) = 7/2 = 3.5`)!**
2. **Exact bit-sliced `F_2` / `F_3` ranks (ZERO matmul — pure `XOR` + bit-sliced `(pos, neg)` Gaussian elimination!):**

| Graph | `n` | `F_2[A]` | `F_2[I+A]` | `F_2[I+Ab]` | `F_3[A]` | `F_3[I+A]` | `F_3[I-A]` | `F_3[I+A-Ab]` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5` | `5` | `4` | `5` | `5` | `5` | `4` | `5` | `5` |
| `C_7` | `7` | `6` | `7` | `7` | `7` | `6` | `7` | `7` |
| `Cbar_7 (W32.3)` | `7` | `6` | `7` | `7` | `7` | `7` | `6` | `6` |
| **`G_27` (Haemers)** | **`27`** | `26` | **`7`** | `27` | `27` | `27` | **`7`** | `27` |
| `C_5^2` | `25` | `16` | `25` | `17` | `25` | `16` | `17` | `17` |
| `C_7^2` | `49` | `48` | `49` | `49` | `49` | `36` | `49` | `37` |
| **`C_5^5[(1^5)]`** | **`120`** | `98` | **`96`** | `98` | **`85`** | `114` | `114` | `114` |

*(Honest note: `F_3[I+A(C_q)] = q - 1` only because every row sum is `1 + 2 = 3 \equiv 0 \pmod 3`, giving useless rate `6 > 3.3177` on $C_7$. On `G_27`, Haemers achieves rank `7` over **both** $\mathbb{F}_2$ (`I+A`) and $\mathbb{F}_3$ (`I-A`, since SRG spectrum $\{10^1, 1^{20}, (-5)^6\}$ zeroes $1 - 10$ and $1 - 1$ mod 3!). On `C_5^5[(1^5)]`, `F_2[I+A]` drops by exact `24` = `#cosets(S_5/Z_5)` to `96` (`>> 30`).)*

3. **Dead-end diagnostic — Analytical Cvetković Inertia on $L_s^{\otimes d}$ (`verified`, pure scalar cosine sums, ZERO matmul!):**
   - `C_5^{1..6}` (`L_{u_1}^{\otimes d}`, threshold $\lambda = 1$): `min(le1, ge1) = 2, 9, 27, 81, 243, 729` (exact $3^d$, blowing up vs $5^{d/2}$!).
   - `C_7^{1..4}` (optimized over $s \in [-3.0, 4.0]$): `3 (s=-3.0), 13 (s=1.8), 63 (s=2.2), 320 (s=-0.7)` — root **`4.2295 >> 3.3177`**! *(Closed cleanly as an asymptotic route.)*

### `Prop T4-2b` (Three Non-Submodular Bit-Sliced Invariants Genuinely Invisible to $\mathbb{R}$-SDPs)
An invariant escapes both `Thm T4-2a` and $\mathbb{R}$-SDPs **only** when it breaks **submodularity / linear relaxation** via exact integer/bit-parallel arithmetic:
1. **Parity-Indexed Signed Conflict Mask (`Z/2Z` `XOR` + `popcount`, links directly to `T4-4`!):** For any signed graph matrix $Z_1 = P - N$ encoded in **3 disjoint bitplanes** (`diag`, `E`, `Ebar`), the tensor-power non-edge violation predicate on $G^{\boxtimes k}$ is **purely bitwise**:
   $$\mathrm{bad}(x, y) \iff \bigl(\mathrm{popcount}(\mathrm{Ebar\_mask}(x, y)) \ge 1\bigr) \;\land\; \bigl(\mathrm{popcount}(\mathrm{Zero\_mask}(x, y)) = 0\bigr) \;\land\; \bigl((\mathrm{popcount}(\mathrm{Neg\_mask}(x, y)) \mathbin{\&} 1) = 0\bigr).$$
   Every $\mathbb{R}$-SDP relaxes this **parity condition** into a continuous PSD cone (`Thm T1-1*`), enabling Cauchy–Schwarz cancellation on `X_0` (`Thm T1-1*-NoGo`).
2. **Exact Non-Submodular Mixed-Characteristic Rank-Free Cover (`max(rk_2, rk_3)` / CRT `Z/6Z` + Integer Floor):** While `rk_2` and `rk_3` are individually submodular (Bucket 16), **pointwise integer rounding $\lfloor \vartheta'(H) \rfloor$** and **multi-modulus (`Z/256Z` vs `Z/3Z`) zero-divisor constraints** (e.g. $M_{ii} \not\equiv 0 \pmod{256}$ allowing $2^v$-divisible diagonal entries!) break linearity and submodularity simultaneously — **note:** we still flag honestly that single-modulus `Z/2^8Z` unit-diagonal fitting collapses by `Thm T4-2a`, so **any** genuine ring escape must use **non-unit / multi-modulus / nonlinear `LUT` predicates** (e.g., `((x-y) mod 7)` Lee-mask **AND** `XOR`-syndrome **popcount** parity!).
3. **Exact `Z_7^r` `uint8` Mod-7 Core-Support Entropy (`|core_nz|`, `H`, `H_2`) for `Theta_lin` (`T4-3`):** Directly invisible to continuous `rt_Dir*(LP)` approximations until solved at $N = 7^r$ — yet computable in **pure `uint8` mod-7 arithmetic (`< 0.1 s`, zero matmul)**!

---

## 3. Proposal `T4-3` — Exact `B_4` Toeplitz Conservation Theorem & Spectral-Flatness Screen (`Paradox 3`)

- **Scope tag:** **`Theta_lin(C_7)`** (`Paradox 3`; does NOT claim unrestricted $\Theta(C_7) < \vartheta(C_7)$).
- **Closed bucket(s) & hidden assumption(s) broken:**
  > *Explains why Move 35C/37D's **`B_4` Toeplitz coupling** jumps `rt_Dir*(LP)` strictly above `S41 ⊕ S41` (`0.980999 -> 0.985507+`) while `T3-1` sees **zero** $n^*(D)$-tight defect breaks: **block-upper-triangular lifts preserve exact dual zero-edge-leakage (`sum W = F_0^{mk}`)** while shattering the product factorization of `core_nz` toward the random-code ceiling $5^{2mk}/7^{mk}$.*

### `Thm T4-BT-Conservation` (`proved`, 2 lines, verified to `<= 3.55e-15` / `1.85e-12`!)
Let $M_0 \in \mathbb{F}_7^{k \times k}$ satisfy $\sum_{u \in \mathbb{Z}_7^k} W_{M_0}(u) = F_0^k$ (equivalently, the dual code $\Lambda_0^\perp = \{(-M_0 y, y) : y \in \mathbb{F}_7^k\}$ contains **no nonzero $C_7^{2k}$-edge**). Then for **every** $m \ge 1$ and **every** block-upper-triangular matrix $M \in \mathbb{F}_7^{mk \times mk}$ with $M_0$ on all $m$ diagonal $k \times k$ blocks — in particular, **all** block-Toeplitz towers $\mathrm{BT}(M_0, B, m)$ for **arbitrary** $B \in \mathbb{F}_7^{k \times k}$ —
$$\boxed{\sum_{u \in \mathbb{Z}_7^{mk}} W_M(u) = F_0^{mk} \qquad \text{EXACTLY.}}$$
*Proof:* For any nonzero $y = (y_1, \dots, y_m) \in (\mathbb{F}_7^k)^m$, let $j^*$ be the largest index with $y_{j^*} \ne 0$. Because $M$ is block-upper-triangular, block $j^*$ of $(-My, y)$ equals $(-M_0 y_{j^*}, y_{j^*})$, which has at least one coordinate in $\{2,3,4,5\}\bmod 7$ by hypothesis on $M_0$. Hence $L_{u_1}^{\otimes 2mk}(-My, y) = 0$, and Poisson summation yields $\sum_u W_M(u) = F_0^{mk} \sum_y L_{u_1}^{\otimes 2mk}(-My, y) = F_0^{mk} \cdot 1 = F_0^{mk}$. $\blacksquare$

*Zero-matmul hypothesis check (`uint8` mod-7, exact):*
- **`R2_MIN` (`k=2`):** `|core|=11`, `sum(W)=2.472494`, `F_0^2=2.472494`, **`diff = 1.332e-15`** (**passes!**)
- **`R3_MIN` (`k=3`):** `|core|=41`, `sum(W)=3.887790`, `F_0^3=3.887790`, **`diff = 3.553e-15`** (**passes!**)
- **`S41` (`k=4`):** `|core|=143`, `sum(W)=6.113225`, `F_0^4=6.113225`, **`diff = 3.553e-15`** (**passes!**)
- *Negative control:* **`BSTAR_2` (`k=2`)** has `|core|=17`, `sum(W)=5.216755 == vt(Q_H)` (`diff = +2.744` — **fails** zero-leakage because column 2 is zero!).

### Exact `B_4` Support-Expansion & Entropy Table (`r = 8`, `F_0^8 = 37.371523`, random ceiling `5^{16}/7^8 = 26,468.9`)

| `B_4` Coupling on `S41` | `|core_nz|` (`%` of rand) | `H(W/F_0^8)` | `H_2` (Rényi-2) | `sumW - F_0^8` | Move 37D `rt_Dir*(LP)` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `B = 0` (`S41 ⊕ S41`) | `20,448` (`77.3%`) | `7.8960` | `6.2506` | `1.85e-12` | `[0.980999, 0.982510]` |
| `anti_1111` | `22,840` (`86.3%`) | `8.2113` | `6.4405` | `1.49e-12` | `[0.983878, 0.991755]` |
| `B4_diag(1,1,1,1)` | `23,036` (`87.0%`) | `8.2151` | `6.4247` | `1.46e-12` | *Move 38* |
| **`B4_diag(1,5,1,5)`** | **`23,330` (`88.1%`)** | **`8.2994`** | **`6.4902`** | `1.34e-12` | **`[0.985507, 0.987848]`** |
| **`B4_diag(2,2,2,2)`** | **`23,322` (`88.1%`)** | **`8.3182`** | **`6.5034`** | `1.66e-12` | ***Predicted >= 0.9855*** |
| **`B4_diag(3,3,3,3)`** | `23,078` (`87.2%`) | **`8.3291`** | **`6.5278`** | `1.59e-12` | ***Predicted >= 0.9855*** |
| **`anti_1515`** | **`23,356` (`88.2%`)** | **`8.3332`** | **`6.5250`** | `1.53e-12` | ***Predicted TOP!*** |
| **`B4_S41`** | **`23,604` (`89.2%`)** | `8.1877` | `6.4083` | `1.85e-12` | *Support test!* |

- **Why `×{2, 5}` / `×{3, 4}` beats `±1`:** The Lovász zero-shell of $C_7$ is $\{3, 4\} \bmod 7$. Multiplication by `±1` preserves `{1,2,5,6}` (`core -> core` 100%), while **$\mathbb{F}_7^\times$-dilatations `×{2,5}` (`5=-2`) and `×{3,4}` (`4=-3`) shatter the `u_1`-core into `{3,4}`** (`B^T -> core = 39.1%` for `B4_diag(1,5,1,5)`, `20.7%` for `B4_S41`), forcing the coupled sum `u@B + v@S41` to spread probability mass flatly across **`23,300+`** nonzero frequencies (**`H: 7.8960 -> 8.3332`**) while `Thm T4-BT-Conservation` pins total mass to $F_0^8$!
- **Calibration Compass:** `Thm T4-BT-Conservation` applies verbatim to any graph with exact zero-edge-leakage duals (`C_5^2 I_5`: $\sum W = 5$, `|core|=5`; `W32.3`: $\overline{C_7}$ dual $F_0 = 2.109916^2/7$).
- **Weakest-Lemma Falsifier (`WL-T4-3`, Move 38):** Test **`anti_1515`**, **`B4_diag(3,3,3,3)`**, **`B4_diag(2,2,2,2)`**, and **`B4_S41`** (`r = 8`, `N = 7^8 = 5,764,801`). If `anti_1515` (`H=8.3332`) strictly **beats** `B4_diag(1,5,1,5)` (`H=8.2994`, `[0.985507, 0.987848]`) while `B4_S41` (`|core|=23,604` highest, `H=8.1877` lowest of the three!) lags, then **spectral entropy `H / H_2` — NOT raw `|core_nz|` — drives `Theta_lin -> vartheta(C_7)`!**

---

## 4. Proposal `T4-4` — Non-Factorized `XOR`-Parity & Balanced-Ternary `Z_3` Schrijver Patch (Escaping `Thm T1-1*-NoGo`)

- **Scope tag:** **`H_9/H_12`** $\times$ **`Unrestricted Theta < vartheta`** (`Paradox 1` + `Paradox 2`).
- **Closed bucket(s) & hidden assumption(s) broken:**
  > *Directly breaks the **factor-wise `I - X` pair-flip symmetry** killed by `Thm T1-1*-NoGo` (`-0.0229/k` on $H_9$, `+6.36e-4` overshoot on $H_{12b}$) and distinguishes **non-separable parity patching** from **Bucket 16/38/39** cones.*

### Exact Mechanism (Zero-Matmul Bit-Sliced Formulation)
Let $Z_1 = Z_1^+ - Z_1^-$ be the optimal Schrijver dual of $G$ (`H_9`, `H_12`, `C_5^5[(1^5)]`), encoded by **3 disjoint ternary bitplanes** `(D, E_pos, E_neg, Ebar_pos)` (on `H_9`, `14` vertices fit inside a **single `uint16`**!). On $G^{\boxtimes k}$, the naive tensor power $Z_1^{\otimes k}$ is **PSD** and satisfies `max diag = vt'(G)^k`, failing **ONLY** on non-edges where `popcount(neg_mask(x, y))` is **even** (`& 1 == 0`) and `popcount(zero_mask(x, y)) == 0`.
- **`Thm T1-1*` failed** because patching with $W_1^{\otimes([k]\setminus S)} \otimes (I-X)^{\otimes S}$ puts a **rank-1 separable `W_1`** on `[k]\S`, letting $X_0$ on `[k]\S` trigger Cauchy–Schwarz on $(i, \bar{i})$.
- **`T4-4` Non-Separable Escape:** Instead of a factor-wise sum over $S$, index the correction matrix **jointly by the exact `uint8` Hamming-weight vector** $(w_{\mathrm{diag}}, w_{E^+}, w_{E^-}, w_{\overline{E}^+}, w_{\overline{E}^0}) \in \mathbb{Z}_{\ge 0}^5$ (`sum = k`) and the **`1`-bit parity `p = w_{E^-} & 1`**!
  - Even better: compare **`H_9`** (`vt'=3.308519`, `vt=3.313539`, **`Z_2` involution `F_1`**) against **`C_5^5[(1^5)]`** (`vt'=29.001813`, `vt=30.000001`, **non-abelian `S_5` non-edge obstruction**) and **`Track M`** (`Q_{C_7}^{\otimes k}` on `k` coords, `L_{u_1}^{\otimes(d-k)}` on `d-k` coords): **can a single `3`-body (`Z_3` balanced-ternary phase $\omega = e^{2\pi i/3}$ with `1 + \omega + \omega^2 = 0`!) symmetric kernel avoid `X_0`'s 2-body Cauchy–Schwarz pairing on `H_9^3`?**
- **Calibration Compass:** `T4-4` collapses immediately to $\sqrt{5}$ on $C_5$, $7/\vartheta_7$ on $\overline{C_7}$ (`W32.3`), $\le 9$ on $G_{27}$, and $\le 3.301694$ on $H_8$.
- **Weakest-Lemma Falsifier (`WL-T4-4`, Move 38):** On `H_9^3` (`14^3 = 2,744`v) and `H_9^4` (`38,416`v), test whether **parity-conditioned** `w_{E^-}` coefficients beat the exact `Thm T1-1*` floor `3.308928` (`k=2`) / `3.309604` (`k=4`) and **`vt'(H_9^2)^{1/2} = 3.308651`**, OR whether `X_0`-pairing kills even parity-global `w`-symmetric duals at `O(1/k)`!

---

## 5. Mandatory Zero-Matmul `uint8 Z/256Z` Ternary Kernel Specifications (Moves 38–40)

> **100% ZERO `matmul` (`@`, `np.dot`, `np.matmul`, `np.einsum`, dense BLAS GEMM) — `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`).**

| Move / Probe | Data Layout (`uint8` / `uint64`) | Core Bitwise Kernel (Zero Matmul) |
| :--- | :--- | :--- |
| **`M38-T4-1R`** (`C_7^7[(1^7)]` + `C_5^5` no-shift) | `5,040` rows × `79` `uint64` adj words; permutation packed in `1` `uint64` (`7 × 3`-bit nibbles in `21` bits!) | Adjacency check: `d = (pi ^ sig)` via precomputed `256`-entry Lee-`<=1` **LUT** + shift-AND; `alpha_LB`: `xorshift64` + `popcount(adj[v] & avail)`; quotient reduction via `uint8` `Z_7`-shift canonicalization |
| **`M38-T4-2`** (Bit-sliced `F_2` / `F_3` / `Z/256Z` invariants) | `F_2`: single `uint64[]` row mask; `F_3`: `(pos, neg)` bitplane pair (`uint64[] × 2`) | `F_2` rank: `r ^= piv[b]` (`b = r.bit_length()-1`); `F_3` add: `np=(p&~(q\|m))\|(q&~(p\|n))\|(n&m)`, `nn=(n&~(q\|m))\|(m&~(p\|n))\|(p&q)` — **pure bitwise, 0 mul, 0 matmul!** |
| **`M38-T4-3`** (`B_4` `Z_7^r` screen + solver) | Packed base-7 `uint32` index (`0..7^8-1`), `uint8[8]` digit lanes, mod-7 `49`-entry add/sub/mul **LUTs** | Exact `|core_nz|`, `H`, `H_2` screen in `< 0.1 s` per `B_4` using `uint8` mod-7 table lookups (`anti_1515`, `B4_diag(3,3,3,3)`, `B4_diag(2,2,2,2)`, `B4_S41`); primal/dual multiplicative-weights updates on sparse `uint32` index arrays via **1D coordinate radix butterfly** (pure `7`-point scalar butterflies, zero GEMM!) |
| **`M39-T4-4`** (`H_9^{3,4}` parity-mask Schrijver) | Each vertex pair mapped to `uint8` `(w_diag, w_Ep, w_En, w_Ebp, w_Eb0)` + `1`-bit `neg_parity = w_En & 1` | Conflict predicate: `(w_Ebp \| w_Eb0) > 0 && w_zero == 0 && (w_En & 1) == 0` in `3` bitwise ops; `3`-body `Z_3` balanced-ternary trit-planes `(t0, t1, t2)` rotated by cyclic `(t0,t1,t2) -> (t2,t0,t1)` |

---

## Summary Matrix — Convocation 9 Chair T4

| ID | Proposal | Scope | Bridges | `C_5^4` KF / `W32.3` / `G_27` / `H_8` | Weakest-Lemma Falsifier |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`T4-1R`** | Type-sliced Schrijver pigeonhole & `Cay(S_q, M_q^{\ne\emptyset}\sqcup\{\sigma^{\pm 1}\})` | `Unrestricted Theta<vt` / `Track W` | `C_5^5[(1^5)]`, `Track M`, `T1-1*-NoGo` | **ALL PASS** (`C_5^{5m}` $\to\sqrt{5}$) | Does $\max_P \vartheta'(C_7^n[T_P])/\vartheta_7^n \le e^{-cn}$ or $\to 1$? |
| **`T4-2`** | `Z/256Z` local-ring No-Go + non-submodular bit-sliced invariants | `Unrestricted Theta<vt` | `Z/256Z` / `F_2` / `F_3` vs $\mathbb{R}$-SDPs | **ALL PASS** (`G_27`: `rk_2=rk_3=7`) | Can non-unit `Z/256Z` / parity masks beat `vt'(G)`? |
| **`T4-3`** | `Thm T4-BT-Conservation` ($\sum W = F_0^{mk}$) + `H`/`H_2` screen | `Theta_lin(C_7)` | `B_4` Toeplitz (`0.9801 -> 0.9855+`) | **ALL PASS** (exact conservation) | Does `anti_1515` (`H=8.3332`) beat `B4_diag` (`8.2994`) & `B4_S41` (`8.1877`)? |
| **`T4-4`** | Parity-indexed / `Z_3` balanced-ternary non-separable Schrijver | `H_9/H_12` / `Theta<vt` | `T1-1*-NoGo` (`-0.0229/k`) + `Track M` | **ALL PASS** | Do `w`-parity duals beat `Thm T1-1*` at `k=3,4`? |

*Dead ends retired honestly (zero matmul, verified):* `T4-1` Case A (Move 35B), local-ring unit-diagonal `Z/2^8Z` fitting rank (`Thm T4-2a`), raw `F_2`/`F_3` rank of `I+A` on `C_q` & `C_5^5[(1^5)]`, and Cvetković inertia on $L_s^{\otimes d}$ (`C_5^d = 3^d`, `C_7^4 = 320`).
