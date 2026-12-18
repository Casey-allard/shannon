# Wedge B — Stage 20 Cycle 1 (`S20-UB2` + `S20-DIAG-2`)

**Author:** `@alg-tensor-inventor` · CPU only · probes in `research/02_discovery_stages/stage20/probes/wb_*.py` (+ `.log`).

## 0. Summary for the coordinator

Nothing certified moved. Window `3.258840066218353 ≤ Θ(C_7) ≤ 3.317667207395` and `108 ≤ α(C_7^4) ≤ 112`
(C++) / `114` (Lean) are unchanged.

| Track | Result | Status |
|---|---|---|
| B2 product indep_zero tensors | **Thm B2.1**: ⊗-stable ⇒ a never-separated coordinate pair ⇒ `SR ≥ minrk ≥ 3.5^d` (all `m`, slice rank) | proof complete, Lean target |
| B2 char-7 polynomial method | **Thm B2.2**: certificate degree `≥ max(4,2(m−1))·d` ⇒ monomial bound rate `≥ 4.80`; also fails the `C_5` gate (`≥ 3.03 > √5`) | proof complete, closes the route |
| B2 non-product, fixed `d` | min SR = minrk on `C_5, C_7, C_7^c, C_5^2`; `C_7^2`: `≥ 14` (minrk_R ≈ 15) | kill-switch fired (`≥ 11`); Conj. B2.3 `SR ≥ minrk` |
| B1 NCBC | Prop B1.1 reduction (an `svc`, window `r k² ∈ [107,120]`). Numerics: d=1→2 best bound 17 > 11.007; d=2→4 every window run ~50% of pairs violated | Wall 32 micro-gap closed (numerical + reduction) |
| B3 `α(C_7^4) ≤ 111` | Exact case split (1,016 anchors + Case III). Lemma B3.1: anchor LP stays 115.5. Lemma B3.2: Case III LP is exactly 112 and no substructure-cut LP can go below without containing the theorem. CP-SAT UNKNOWN at 600 s / 1200 s; C++ band-chain OOM at `D_max = 7` | not certified; Cycle-2 plan given |

**Lean targets for `@formal-verifier-20`:** B2.1 at `m = 3` (generalises `cliqueTensor_sliceRank_ge_minrank_algClosure`
from clique tensors to the class `P_{23}`, plus the 3-witness dichotomy). B3.2 averaging lemma (finite sums over
`Z_7^4`). B2.2 is clean on paper (Alon CN reduction), but Lean needs multivariate interpolation, so it is optional.

## B2. Independent-vanishing tensors and the polynomial method

**Setting.** `G` a graph on `V`. An `m`-tensor `T : V^m → F` is *indep_zero* if `T(u,…,u) ≠ 0` for every `u` and
`T(v) = 0` whenever `range(v)` is an independent set of size `≥ 2`. Restricting `T` to `A^m` for an independent
set `A` gives a diagonal tensor, so Tao's lemma yields `α(G) ≤ SR(T)`. Clique tensors (Wall 15) are the special
case "vanish on all non-cliques".

Notation: for `t = (t_1..t_m) ∈ V^m`, `sep(t)` = set of coordinate pairs `{i,j}` with `t_i ≠ t_j` non-adjacent.
`≃` = equal or adjacent.

### Thm B2.1 (⊗-stability dichotomy and minrank collapse) — proof complete (slice rank, all `m ≥ 2`)

*(a) Dichotomy.* If `T` is indep_zero on `G` and `T^{⊗D}` is indep_zero on `G^{⊠D}` for `D = C(m,2)`, then some pair
`{i,j}` lies in no `sep(t)`, `t ∈ supp T`. *Proof.* Otherwise pick witnesses `t_p ∈ supp T` with `p ∈ sep(t_p)` for
every pair `p`. The `m`-tuple `v` of `G^{⊠D}` with coordinates `v_i = (t_p[i])_p` has every pair separated in
coordinate `p`, so `range(v)` is an independent `m`-set, yet `T^{⊗D}(v) = Π_p T(t_p) ≠ 0`. ∎
Consequently `T(v) = 0` whenever `v_i ≠ v_j` are non-adjacent (class `P_{ij}`). Being indep_zero adds, for
`m = 3`, the condition `T(x,y,y) = 0` for `x ≠ y` non-adjacent. `P_{ij}` is closed under `⊗`: a separating
coordinate of `(v_i, v_j)` in `G^{⊠d}` is a coordinate where the factor vanishes.

*(b) Collapse.* Every ⊗-stable indep_zero `m`-tensor satisfies `SR(T) ≥ minrk_F(G)` (any field; pass to
`\bar F`). *Proof by induction on `m`.* `m = 2`: indep_zero 2-tensors are exactly Haemers-fitting matrices.
`m ≥ 3`: let `{i,j}` be the never-separated pair and write `T = Σ_k Σ_l f_{k,l}(x_k) g_{k,l}(x_{−k})` with
`r_k` slices in coordinate `k`. Put `W_k = span(f_{k,·})^⊥` for `k ∉ {i,j}` and
`Y_bad = { y : T(·,…,·, y, y) ≡ 0 on ⊗_{k∉ij} W_k }` (`y` placed in coordinates `i, j`).
- For generic `w_k ∈ W_k`, `N(y,z) = T(w,…,w, y, z)` (coordinates `i,j` free) vanishes for `y ≠ z` non-adjacent
  (never separated), has `N(y,y) ≠ 0` for `y ∉ Y_bad`, and `rank N ≤ r_i + r_j` (coordinate-`k ∉ ij` slices are
  killed, coordinate-`i`/`j` slices become rank one). So `minrk(G[V∖Y_bad]) ≤ r_i + r_j`.
- For `y ∈ Y_bad`, `T(·,…,y,y) ∈ Σ_{k∉ij} W_k^⊥ ⊗ (rest)`, so `T'(x_{k∉ij}, y) := T(…, y, y)` on `Y_bad` is an
  `(m−1)`-tensor with `SR(T') ≤ Σ_{k∉ij} r_k`; it is indep_zero and ⊗-stable (`T'^{⊗d}` is the restriction of
  `T^{⊗d}` to `v_i = v_j`). Induction: `minrk(G[Y_bad]) ≤ Σ_{k∉ij} r_k`.
- `minrk` is subadditive over vertex partitions (block-diagonal fitting matrix). Sum: `minrk(G) ≤ SR(T)`. ∎

*Corollary.* For every indep_zero tensor `T` on any base `G^{⊠d_0}` whose powers stay indep_zero,
`SR(T^{⊗k}) ≥ minrk(C_7^{⊠ d_0 k}) ≥ 3.5^{d_0 k}` (Wall 2 / `MinrankLower.lean`). **Every product (⊗-power)
slice-rank family is a Wall-15/Wall-2 twin**, regardless of non-zero values on mixed triples such as `(0,1,2)`.
(Partition rank for `m ≥ 4` is NOT claimed.)

### Thm B2.2 (grid-Nullstellensatz degree barrier) — proof complete

Let `F` be any field and label `Z_7 ↪ F` injectively. Suppose a polynomial `P(x^{(1)},…,x^{(m)})`,
`x^{(s)} ∈ F^d`, of total degree `D` restricts on `(Z_7^d)^m` to an indep_zero tensor of `C_7^{⊠d}`. Then
`D ≥ max(4, 2(m−1)) · d`.
*Proof.* Fix `x_0`. (i) `f(u) = P(x_0, x_0+u, x_0, …, x_0)` on the grid `S = {0,±2,±3}^d`: every `u ∈ S∖0`
has a coordinate in `{±2,±3}`, so `{x_0, x_0+u}` is an independent pair and `f(u) = 0`; `f(0) ≠ 0`. Reducing `f`
modulo `Π_{s∈{0,±2,±3}}(u_i − s)` does not raise degree and yields the unique reduced interpolant
`f(0)·Π_i L_0(u_i)`, `deg L_0 = 4`, so `D ≥ 4d`. (ii) `g(u_1,…,u_{m−1}) = P(x_0, x_0+u_1, …, x_0+u_{m−1})` on the
grid `({0,2,4}^d)^{m−1}`: `{0,2,4}^d` is independent in `C_7^{⊠d}`, so every tuple with some `u_s ≠ 0` has
independent range of size `≥ 2` and `g = g(0)·δ_0` there; the reduced interpolant has degree `2(m−1)d`. ∎

*Corollary.* The Ellenberg–Gijswijt / Naslund–Sawin monomial count `SR ≤ m · #{α ∈ {0..6}^d : |α| ≤ D/m}` has
exponential rate at least `rate(max(4,2(m−1))/m)` where `rate(β) = inf_t (Σ_{k=0}^{6} t^k)/t^β`:
`m=2: 6.156`, `m=3: 4.801`, `m=4: 5.185`, `m=5: 5.402`, `→ 6.16`. All exceed `3.5 > ϑ(C_7) = 3.3177`.
The same argument on `C_5` (grid `{0,±2}`, IS grid `{0,2}`) gives `D ≥ 2d` and rate `≥ 3.034 > √5`, so the method
also **fails the `C_5` gate**; on `C_7^c` it gives `≥ 3.065 > ϑ(C_7^c)`.
**The char-7 quadratic-residue polynomial method (`(x_i−y_i)^2 ∈ {2,4}`) is dead on arrival.**

## B2 numerics — minimum slice rank of indep_zero 3-tensors (`wb_b2_minsr.py`, `wb_b2_minrk.py`)

L-BFGS over all splits `(r1,r2,r3)` with diag normalised to 1 (WLOG by per-vertex rescaling of coordinate 1).
"Residual ≈ k^{1/2}" means about `k` diagonal entries could not be kept. A residual that tends to 0 only with
diverging parameters does not count as existence (free entries may blow up). Values over `R`.

| graph | α | ϑ | min SR(indep_zero) found | minrk_R found | verdict |
|---|---|---|---|---|---|
| `C_5` | 2 | 2.236 | 3 (r=2: resid 0.032, norms ~60) | 3 | SR = minrk |
| `C_7^c` | 2 | 2.110 | 3 (r=2: 0.015, divergent) | 3 | SR = minrk |
| `C_7` | 3 | 3.318 | 4 (r=3: 0.073) | 4 | SR = minrk |
| `C_5^2` | 5 | 5 | 8 (r=7: resid 1.000, one diagonal lost) | 8 (r=7: 0.098) | SR = minrk |
| `C_7^2` | 10 | 11.007 | ≥ 14 (r=10: 3.23, 11: 2.83, 12: 2.46, 13: 1.74, 14: 1.42; r=15 near-feasible 0.098) | 15 (r=14: resid 1.000) | SR ≥ minrk-range; **kill-switch fired** (≥ 14 ≫ ϑ² = 11.007) |

(The `d=1` rows reproduce Stage-12 `test_is_vanishing_sr.py`: `SR = 3,4,3`.)
**Observation / Conjecture B2.3.** On every tested graph, dropping ⊗-stability (allowing non-zero entries on
mixed triples) does not lower the slice rank below the Haemers minrank. Conjecture: `SR(T) ≥ minrk(G)` for every
indep_zero 3-tensor. If it holds, the whole independent-vanishing slice-rank family is bounded below by
`minrk(C_7^{⊠d}) ≥ 3.5^d`, product or not. Status: proved for the ⊗-stable class (B2.1), open in general.

## B1. NCBC kill-switch (`wb_b1_ncbc.py`)

Model (the most general 2×2-block lift): base vertex `x` ↦ block `U_x ∈ R^{k×2}`, so the block Gram
`M(x,x') = U_x^T U_{x'}` is an arbitrary non-normal 2×2 matrix (unipotent and Heisenberg types included). Lift to
`G_0 ⊠ G_0` with a general PSD readout `Q_2 = Σ_{s≤r} q_s q_s^T` on `C^2⊗C^2`:
`K((x,y),(x',y')) = Σ_s Tr(Q_s^T M(x,x') Q_s M(y,y')^T)`. This is exactly the Gram matrix of the features
`φ_s(x,y) = U_x Q_s U_y^T`.

**Prop B1.1 (reduction).** (i) A valid NCBC lift is a strict colouring of `\overline{G_0^{⊠2}}`, so it is an `svc`
instance (Wall 32 scope) with `rank K ≤ r k^2`. (ii) Rank-one (separable) `q_s` factor into scalar Schur
products, and these are killed by sign (`(−)(−) > 0` on doubly non-adjacent pairs). (iii) For `C_7^2 → C_7^4`,
beating `ϑ^4 = 121.15` needs `rank K ≤ 120`, while `α(C_7^4) ≥ 108` forces `rank K ≥ 107`. So the only windows
are `r k^2 ∈ [107,120]`: `(k,r) = (6,3)`, or larger `(k,r)` with rank deficiency. Such a lift would itself prove
`α(C_7^4) ≤ 121`, a finite statement, and by C2.x it bounds nothing asymptotically unless it iterates.

**Numerics (hinge loss on all non-adjacent pairs, L-BFGS, margins 0.05 → 0.005):**
- Toy `C_7 → C_7^2` (980 non-adjacent pairs; must beat `ϑ^2 = 11.007`, i.e. rank ≤ 10): `(k,r)=(3,1)` (9 features)
  fails with 419 violated pairs. The smallest valid lift found is `(4,1)`, rank 16, bound 17. **Fails.**
- Target `C_7^2 → C_7^4` (2,785,160 non-adjacent pairs): `(6,3)` (108 features) leaves 1,316,481 violated pairs,
  max cosine 0.990. **Fails.** Larger feature counts (validity at any rank): `(11,1)` (121 features): 1,288,717 violated, max cos 0.996; `(8,2)` (128 features): 1,385,032 violated, max cos 0.988. Beyond the window: `(10,2)` (200 features):
939,721 violated, max cos 0.024; `(8,4)` (256 features): 697,191 violated, max cos 0.012. So even at 2× the window
no valid lift appears (the max cosine only creeps toward 0⁻). Validity needs a narrow-band (near-flat) base colouring, and by Thm C2.1/C2.2 that forces base dimension ≥ ϑ(C_7^2), so `k ≳ 11–16` and features ≫ 121.
- **Verdict:** NCBC with fixed 2×2 blocks does not even produce a valid colouring in the ϑ-window. Wall 32's last
  micro-gap is closed numerically. The structural reason is Prop B1.1: NCBC is an `svc`, and the window
  `[107,120]` lies within 1.12× of the true `α(C_7^4)`.

## B3. Exact `α(C_7^4) ≤ 111` (`wb_b3_cpsat.py`, `wb_b3_lp.py`, `engines/wb_b3/`)

**Exact case split (complete).** Stage-12 taxonomy: at `N = 112`, `[16]^7` is the unique slice profile with no
`33`-band. So `α(C_7^4) ≤ 111` ⇔ (I) all 1,016 anchored instances (axis-0 slices `S_0 ⊔ S_1 = R_o`, `R_o` an
`Aut(C_7^3)`-orbit representative, total `≥ 112`) are UNSAT, and (II) Case III (all 28 3-D slices on all 4 axes
equal 16) is UNSAT.

**Measured (CPU, shared box, load ≈ 45):**
| model | LP (cliques + 33-bands + 10-boxes + 3-tubes) | CP-SAT (8 workers) |
|---|---|---|
| free | 115.500 | — |
| anchored, orbit 0 | **115.500** | UNKNOWN @ 600 s |
| anchored, orbit 500 | **115.500** | — |
| Case III | **112.000** (tight) | UNKNOWN @ 1200 s |
| band-chain C++ (`u2_refute_n113` with `D_max = 7`, `[16]^7` skipped) | — | OOM-killed in < 2 min (split list explodes at `D_max = 7`) |

**Lemma B3.1 (anchor LP collapse).** Fixing a `33`-band leaves the LP at `115.5`: the remaining five slices carry
`82.5 = 5 × 16.5` uniformly. Anchoring a band buys nothing at the LP level, so every anchored instance has to be
won by branching.

**Lemma B3.2 (uniform-point circularity for Case III).** The uniform point `x ≡ 16/343` satisfies every Case-III
equality and every substructure cut `x(A) ≤ α(A)` (symmetric or not) with `α(A)/|A| ≥ 16/343`. If some
`A ⊆ C_7^4` had `α(A)/|A| < 16/343`, then averaging over the transitive translation group `Z_7^4` would give
`α(C_7^4) ≤ 2401 α(A)/|A| < 112` directly. So **no LP built from substructure cuts can kill Case III unless one
of its cuts already implies the theorem**. Every Case-III proof must break symmetry, for example by fixing one 16-slice (Stage-12
`F_1`, LP < 112 on 24/24 samples). The enumeration of all 16-slices of `C_7^3` up to `Aut` (order 16,464) is the
load-bearing open cost.

**Verdict:** no certificate this cycle. Kill-switch fired (anchored instance > 10 min with 8 workers, ×1,016).
Cycle-2 plan: (a) a streaming per-orbit rewrite of the band-chain solver (no global split list), with chaining
through 32-bands; (b) Case III by `F_1` branching over canonical 16-slices, with an LP pre-filter
(`slice ≤ 16` + 3-tubes), after counting the 16-slice orbits.

## Files (all under `research/02_discovery_stages/stage20/`)
- `probes/wb_b2_minsr.py` + `wb_b2_minsr_small.log`, `wb_b2_minsr_c5x2.log`, `wb_b2_minsr_c7x2.log`, `wb_b2_minsr_c7x2_hi.log`
- `probes/wb_b2_minrk.py` + `wb_b2_minrk.log`
- `probes/wb_b1_ncbc.py` + `wb_b1_ncbc_d1.log`, `wb_b1_ncbc_d2.log`
- `probes/wb_b3_cpsat.py`, `probes/wb_b3_lp.py`
- `engines/wb_b3/wb_refute_n112.cpp` (copy of `search/upper/u2_refute_n113.cpp`; `[16]^7` skip patch and 16-thread cap; binary deleted) + `n112_run.log`
- Hygiene: no ELF binaries, `.pyc`, `__pycache__` or `/tmp` use (g++ was rerun with `TMPDIR` local and `-pipe` after `/tmp` refused).
