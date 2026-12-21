# qd-p4-w02 — Fractional Haemers over F_3 at strong powers k >= 3 (independent exact certificate + multiplicativity kill audit)

**Agent:** qd-pod4/qd-p4-w02
**Write dir:** `runs/round1/pod4_upper_frontiers/agents/qd-p4-w02/` (only files written)
**Status:** ALL_CHECKS_PASS; **honest verdict: KILL as an upper-bound frontier** (closed at
`(7/2)^k > theta(C7)^k` for every finite k; no finite-k dip; no open survivor).
**Run command:**
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_f3_fractional_haemers.py > captured_output.json`

---

## 1. Assignment and screening against closed buckets

Assigned mechanism: fractional Haemers bound `H_f^F` over `F_3` at blowup/power `k >= 3`,
with an independent re-derivation of multiplicativity, exact `F_3` certificates, and a screen
of characteristic-3 / block / asymmetric variants for closure breaks.

* **Bucket 16 (CLOSED)** — fractional/non-commutative Haemers `H_f^F`:
  exact submodularity/subspace proof `H_f^F(C_7) = 7/2` over every field and every division
  ring; `k=2` realization. Our work **re-verifies** this independently over `F_3`:
  explicit `(s,d) = (2,7)` subspace representation and the exact dimension chain of the
  subspace lower bound on that explicit representation. No assumption of Bucket 16 is broken.
* **Bucket 28 (CLOSED)** — Bukh–Cox multiplicativity: `H_f^F(G ⊠ H) = H_f^F(G)·H_f^F(H)`
  forces `minrk_F(C_7^⊠k) >= ceil((7/2)^k)` over every field and division ring.
  We **re-derive both directions** of the multiplicativity theorem (Section 3 below;
  the lower-bound direction is the substantive one). No assumption of Bucket 28 is broken.
* **exp168–173:** **not present in this checkout** (no scripts, JSON, or reports; the strings
  occur only in the campaign briefs/roster and in other pods' outputs, which were not read).
  The numbered prior artifact exp107 is also absent; the read-only prior sources used are
  `research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/` (Theorem A21.1/A21.2
  and `verify_cycle21_algebra.py`) and `ShannonC7/StructuralBounds.lean` (`FracHaemersRep`,
  `fracHaemers_oddCycle`, `FracHaemersRep.prod`), plus the published Bukh–Cox paper
  (arXiv:1802.00476) for the multiplicativity statement/proof.

## 2. Exact F_3 certificates

Convention (matches `ShannonC7/StructuralBounds.lean`): a fractional Haemers
`(s,d)`-representation of `G` over `F` assigns `A_v in F^{s×d}`, `B_v in F^{d×s}` with
`A_v B_v` invertible and `A_u B_v = 0` whenever `u ≠ v` are non-adjacent; the value is
`d/s`. When `A_v B_v = I_s` it is Bukh–Cox's `(n,d)=(d,s)` representation.

### 2.1 Vertex blowups `C_7[Kbar_k]` (fitting matrices, exact `F_3` ranks)

For each `k = 1..8` we build an explicit clique cover of `C_7[Kbar_k]` of size
`ceil(7k/2)` (paired copies `(v,2t)~(v+1,2t+1)`; leftover copy covered by a near-perfect
matching of `C_7` when `k` is odd), the incidence matrix `B`, and the fitting matrix
`M = B B^T` over `F_3`. Direct exact mod-3 Gaussian elimination gives:

| k | vertices | cliques | rank_F3 = rank_F2 = rank_F5 = rank_F7 | rank/k | rank/k − 7/2 |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 4 | 4 | 4 | 1/2 |
| 2 | 14 | 7 | 7 | 7/2 | 0 |
| 3 | 21 | 11 | 11 | 11/3 | 1/6 |
| 4 | 28 | 14 | 14 | 7/2 | 0 |
| 5 | 35 | 18 | 18 | 18/5 | 1/10 |
| 6 | 42 | 21 | 21 | 7/2 | 0 |
| 7 | 49 | 25 | 25 | 25/7 | 1/14 |
| 8 | 56 | 28 | 28 | 7/2 | 0 |

The same explicit matrix has the same rank over `F_2, F_5, F_7` (field-independence check).
Every quotient `rank/k >= 7/2`; equality at even `k`, strictly larger at odd `k`.
So **no finite vertex-blowup value dips below 7/2**, let alone below `theta(C_7)`.

### 2.2 `k=1` single-graph certificate over `F_3`

* `s=1` Haemers fitting matrix `M_1` for `C_7`: diagonal 1, zero on non-edges,
  **rank_F3 = 4**. (Value 4 > 7/2, as expected for the integral bound.)
* `(s,d) = (2,7)` **fractional certificate**: `M_2` is the explicit `14×14` fitting matrix
  for `C_7[Kbar_2]` with `2×2` blocks (`I_2` on the diagonal, zero on the 14 directed
  non-edge blocks), **rank_F3 = 7**, hence value `7/2`.
  Factor `M_2 = B_2 B_2^T` with `B_2` `14×7` (columns the 7 cliques). Setting
  `A_v[i][r] = B_2[2v+i][r]` (`2×7`) and `B_v[r][j] = B_2[2v+j][r]` (`7×2`) gives explicit
  matrices with
  `A_u B_v = I_2` for all 7 vertices and `A_u B_v = 0` for all 14 directed non-edges.
  All 49 blocks are checked exactly mod 3 in `verify_f3_fractional_haemers.py`; the 7
  diagonal blocks are exactly `I_2` and every non-edge block is zero. Explicit entries are
  in `captured_output.json` (`k1_certificate.explicit_A_v_rows`).
* **Lower bound `7/2` re-verified on the explicit representation.** With
  `X_v = colspace(B_v) subset F_3^7` (`dim = 2`), exact rank computations give:
  `dim(X_0 ∩ X_1) = 2+2−3 = 1`, `dim(X_1 ∩ X_6) = 2+2−4 = 0`,
  `dim(X_0 ∩ X_6) = 2+2−3 = 1`, every maximal independent triple
  `{0,2,4}, {0,2,5}, {1,3,5}, {1,3,6}, {2,4,6}` spans dimension `6 = 3·2`.
  The A21.1 chain then reads `dim X_0 = 2 >= 1+1 = 2`, i.e. `7 >= 4d − dim(X_0∩X_1)`
  and `d >= 2((k+1)d−n)` at `d=2,n=7`: `2 >= 2`. The general subspace/submodularity
  argument is field-independent (uses only non-degeneracy of the standard dot product over
  every field, in particular characteristic 3), so together with the explicit
  representation above: **`H_f^{F_3}(C_7) = 7/2` exactly.**

## 3. Multiplicativity — independent re-derivation (both directions)

Let `G,H` be finite graphs and `F` any field.

**Upper bound `H_f(G ⊠ H) <= H_f(G) H_f(H)` (tensor/Kronecker product).**
If `(A_v,B_v)` is an `(s_1,d_1)`-representation of `G` and `(A'_w,B'_w)` an
`(s_2,d_2)`-representation of `H`, set for `(v,w) in V(G⊠H)`
`A_(v,w) = A_v ⊗ A'_w in F^{s_1 s_2 × d_1 d_2}` and
`B_(v,w) = B_v ⊗ B'_w in F^{d_1 d_2 × s_1 s_2}`.
Then `A_(v,w) B_(v,w) = (A_vB_v)⊗(A'_wB'_w)` is invertible (Kronecker product of
invertibles). If `(v,w) ≠ (v',w')` are non-adjacent in the strong product then either
`v≠v'` non-adjacent in `G` (so `A_vB_{v'}=0`) or `w≠w'` non-adjacent in `H`
(so `A'_wB'_{w'}=0`); in either case the tensor product block is zero. All identities are
valid over every field (no symmetry/positivity/characteristic assumption). Hence
`H_f(G⊠H) <= (d_1/s_1)(d_2/s_2)`, and taking infima gives submultiplicativity.

**Lower bound `H_f(G ⊠ H) >= H_f(G) H_f(H)` (restriction to a fiber / rank-`r`
formulation).** Use Bukh–Cox's equivalent rank-`r` representation definition:
`H_f(G) = inf { rank(M)/r : M` is a block matrix indexed by `V(G)`, block sizes `d_v>=1`,
`rank(M_{vv}) >= r` and `M_{uv}=0` for every non-edge `uv` `}`. (Equivalence: from any
rank-`r` representation choose inside each `M_{vv}` an invertible `r×r` minor, retain those
rows/columns, then do row operations within each vertex's `r` rows to turn the diagonal
block into `I_r`; this works over every field. In particular the constant-block-size
`(s,d)`-representation definition is the special case `d_v=d`, `r=s`.)

Now let `M` be a rank-`r` representation of `G⊠H` with blocks indexed by
`(v,x),(w,y) ∈ V(G)×V(H)` and `r = min_{v} rank([M]_{vv})`, where `[M]_{vw}` is the
submatrix consisting of all blocks `M_{(v,x),(w,y)}` (`x,y∈V(H)`). Each `[M]_{vv}` is a
`d`-representation of `H` (diagonal `x=y` blocks `I_d`, zero for `x,y` non-adjacent in `H`),
so `rank([M]_{vv}) >= r` implies `H_f(H) <= rank([M]_{vv})/d`? More precisely with the
`d`-representation of `H`: `rank([M]_{vv}) / d >= H_f(H)`; and for non-adjacent `v,w` in
`G`, `[M]_{vw}=0` because `(v,x)` is non-adjacent to `(w,y)` in the strong product for all
`x,y`. Hence the `|V(G)|×|V(G)|` block matrix with blocks `[M]_{vw}` is a rank-`r`
representation of `G`, so `rank(M)/r >= H_f(G)`. Also `r/d >= H_f(H)`. Multiplying:
`rank(M)/d = (rank(M)/r)·(r/d) >= H_f(G) H_f(H)`. Taking the infimum over all
representations `M` and `d` gives `H_f(G⊠H) >= H_f(G) H_f(H)`.

Therefore `H_f^F(G⊠H) = H_f^F(G)·H_f^F(H)` for every field `F`, in particular `F_3`.
Both directions are field-independent; characteristic 3 introduces no exception.

**Consequence for strong powers.** Tensoring the explicit `(2,7)` representation of `C_7`
gives an explicit `(s,d) = (2^k, 7^k)` representation of `C_7^⊠k` over `F_3` for every
`k`, with exact value `7^k/2^k = (7/2)^k`. The script verifies the tensor property over
`F_3`: base blocks are `I_2` on the diagonal and `0` on non-edges; all `49`, `2401`, and
`117649` ordered pairs are checked for `k=1,2,3` (and a deterministic `840007`-pair set for
`k=4`), zero violations; all tensors of diagonal blocks are `I_{2^k}`. Combined with the
lower bound:
`H_f^{F_3}(C_7^⊠k) = (7/2)^k` exactly, and
`minrk_{F_3}(C_7^⊠k) >= H_f^{F_3}(C_7^⊠k) = (7/2)^k`, so the integer minrank is at least
`ceil((7/2)^k)`.

## 4. `k=3,4`: `(7/2)^k` vs `theta(C_7)^k` — exact comparison and no finite-k dip

`theta(C_7) = 7/(5 + 2ρ − 2ρ²)` with `ρ = 2cos(π/7)`, `ρ³ = ρ² + 2ρ − 1`
(the triple `θ = (−1) + 6ρ − 2ρ²` in `Q(ρ)`; float display `3.317667207394096`).
Comparisons are exact in `Q(ρ)` (rational interval `ρ ∈ [1.8019377358, 1.8019377359]`,
verified by exact sign change of `x³−x²−2x+1` and positivity of its derivative there):

| k | `(7/2)^k` | `θ(C_7)^k` interval | `floor θ^k` | `ceil θ^k` | `ceil((7/2)^k)` |
|---:|---:|---|---:|---:|---:|
| 1 | 7/2 = 3.5 | [3.3176672067, 3.3176672080] | 3 | 4 | 4 |
| 2 | 49/4 = 12.25 | [11.0069156932, 11.0069157089] | 11 | 12 | 13 |
| 3 | 343/8 = 42.875 | [36.5172831650, 36.5172833396] | 36 | 37 | **43** |
| 4 | 2401/16 = 150.0625 | [121.1521923977, 121.1521944532] | 121 | 122 | **151** |

`7/2 − θ(C_7) > 0` already at `k=1`, and `(7/2)^k/θ(C_7)^k = (3.5/θ)^k` is strictly
increasing in `k`. Hence **`(7/2)^k > θ(C_7)^k` for every finite `k ≥ 1`; no finite-k value
of the fractional Haemers bound (or of any finite-blowup quotient `minrk(G[Kbar_s])/s`,
which is always `>= H_f(G)`) can dip below `θ(C_7)^k`.** The integer lower bounds
`43` (k=3) and `151` (k=4) exceed `ceil θ^3 = 37` and `ceil θ^4 = 122`.

## 5. Variants screened for closure breaks

1. **Characteristic-3 variant.** The lower-bound proof uses only the non-degenerate
   standard bilinear form, valid in every characteristic; the explicit fits have identical
   ranks over `F_2, F_3, F_5, F_7`; the tensor construction works over every field.
   No characteristic-3 break; `H_f^{F_3}(C_7)=(7/2)` and `H_f^{F_3}(C_7^⊠k)=(7/2)^k`.
2. **Block / rank-`r` variant** (variable block sizes `d_v`, diagonal blocks of rank `>= r`).
   Equivalent to the `(s,d)`-representation definition by the Bukh–Cox row-operation
   normalization argument (works over every field, including `F_3`). In our explicit
   `M_2`, each diagonal `2×2` block is `I_2` (rank `r=2`) and global rank is `7`, giving
   `rank/r = 7/2`; no smaller value is possible. Block variant gives no break.
3. **Asymmetric one-sided variant** (ordered relaxation: require `A_uB_v=0` only for
   non-adjacent ordered pairs `u<v`, not for `u>v`).
   * It still obeys the independent-set bound: for an independent set `S` in the linear
     order, the block matrix `(A_iB_j)_{i,j∈S}` is lower triangular with invertible
     diagonal blocks, hence `d >= |S|s`, so the value stays `>= α(G)`.
   * **It fails closure under the strong product.** Explicit witness: take `G=K_2` with
     `A=B=[[1]]`, and `H=Kbar_2` ordered `0<1` with `s=1,d=2`,
     `A_0=(1,0), B_0=(1,0)`, `A_1=(1,1), B_1=(0,1)` (one-sided constraints hold:
     `A_0B_0=1, A_1B_1=1, A_0B_1=0`, while `A_1B_0=1`). In `K_2 ⊠ Kbar_2`, the vertices
     `a=(0,1) < b=(1,0)` are non-adjacent, yet the tensor block
     `(A_0⊗A_1)(B_1⊗B_0) = 1 ≠ 0`. So the tensor product of one-sided representations need
     not be one-sided; the standard multiplicativity proof breaks.
   * On `C_5` the ordered one-sided `s=1` minrank at rank 2 over `F_3` is ruled out
     exhaustively by DFS in the script (`C5_rank2_one_sided_fit_over_F3_exists = false`),
     so its value is `>= 3 > sqrt(5)` there. This relaxation is **not a closure break**:
     it fails the tensor-closure/submultiplicativity screen and no dip below `θ(C_7)` is
     established.

## 6. Calibration

* `C_5`: explicit clique-cover fits over `F_3` give `rank/k = 3, 5/2, 8/3, 5/2` for
  `k=1..4`, all `>= sqrt(5) = 2.236...`; `H_f(C_5)=5/2 > sqrt(5)` (Bucket 16 calibration).
* `C_5^⊠2`: `H_f=25/4=6.25 > α(C_5^2)=θ(C_5^2)=5`.
* `C_7`: `H_f=7/2 > θ(C_7)≈3.317667`; `G_27` positive control not re-run here (not needed:
  this mechanism is a rank bound above `θ` on these graphs; no claim on `G_27`).
* All identities and ranks are exact integer mod-3 arithmetic; the only float values in
  the output are marked `*_float_display` for readability.

## 7. Evidence files (all in this directory)

* `verify_f3_fractional_haemers.py` — runnable script (pure Python stdlib; exact).
* `captured_output.json` — full captured output (`status: ALL_CHECKS_PASS`).
* `submission.json` — structured submission.
* `README.md` — this report.

## 8. Limitations

* The multiplicativity lower-bound direction is re-derived in prose above following the
  published Bukh–Cox proof (arXiv:1802.00476, Theorem 3); it is not newly formalized in
  Lean in this checkout (the existing Lean `FracHaemersRep.prod` covers only the tensor
  upper-bound direction).
* The `F_3` ranks are computed by a single custom exact mod-3 Gaussian elimination routine;
  the same explicit matrices were cross-checked to have identical ranks over `F_2, F_5,
  F_7` and the structural identities were verified independently by the tensor/Kronecker
  block checks. No second independent rank implementation was run.
* The asymmetric one-sided variant was screened only by: the general triangular-block
  α-bound, an exhaustive `C_5` rank-2 exclusion over `F_3`, and an explicit tensor-closure
  counterexample; its `C_7` exact value was not computed (and non-symmetric Haemers
  minrank on `C_7^⊠2` was not re-run, per the explicit kill-list).
* exp168–173 are not present in this checkout; exp107 numbered artifacts are also absent.
  Prior work used read-only: cycle21 algebra, `ShannonC7/StructuralBounds.lean`, and the
  Bukh–Cox arXiv source.
* No files outside this directory were written; no `__pycache__` or binaries left.
