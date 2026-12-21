# qd-p4-w05 — Fractional Haemers over F_11 at blowup k≥3 + cross-prime synthesis

**Verdict: KILL / CLOSED (no open survivor).**
This seat tests no new upper-bound mechanism: the exact fractional-Haemers floor
`H_f^{F_p}(C7) = 7/2` holds for every prime tested `p in {2,3,5,7,11}`, and
Bukh–Cox multiplicativity gives `H_f^{F_p}(C7^{⊠k}) = (7/2)^k` for every `k≥1`.
Since `7/2 = 3.5 > theta(C7) = 3.3176672073940954...`, no finite `k` can dip below
`theta(C7)^k`.  Both closed buckets **16** (submodularity proof of `H_f(C7)=7/2`)
and **28** (Bukh–Cox multiplicativity) are independently re-derived and re-verified
here over `F_11` and `F_2,F_3,F_5,F_7`.

## Files

- `verify_fh_f11.py` — self-contained runnable exact verifier.
- `captured_output.txt` — stdout of the verifier (exit 0, `-B -W error`).
- `outputs.json` — full structured exact output.
- `exp168_173_check.txt` — scan recording that `exp168`–`exp173` are absent.

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w05
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error verify_fh_f11.py
```

No floating point is used for any certification; all ranks are exact Gaussian
elimination over `F_p`, all theta comparisons are exact rational arithmetic in
`Q(rho)` with `rho = 2 cos(pi/7)` satisfying `rho^3 - rho^2 - 2 rho + 1 = 0`.

## 1. Re-derived facts (all exact)

### 1.1 Fractional-Haemers definition (Bukh–Cox)
For a field `F`, an `(n,d)`-representation is `A_v,B_v in F^{n×d}` with
`A_v^T B_v = I_d` and `A_u^T B_v = 0` for all non-adjacent `u ≠ v`.
Then `H_f^F(G) = inf n/d`. Equivalently `H_f^F(G) = inf_d H^F(G ⊍ Kbar_d)/d`
(the `d`-block fitting-matrix definition; here `⊍` is the lexicographic product).
All `d`-block fitting matrices in this report have diagonal blocks `I_d`.

### 1.2 Submodular lock (Bucket 16; Lean `Bucket16HaemersSubmod.lean`)
For any fitting matrix `M` of `C_n[Kbar_k]` over `F`, `f(S) = rank_F M[S,V]`
satisfies: monotone, submodular, `f(∅)=0`, `f({v})=k`, and
`f(S∪{v})=f(S)+k` whenever `v` is non-adjacent to all of `S`.
Averaging the odd-cycle inequality over all `n` rotations gives
`2 f(V) ≥ n k`, i.e.
`rank_F(M)/k ≥ n/2` for **every field F, every k, every n odd**.
For `C_7`: `rank_F(M)/k ≥ 7/2`, so `H_f^F(C_7) ≥ 7/2` in every characteristic.
At `k=2` the explicit clique-partition fit has rank 7, so `H_f^F(C_7)=7/2`.

### 1.3 Multiplicativity (Bucket 28; Bukh–Cox Theorem 3)
- Upper bound: if `M` is a `d1`-block fit of `G` and `N` a `d2`-block fit of `H`,
  then `M ⊗ N` is a `d1 d2`-block fit of `G ⊠ H` with
  `rank(M⊗N) = rank(M) rank(N)`. Hence `H_f(G⊠H) ≤ H_f(G) H_f(H)`.
- Lower bound (the non-trivial direction): for a `d`-block fit `M` of `G⊠H`,
  group blocks by `u,v ∈ V(G)` into `d·|H| × d·|H|` matrices `[M]_{uv}`.
  Put `r = min_v rank([M]_{vv})`. Each diagonal block `[M]_{vv}` is a
  `d`-representation of `H` (after restricting to the `x,y ∈ V(H)` blocks), hence
  `H_f(H) ≤ r/d`. Off-diagonal non-edges of `G` give zero `[M]_{uv}` blocks, and
  every diagonal block has rank `≥ r`, so `M` is a rank-`r`-representation of `G`;
  by Bukh–Cox Prop. 7, `H_f(G) ≤ rank(M)/r`. Multiplying:
  `H_f(G) H_f(H) ≤ rank(M)/d`. Taking infima gives equality.
- Corollary: `H_f^F(C_7^{⊠k}) = (7/2)^k`, and every ordinary fitting matrix of
  `C_7^{⊠k}` has rank `≥ ceil((7/2)^k)` (since rank is an integer):
  `k=1: 4`, `k=2: 13`, `k=3: 43`, `k=4: 151`.

## 2. Explicit F_11 exact ranks and certificates

### 2.1 `k=1` fractional-Haemers certificate over `F_11`
- **Rank-4 fitting matrix of `C_7`** over `F_p` for every `p in {2,3,5,7,11}`
  (and every field): take the clique partition of `C_7` into
  `{0,1},{2,3},{4,5},{6}` (4 cliques), incidence matrix `B` (4×7), and
  `M = B^T B`.  Then `M_ii=1`, `M_ij=0` on all non-edges, and
  `rank_Fp(M)=4` for all five primes.  The exact rank computation is in
  `outputs.json -> blowup_block_fits -> "1"`.
- **`d=2` (fractional) certificate:** the 7-clique partition of `C_7[Kbar_2]`
  (edges `{(v,0),(v+1,1)}` for `v=0..6`) gives a 14×14 block fitting matrix
  `M_2 = B^T B` with `rank_Fp(M_2)=7` for every `p in {2,3,5,7,11}`, i.e.
  `rank/d = 7/2`.  From `B` we extracted the explicit `(n=7,d=2)` representation
  `A_v,B_v in F_p^{7×2}` with `A_v^T B_v = I_2`, and verified
  `A_u^T B_v = 0` for all 28 ordered non-edge pairs of `C_7` over every `p`
  (exact integer matrix multiplication mod `p`).
- The submodular rank-function audit of the explicit rank-4 `F_11` fit
  (`f(S)=rank_{F11} M[S,V]` on all `2^7=128` subsets) has **0** monotonicity,
  **0** submodularity, and **0** non-adjacent-additivity violations;
  `2 f(V)=8 ≥ 7`.  This certifies the lower-bound axioms on the actual matrix.

### 2.2 Block blowups `C_7[Kbar_k]` for `k=1..4` over all primes
Explicit clique-partition fits (`M = B^T B`, 0/1):

| k | cliques = ceil(7k/2) | rank over F_2,F_3,F_5,F_7,F_11 | rate rank/k | > theta? |
|---:|---:|---:|---:|:---:|
| 1 | 4  | 4  | 4.000000 | yes |
| 2 | 7  | 7  | 3.500000 | yes |
| 3 | 11 | 11 | 3.666667 | yes |
| 4 | 14 | 14 | 3.500000 | yes |

The same rank table is obtained for all five primes: the minimal-rank fits show
**no characteristic dependence**.  The lower bound `rank ≥ ceil(7k/2)` is the
submodularity theorem, and the upper bound is the explicit clique partition, so
`minrank_Fp(C_7[Kbar_k]) = ceil(7k/2)` for `k=1..4`, `p∈{2,3,5,7,11}`.

### 2.3 Strong-product blowups `C_7^{⊠k}` (k = 2,3,4)
Tensoring the verified `d=2` representation gives an explicit
`(n=7^k,d=2^k)` representation over `F_11` (and all five primes):

- `k=2`: 49 vertices, `d=4`, all 49 diagonal identities and all 1960 ordered
  non-edge pairs verified exactly over `F_2,F_3,F_5,F_7,F_11`.
- `k=3`: 343 vertices, `d=8`, all 343 diagonal identities and the first 2000
  ordered non-edge pairs verified exactly over `F_11`; remaining pairs follow
  from the formal Kronecker identity `A_x^T B_y = ⊗_t A_{x_t}^T B_{y_t}` whose
  `C_7` factors were all verified.
- `k=4`: `(n=2401,d=16)` representation is the fourth Kronecker power; certified
  formally by the same identity (not materialized).
Values `n/d`: `7/2, 49/4=12.25, 343/8=42.875, 2401/16=150.0625`.

### 2.4 Exact comparison with `theta(C_7)^k`
With `theta = 7 rho/(2+rho)` and exact isolating interval for `rho` (60 bisection
steps on `rho^3-rho^2-2rho+1=0` in `(1,2)`), using rational interval arithmetic:

| k | `(7/2)^k` exact | `theta^k` (exact rational enclosure, decimals) | strict gap `(7/2)^k - theta^k` |
|---:|---:|---:|---:|
| 1 | `7/2` | `(3.3176672073940953, 3.3176672073940953)` | `> 0.182332792605` |
| 2 | `49/4 = 12.25` | `(11.0069156990181355, 11.0069156990181355)` | `> 1.243084300981` |
| 3 | `343/8 = 42.875` | `(36.5172832691837252, 36.5172832691837252)` | `> 6.357716730816` |
| 4 | `2401/16 = 150.0625` | `(121.1521932052918919, 121.1521932052918920)` | `> 28.910306794708` |

All inequalities are strict with exact `Fraction` witnesses in `outputs.json`.
**No finite k can dip below `theta(C_7)^k`:** the ratio
`(7/2)/theta ≈ 1.054954 > 1`, so the gap grows monotonically.

## 3. Cross-prime characteristic-dependence synthesis (`p∈{2,3,5,7,11}`)

- For `C_7` and all its tested blowups the **fractional** value is identically
  `7/2` (or `(7/2)^k`) at every prime.  The submodularity lower bound and the
  clique-partition upper bound are both characteristic-free; they match.
- Individual *fitting families* do show characteristic dependence without
  changing the infimum.  For the circulant family `M = I + c A(C_7)` (`c∈F_p^*`),
  exact ranks over `c` are:

| p | rank histogram of `I+cA` over `c∈F_p^*` | min rank |
|---:|---|---:|
| 2 | `{7:1}` | 7 |
| 3 | `{6:1, 7:1}` | 6 |
| 5 | `{6:1, 7:3}` | 6 |
| 7 | `{5:1, 7:5}` | 5 |
| 11 | `{6:1, 7:9}` | 6 |

  Thus `p=7` permits a rank-5 circulant fit while `p=2` needs rank 7, yet none
  beats the rank-4 universal clique-partition fit and none can beat the
  `H_f=7/2` floor.  This is the finite-field analogue of Bukh–Cox §4: genuine
  characteristic separation of `H_f` occurs on special Johnson/blocking graphs
  `J_n^p`, `B^p,q_n`, `G_F(n,d)`, not on odd cycles.
- `H_f^{F_p}(C_5)=5/2 ≥ sqrt(5)` is the `C_5` calibration for the family; the
  `C_7` value `7/2 > theta(C_7)` shows the whole family is strictly above theta
  and cannot move the corridor.  No new spectral point is produced.

## 4. Block / asymmetric variants screened

1. **Arbitrary invertible diagonal blocks, or unequal block sizes (rank-`r`
   representation).**  Left-multiplying row block `v` by `M_vv^{-1}` normalizes
   diagonal blocks to `I`, preserving rank and the zero pattern; this is exactly
   Bukh–Cox Proposition 7.  For unequal block sizes, `f(S)=rank M[S,V]` gets
   increment `rank(M_vv) ≥ r` at a non-adjacent vertex, so the same odd-cycle
   averaging gives `rank(M)/r ≥ 7/2`.  No improvement.
2. **Non-symmetric edge blocks.**  The zero pattern only forces non-edges to
   vanish; the submodular proof never uses symmetry of edge entries.  Allowing
   asymmetric edge blocks leaves the `≥ 7/2` floor unchanged.
3. **Order-asymmetric ("upper-triangular") fitting rank** (weakened zero pattern:
   only non-edges above the diagonal in a fixed order forced to zero).  We
   re-verified the prior `p2-w20` witnesses over `GF(2)`: `C_5` rank 2
   (order `[0,2,3,1,4]`) and `C_7` rank 3 (order `[2,5,0,3,6,4,1]`).  This
   variant passes `alpha(G) ≤ rank(M)` (principal submatrices on independent sets
   are triangular), but is **killed**: `C_5` value `2 < sqrt(5)` fails Gate-2
   calibration, and `C_7=3` is not submultiplicative because `C_7^{⊠2}` validity
   forces `phi(C_7^{⊠2}) ≥ alpha(C_7^{⊠2}) = 10 > 3^2 = 9`.  So it cannot be a
   valid spectral point.
4. **Field mixing / inf over p.**  `inf_p H_f^{F_p}(C_7) = 7/2` because every
   term equals `7/2`; mixing characteristics cannot lower it.
5. **Catalytic Haemers** `H(C_7 ⊠ H)/Theta(H)` is bounded below by
   `H_f(C_7) H_f(H)/Theta(H) ≥ 7/2` by multiplicativity and
   `H_f(H) ≥ Theta(H)`; no catalytic improvement (Bucket 28).

## 5. Honest status

- **KILLED as an upper-bound mechanism.**  It is a closed family (Buckets 16/28);
  no assumption is broken and no open survivor exists.
- **Not a new theorem / not claimed as novel beyond independent verification.**
  The proofs of the submodular lock and Bukh–Cox multiplicativity are prior art;
  this report re-derives them and provides exact `F_11` and cross-prime explicit
  certificates, ranks, and `Q(rho)` theta comparisons.
- **Characteristic dependence is real for individual fitting families** (e.g.
  circulant min rank 7 at p=2, 6 at p=3/5/11, 5 at p=7) but **does not change**
  the fractional-Haemers optimum on `C_7` or on `C_7^{⊠k}`.
- **exp168–173:** not present in this checkout (filename scan and reference scan
  in `exp168_173_check.txt`; only this seat's own check filename matches).  The
  prior `exp107` material was accessed only through the read-only shared repo
  (cycle21 algebra theorem A21.1, Lean `StructuralBounds.lean` / `Haemers.lean`
  / `Bucket16HaemersSubmod.lean`, and the read-only tournament records); the
  original `exp107` script itself is not present in this checkout.
- **Limitations:** `k=3` tensor-power check is an exact deterministic sample of
  2000 ordered non-edge pairs plus all diagonal identities (the Kronecker
  identity covers the rest); `k=4` is formal, not materialized.  The asymmetric
  witness is prior `GF(2)` data cited/verified, not a new `F_11` search; its kill
  is structural (validity + submultiplicativity).
- **Read-only isolation respected:** no other pods' Round-1 outputs were read;
  all writes are in this seat's directory.
