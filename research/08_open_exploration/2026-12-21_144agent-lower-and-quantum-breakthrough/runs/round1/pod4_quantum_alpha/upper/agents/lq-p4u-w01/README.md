# Seat 1 (`lq-p4u-w01`) — exact degree-4 NPA formulation and symmetry reduction

Status: **computer-assisted (exact arithmetic)** — exact combinatorial orbit counts and
exact modular ranks of the sum-rule equality systems; no numerical SDP claim is made here.
Scope: Pod 4 upper, tree `tree-cf3b9aaf4be9b9c1`, task `lq-pod4`, seat 1.

## 0. Normalization correction (used throughout)

Per the lead's correction from seat 6: `tau = Tr/d`, `tau(1)=1`, **`tau(H)=1/d`**
(`H` is the trace-1 density matrix, not the identity). Hence `tau(H X)=tau(X)` is **not**
a valid reduction and is not used. The only sum-rule consequences imposed are that in any
slot of any cyclic word, summing the slot's vertex over message `i` gives the same operator
`H` as summing over message `j`:

```
sum_{u in Z7^2} tau(... A_{i,u} ...) = sum_{u in Z7^2} tau(... A_{j,u} ...)   for all i,j.
```

These relations are **homogeneous in word degree**. This reproduces the old degree-3
baseline exactly (see §5).

## 1. Exact convention and definitions

* Generators: `A_a`, `a=(i,u)`, `i in [m]`, `u in Z7^2` (49 vertices of `C7 ⊠ C7`).
* Zero products: `A_i^u A_j^v = 0` iff `i != j` and `u ~= v` (equal or adjacent in
  `C7 ⊠ C7`, i.e. cyclic Chebyshev distance ≤ 1). A trace-cyclic word is killed iff it
  contains a cyclically adjacent confusable pair with different messages.
* `D=4` moments: trace-cyclic words of total degree ≤ 4 modulo zero products and the
  degree-3/4 sum-rule linear equalities (degree-1 has no relation: `sum_u tau(A_{i,u})=tau(H)`
  is independent of `i` by symmetry; degree-2 gives one rank-1 relation after symmetry).
* Moment matrix `M_4`: indexed by all words of length ≤ `floor(4/2)=2`, with zero-product
  words removed (they are zero rows/columns). Raw index dimension at m=11 is
  `1 + m*49 + m*49^2 - m(m-1)*441 = 242,551` (`441 = 49*9` ordered closed-neighbourhood
  pairs per ordered message pair). The PSD blocks below are on this raw index space;
  sum-rule equalities are imposed separately as linear rows on the orbit moment variables
  (same convention as the old campaign's M_2 blocks).
* Localizing matrices `L_g`: for a valid constraint `g >= 0` of degree `d_g`, index words
  `w` with `deg(w) <= floor((4-d_g)/2)`; entries `tau(w* g w')` for
  `deg(w)+d_g+deg(w') <= 4`. At D=4:
  * degree-1 `g` (`A_a`, `B_i(Q)`, `H-B_i(Q)`): index words of length ≤ 1
    (`{empty} ∪ sites`, raw dimension `1+m*49`); entries use moments of degree ≤ 3.
  * degree-2 `g` (`A_a^2`, `B_i(Q)^2`, `(H-B_i(Q))^2`): same index set (length ≤ 1);
    entries use degree ≤ 4 moments.
* `tau(1)=1` fixes the constant word; all counts below exclude it unless stated.

## 2. Exact orbit / parameter counts (`S_m x Aut(C7^2)`)

`Aut(C7^2) = Z7^2 ⋊ D4`, order `392`; it acts transitively on vertices with stabilizer `D4`
(order 8). Exact vertex-tuple orbit numbers: ordered `1, 10, 325, 14878` for `k=1..4`;
cyclic `1, 10, 109, 3850` (all verified by exhaustive canonical enumeration).

Why `m=10` and `m=11` have identical orbit structure: words of length ≤ 4 use at most 4
messages, so for every `m >= 4` the `S_m`-orbits are indexed by set partitions of positions
with ≤4 blocks. Orbit structure and all relation ranks are therefore identical for all
`m >= 4`; only the dimensions of the `S_m` irreps (hence block multiplicities/repetitions)
change.

| m | surviving necklace orbits (k=1,2,3,4) | nontrivial slots | equality ranks (k=1..4) | total rank | free moment params |
|---:|---|---:|---|---:|---:|
| 2 | 1, 17, 317, 20564 | 20,899 | 0, 1, 16, 1035 | 1,052 | **19,847** |
| 3 | 1, 17, 371, 32049 | 32,438 | 0, 1, 23, 2138 | 2,162 | **30,276** |
| 10 | 1, 17, 371, 33784 | 34,173 | 0, 1, 23, 2340 | 2,364 | **31,809** |
| 11 | 1, 17, 371, 33784 | 34,173 | 0, 1, 23, 2340 | 2,364 | **31,809** |

Raw (pre-zero-product) necklace orbits: m=2 k=3,4 = 434, 30256; m=3 = 543, 52812;
m>=4 = 543, 56662. Raw surviving degree-4 slots are 20,564 / 32,049 / 33,784.
Degree-1 orbit slot: 1 (`p = tau(A_a)`). Degree-2: 17 (10 same-message pair orbits +
7 non-confusable distinct-message pair orbits; the 3 closed-neighbourhood distinct pair
orbits are zero products). Degree-3: 371 for m>=3 = 109 same-message + 208 two-equal +
54 all-distinct (old baseline); 317 for m=2.

"Real parameter count" = number of orbits: the real dimension of the invariant real trace
functionals equals the number of `G=S_m x Aut` orbits on the (zero-product-free) word
basis (each complex orbit and its conjugate pair contribute two real parameters for two
orbits; a self-reverse orbit contributes one; totals agree). The last two columns are the
true affine dimension after sum-rule equalities.

## 3. Symmetry-reduced PSD blocks at D=4

`D4 = <r,s>` on `Z7^2`, vertex permutation module `V` (dim 49), irreps
`(A1,A2,B1,B2,E)` with dims `(1,1,1,1,2)`. Exact character decompositions:

| space | dim | A1 | A2 | B1 | B2 | E |
|---|---:|---:|---:|---:|---:|---:|
| `V` | 49 | 10 | 3 | 6 | 6 | 12 |
| `V⊗V` | 2401 | 325 | 276 | 300 | 300 | 600 |
| `(V⊗V)_nonconf` (ordered non-confusable pairs) | 1960 | 259 | 231 | 245 | 245 | 490 |

An invariant Hermitian form on `⊕_{λ,ρ} C^{d_λ}⊗C^{e_ρ}⊗C^{m_{λ,ρ}}` is
`⊕ I_{d_λ}⊗I_{e_ρ}⊗H_{λ,ρ}`, so the SDP size of block `(λ,ρ)` is the multiplicity-space
dimension `m_{λ,ρ}` (one complex Hermitian block per pair; `d_λ e_ρ` identical copies).
For `M_4` on raw words length ≤ 2, `S_m×D4` blocks are:

* `triv` sector (`d=1`): `(A1..E) = (595, 510, 551, 551, 1102)` for every m≥2.
* `std` sector (`d=m-1`): `(853, 741, 796, 796, 1592)`.
* `sign` is the remaining S2/S3 sector when m<4; high sectors only for m≥4.

| m | S_m sectors present (dim) | block sizes per D4 irrep | #blocks | max block | Σ sizes² |
|---:|---|---|---:|---:|---:|
| 2 | triv(1), sign(1) | triv: 595,510,551,551,1102; sign: 594,510,551,551,1102 | 10 | 1102 | 4,870,273 |
| 3 | triv(1), sign(1), std(2) | triv: 595,510,551,551,1102; sign: 259,231,245,245,490; std: 853,741,796,796,1592 | 15 | 1592 | 7,994,709 |
| 10 | triv(1), std(9), [8,2](35), [8,1,1](36) | triv / std / high, high: 259,231,245,245,490 | 20 | 1592 | 8,475,301 |
| 11 | triv(1), std(10), [9,2](44), [9,1,1](45) | same multiplicities as m=10 | 20 | 1592 | 8,475,301 |

Reconstruction checks: weighted dimensions `Σ d_λ e_ρ m_{λ,ρ}` equal the raw index
dimensions `8,821` (m=2), `19,111` (m=3), `200,901` (m=10), `242,551` (m=11).

**Localizers.** Stabilizer of a site `a0` is `S_{m-1}×D4`; stabilizer of a `2×2` clique
`Q={0,1}^2` is `S_{m-1}×H_Q` where `H_Q` has order 8, is isomorphic to D4 (generated by
`r(x,y)=(1-y,x)`, `s(x,y)=(y,x)`), and has the **same** vertex multiplicities
`(10,3,6,6,12)`. Hence every site/clique localizer below has identical block sizes:
trivial sector `(21, 6, 12, 12, 24)` and, for m≥3, standard sector `(10, 3, 6, 6, 12)`
(order A1,A2,B1,B2,E). For m=2 only the trivial sector exists (5 blocks). Maximum block
24; Σ sizes² = 1666; Σ sizes = 112 (m≥3).

## 4. `2×2` clique localizer inventory and redundancy at degree 4

Let `B = B_i(Q)=∑_{u∈Q} A_i^u` and `B' = H-B = ∑_{u∉Q} A_i^u`.

1. `L_B = ∑_{u∈Q} L_{A_i^u}` and `L_{B'} = ∑_{u∉Q} L_{A_i^u}` on the same length-≤1
   index set (degree ≤3 moments). They are **sums of site localizers** (all sites in one
   `S_m×Aut` orbit) and are redundant PSD-wise.
2. `L_{A_a^2}`, `L_{B^2}`, `L_{(B')^2}`: for any word `w` of length ≤1,
   `tau(w* B^2 w') = tau((B w)* (B w'))`, and `B w` (resp. `B' w`, `A_a w`) is a linear
   combination of words of length ≤2. Hence these matrices are **compressions
   `P* M_4 P` of the degree-4 moment matrix** to the subspaces spanned by
   `{B w : deg w ≤ 1}`, `{B' w : deg w ≤ 1}`, `{A_a w : deg w ≤ 1}`. They are not sums of
   site localizers and they do contain new degree-4 moment entries, but they add **no
   independent PSD constraint once `M_4 >= 0` is imposed**.
3. Zero-product clique relations `B_i(Q) B_j(Q)=∑_{u,v∈Q}A_i^u A_j^v=0` are sums of
   already imposed pair zero products (and any trace word containing them has the
   confusable pair cyclically adjacent).

**Conclusion:** in this degree-4 NPA relaxation the only genuinely new PSD constraint
relative to degree 3 is the enlarged moment matrix `M_4` on words of length ≤2 (the first
level containing degree-4 moments). Degree-1 site localizers have the same index set and
only degree ≤3 entries as at D=3. No `2×2` clique localizer is an independent PSD
constraint beyond `M_4 >= 0` + site localizers. (If one drops `M_4` and keeps only a
minimal clique-localizer SDP, then `L_{B^2}`, `L_{(B')^2}` do probe new directions; that
is the only sense in which they are "new".)

## 5. Cost estimate for m=11 and tractability judgement

* Free moment parameters: **31,809**; linear equalities rank **2,364**; nontrivial orbit
  slots 34,173; raw `M_4` index dimension **242,551**.
* `M_4` exact `S_m×D4` blocks: **20**, sizes as in §3, max **1,592**, Σ sizes **11,027**,
  Σ sizes² **8,475,301**, Σ sizes³ **8.44e9**.
* Storage: 8.48M entries = 67.8 MB (float64) / 135.6 MB (complex128) for one dense copy
  of all blocks; an interior-point solver with Schur complements and scaled copies needs
  multiple such copies (several GB) plus a KKT system of order ~43k.
* Localizers are negligible: 10 blocks, max 24, Σ sizes² 1,666.

**Judgement:** the full exact degree-4 symmetry-reduced SDP (20 Hermitian blocks up to
1592×1592, 31.8k variables, ~8.5M PSD entries) is **not tractable** with CLARABEL in this
shared CPU environment within a reasonable budget; the cubic factorization cost
(~8e9 flops per iteration order) and memory are far beyond the D=3 baseline
(392 slots, max block 50, ~10 s). Any "full degree-4" claim in this campaign should be
regarded as out of reach without a much stronger reduction or sparse/chordal structure.

**Largest sensible reduced relaxations** (all are valid weaker relaxations, obtained by
compressing `M_4` to `S_m×D4`-invariant sectors; full `M_4` dominates them):

| reduction | blocks | max block | Σ sizes² |
|---|---:|---:|---:|
| `triv + [m-2,2] + [m-2,1,1]` sectors | 15 | 1102 | 3,396,915 |
| `triv` S_m sector only | 5 | 1102 | 2,435,731 |
| single `triv ⊗ A1` block | 1 | 595 | 354,025 |

Recommended largest practical target: keep the `M_4` `triv` sector blocks
`(595,510,551,551,1102)` plus the 10 site-localizer blocks (and optionally the small high
sectors, adding 2×5 blocks of sizes ≤490); even the `triv` sector is ~500× the D=3 matrix
size but may be borderline; the single `triv⊗A1` 595×595 block plus localizers is the
largest obviously tractable core.

## 6. Verification / falsifier

* `d4_reduction.py` recomputes all orbit counts, D4 characters, block sizes, free-parameter
  arithmetic and dense/sparse modular rank cross-checks for m=2,3 up to degree 3, and writes
  `outputs/reduction.json`.
* Degree-4 orbit-relation ranks were computed exhaustively by `explore_k4.py` over GF(p),
  p=1,000,000,007, after exact deduplication of relation vectors:
  m=2: 97,880 nonzero rows → 2,102 distinct → rank **1035**;
  m=3: 293,264 rows → 6,254 distinct → rank **2138**;
  m=4 (=m=10,11 orbit structure): 352,400 rows → 7,502 distinct → rank **2340**.
  Logs: `outputs/explore_k4_m2.log`, `outputs/explore_k4_m3.log`,
  `outputs/k4_m4_rank.log`.
* Old-baseline check: for m=3,10,11 degree-3 gives 389 nontrivial slots, rank 24, free 365
  (old campaign: 392 slots incl 3 closed b zeros, rank 27, 365-dimensional affine space).
* Small-m brute force: exact `S_m×Aut` orbit enumeration for m=2,3 (and dense modular
  Gaussian elimination vs sparse elimination for k≤3) agrees with the tables.
* **Falsifier:** any word orbit counted twice/missed by the canonical enumeration of
  Appendix-free `explore_orbits.py` (e.g. an explicit surviving/invalid word), a mismatch
  between the two modular rank implementations, or any clique localizer entry not equal to
  the stated compression `P*M_4 P`. Rerun `d4_reduction.py` and diff
  `outputs/reduction.json`.

## 7. Files

* `d4_reduction.py` — main runnable reduction/count script → `outputs/reduction.json`, `outputs/d4_reduction.log`.
* `explore_orbits.py`, `explore_relations.py`, `explore_k4.py` — exploratory derivation scripts (exact counts and ranks; logs in `outputs/`).
* `FORMULATION.md` — short manifest for independent verifiers (w03).
* `outputs/reduction.json` — all machine-readable counts/blocks/cost.
* `submission.json` — campaign submission record.
