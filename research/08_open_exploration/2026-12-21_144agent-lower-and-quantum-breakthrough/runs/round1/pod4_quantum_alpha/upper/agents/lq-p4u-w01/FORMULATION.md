# FORMULATION manifest — `lq-p4u-w01` degree-4 NPA reduction (for independent verifiers)

Normalization: `tau=Tr/d`, `tau(1)=1`, `tau(H)=1/d`; `tau(HX)=tau(X)` is NOT imposed.
Sum rules: in every cyclic word and every slot, summing the slot vertex over message `i`
equals the same sum for message `j` (homogeneous degree relations).

* Generators `A_a`, `a=(i,u)`, `i in [m]`, `u in Z7^2`.
* Zero products: `A_i^u A_j^v=0` for `i!=j`, `u~=v` (closed cyclic Chebyshev neighbourhood).
* Moments: trace-cyclic words degree ≤ 4 modulo zero products and the above sum-rule
  linear relations.
* `M_4`: words of length ≤ 2, zero-product words removed from index set (242,551 raw at m=11).
  Symmetry-reduced under `S_m x D4` into complex Hermitian blocks (multiplicity-space sizes):
  triv `(595,510,551,551,1102)`, std `(853,741,796,796,1592)`, high `(259,231,245,245,490)`.
* Localizers `L_g` at D=4: index words `w` with `deg w <= floor((4-deg g)/2)`, entries
  `tau(w* g w')` for `deg w+deg g+deg w' <= 4`:
  * degree-1: `g=A_a`, `B_i(Q)`, `H-B_i(Q)` -> index length ≤1, entries degree ≤3;
  * degree-2: `g=A_a^2`, `B_i(Q)^2`, `(H-B_i(Q))^2` -> index length ≤1, entries degree ≤4.
  Stabilizers: `S_{m-1} x D4` for site `a`, `S_{m-1} x H_Q` for clique `Q` (`H_Q` order 8
  isomorphic D4, same vertex multiplicities `(10,3,6,6,12)`). Blocks: trivial
  `(21,6,12,12,24)`, standard `(10,3,6,6,12)` (latter only m≥3).
* Clique localizers: `L_{B_i(Q)}` and `L_{H-B_i(Q)}` are exact sums of site localizers;
  `L_{B_i(Q)^2}`, `L_{(H-B_i(Q))^2}`, `L_{A_a^2}` are compressions of `M_4` to
  `span{g w : deg w <= 1}`; hence no independent new PSD constraint beyond `M_4 >= 0`.

## Expected counts (orbit slots excluding fixed constant; equality ranks k=1..4; free params)

| m | slots k=1..4 | ranks | free |
|---:|---|---:|---:|
| 2 | 1, 17, 317, 20564 | 0, 1, 16, 1035 | 19847 |
| 3 | 1, 17, 371, 32049 | 0, 1, 23, 2138 | 30276 |
| 10 | 1, 17, 371, 33784 | 0, 1, 23, 2340 | 31809 |
| 11 | 1, 17, 371, 33784 | 0, 1, 23, 2340 | 31809 |

Raw necklace orbits k=1..4: m=2 `1,20,434,30256`; m=3 `1,20,543,52812`;
m≥4 `1,20,543,56662`. Degree-2 surviving = 17; degree-3 = 317 (m2), 371 (m≥3).
Vertex Aut-orbit counts ordered `1,10,325,14878`, cyclic `1,10,109,3850`.
Old-baseline check: degree-3 m≥3 gives 389 nontrivial slots, rank 24, free 365.
