# lq-p4u-w02 — symmetry-reduced degree-4 NPA: exact reduction, block counts, tractable lift

Seat 2, Pod 4 Upper (`pod4_upper`), tree `tree-cf3b9aaf4be9b9c1`, shared task `task-25`.

## Bottom line (honest status)

* **No CLARABEL certificate and no m=11 decision were obtained by w02.**
  The root issued the Round-1 wrap-up before the CLARABEL runs on the tractable
  lift were started; in accordance with that stop order no long solver run was
  started.  Consequently `alpha*(C7^2) in {10,11}` is untouched by this seat:
  m=11 is **undecided** by w02.
* **What is completed and on disk** is the exact degree-4 moment/block
  reduction:
  - cyclic+reversal orbit counts up to degree 4: `1, 17, 371, 33784` real
    moment parameters for k=1,2,3,4 (the k=3 value 371 matching the old
    degree-3 baseline is a strong self-check);
  - full Aut(C7^2) character table (20 irreps, `sum dim^2 = 392`), verified
    orthogonality;
  - full degree-4 moment matrix `M_2` on words of length <=2: **80 complex
    Hermitian PSD blocks per m**, maximum block size **148** at m=10 and
    m=11, `sum(block_size^2) = 226483`; dimension check
    `sum dim(lambda) dim(mu) block_size = 1 + m*49 + m^2*2401 = 291061`
    passes at m=11 (240591 at m=10);
  - the full degree-4 moment space has 33784 cyclic variables; the independent
    message-sum identities at degree 4 have rank **2340** (mod 1e9+7, m=4
    run with all 15 message patterns active; w01 `explore_k4.py`), leaving
    **31444 free degree-4 variables**.  A dense standard-form SDP with these
    variables and the 80 blocks would need ~7.1e9 coefficient entries before
    sparsification, which is not tractable here in CLARABEL/cvxpy.
* **Largest well-defined relaxation prepared and ready to run:**
  the degree-4 clique-localizer lift on top of the exact degree-3 baseline
  (shared exact formulation of seat 6, `lq-p4u-w06/clique_localizers.py`,
  imported read-only; our runner is `scripts/run_clique_lift.py`).  It has
  **4957 real parameters** (392 old + 20 X + 1463 E + 3082 T), 12 old PSD
  blocks plus 10 doubled clique blocks of sizes
  `42,20,12,6,24,12,24,12,48,24` at m=11.  The script writes
  `outputs/clique_lift_m{10,11}.json` and `_arrays.npz` when run; **it was
  not executed before the stop order**.

## 1. Convention and exact operator facts

Protocol (unrestricted ensemble / CLMW form, unchanged from the baseline):
finite-dimensional PSD `H`, `Tr H = 1`, PSD `A_i^u` (`i in [m]`,
`u in V = Z7^2`, `|V|=49`) with

```
sum_{u in V} A_i^u = H  for every i,
A_i^u A_j^v = 0 whenever i != j and u ~= v (equal or adjacent in C7 box C7),
tau(X) = Tr(X)/d,  tau(1)=1,  tau(H)=1/d <= 1.
```

Sites are `a=(i,u)`; a word is an ordered product of site operators; moments
`tau(w)` satisfy traciality `tau(w1 w2)=tau(w2 w1)` and Hermiticity
`tau(w^*) = conj(tau(w))` where `w^*` reverses the word.

Normalization facts used (all true for non-uniform `H`; no partial scaling):
`p = tau(A_a) >= 0`, `Np = tau(H) <= 1` (`N=49`),
`S := sum_d n_d a_d = sum_d n_d b_d = tau(A_{i,u} H)`, `S <= p`,
`0 <= a_d,b_d <= S`, `b_d = 0` on the three closed-neighbourhood pair orbits.
Not used: `H` as identity, `tau(HX)=tau(X)`, or `sum_i A_i(Q) <= H` (all
false for non-uniform `H`).  `tau(H)=1/d` is kept distinct from `tau(1)=1`.

## 2. Degree-4 moment orbits

A moment is represented by `(message pattern, vertex tuple)` modulo
`S_m` (message relabelling), `Aut(C7^2) = (D14 x D14) : S2` (order 392,
acting on vertices) and cyclic rotation `C_k`; `Aut` is realised by fixing the
first vertex to `0` and applying its stabilizer `D4` (8 signed coordinate
permutations/swaps).  Zero products kill a word if a cyclically adjacent pair
has different messages and closed (equal/adjacent) vertices.  Reversal pairs
complex-conjugate orbits, so the number of real parameters equals the number
of cyclic orbits (self-reciprocal orbits give 1 real; paired orbits give
2 real for the pair).

`work/count_orbits.py` (run with the locked interpreter) gives:

| k | vertex orbits under Aut | nonzero cyclic orbits = real parameters | self-reciprocal | reversal pairs |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 0 |
| 2 | 10 | 17 | 17 | 0 |
| 3 | 325 | 371 | 83 | 144 |
| 4 (m>=4) | 14878 | 33784 | 2326 | 15729 |

At m=11 all patterns are active; k=4 message-multiplicity breakdown (also
independently reproduced by w03): `(4,)=3850`, `(3,1)=9856`, `(2,2)=6858`,
`(2,1,1)=11485`, `(1,1,1,1)=1735`; at m=3 exclude 1735; at m=2 keep
`(4,),(3,1),(2,2)` = 20564.  Saved in `outputs/orbit_counts.json`.

The full degree-4 moment matrix `M_2` is indexed by words of length `<=2`
(`1 + m*49 + m^2*2401` at m, i.e. 291061 at m=11), with entries
`tau(w^* w')` (degree <=4).  Under `S_m x Aut` it decomposes into irreps of
`S_m` (`triv`, `std`, `(m-2,2)`, `(m-2,1,1)`) times the 20 irreps of
`Aut(C7^2)`.  The Aut character table (4 one-dimensional, 6 four-dimensional
diagonal `E_k`-type, 6 four-dimensional cross `A_i x E_k`, 3 eight-dimensional
`E_k x E_l`, 1 two-dimensional `A1 x A2`; order 392) was constructed
explicitly and its orthogonality checked in `work/blocks_estimate.py` /
`scripts/save_structure.py`.  Multiplicities on `P_V` (`dim 49`) are
`1` for `A1_p, E_k_p, A1xE_k, E_kxE_l` and `0` otherwise.  Multiplicities
on `P_V x P_V` (`dim 2401`) are
`[10,6,6,3,28,21,28,21,28,21,12,28,28,28,21,21,21,49,49,49]` over the
20 irreps in the order listed in `outputs/block_structure.json`.

Block sizes at m=11 (`m=10` has the same sizes; `(m-2,2)` and
`(m-2,1,1)` differ only in S_m dimension, not in block size):

| S_m sector | formula for block at Aut irrep mu | examples | max |
|---|---|---|---:|
| triv | `delta_{mu,A1_p} + m_mu(P_V) + 2 m_mu(P_V x P_V)` | A1_p 22; E_k_p 57; E_kxE_l 99 | 99 |
| std | `m_mu(P_V) + 3 m_mu(P_V x P_V)` | A1_p 31; E_k_p 85; E_kxE_l 148 | 148 |
| (m-2,2) | `m_mu(P_V x P_V)` | A1_p 10; E_k_p 28; E_kxE_l 49 | 49 |
| (m-2,1,1) | `m_mu(P_V x P_V)` | A1_p 10; E_k_p 28; E_kxE_l 49 | 49 |

Totals: 80 blocks, `sum block_size^2 = 226483`, full dimension check
291061 at m=11, 240591 at m=10.  All 80 block lists are in
`outputs/block_structure.json`.

Localizers for a degree-`g` constraint `g >= 0` use the closed index set of
words with `deg(w) <= floor((4-deg(g))/2)`:
`g` degree 1 (`A_a`, `B_i(Q)`) and `g` degree 2 (`A_a^2`, `B_i(Q)^2`,
`(H-B_i(Q))^2`) both give index words `{1} U {A_{j,x}}` of length `<=1`,
dimension `1+m*49 = 540` at m=11.  `L_g[w,w'] = tau(w^* g w')`.  The
degree-1 `B_i(Q)` and `H-B_i(Q)` localizers are sums of site localizers and
add nothing structurally at degree 3 (baseline); the genuinely new
degree-4 objects are the degree-2 squared localizers (and the valid master
block `K_i(Q) = [[L_{H^2}, L_{H A_i(Q)}],[L_{A_i(Q) H}, L_{A_i(Q)^2}]] >= 0`,
which implies `L_{A_i(Q)^2}` and `L_{(H-A_i(Q))^2}` as compressions).

Sum-rule identities at degree 4: for any 3-site word `w` and messages `i,j`,
`sum_u tau(A_{i,u} w) = sum_v tau(A_{j,v} w) = tau(H w)`.  w01's
`explore_k4.py` run at m=4 (same relation structure as m=10,11 since all 15
message patterns are active) found 7502 distinct rows, rank **2340** over
GF(1e9+7), quotient dimension **31444** out of 33784 degree-4 cyclic
slots.  This is the reason the full degree-4 symmetric SDP was not assembled
for CLARABEL: the 33784-variable dense block system is far beyond a short
single-thread solve.

## 3. Tractable degree-4 lift (included / excluded)

Formulation (w06 `clique_localizers.py`, read-only import; definitions fixed
there): clique `Q0 = {(0,0),(0,1),(1,0),(1,1)}`, message centre `0`,
`B_0(Q0) = A_0(Q0) = sum_{u in Q0} A_0^u`, and new degree-4 functionals

```
X[b,c] = tau(A_b H^2 A_c)                 (20 real params, S_m x Aut invariant)
E[b,c] = tau(A_b A_0(Q0)^2 A_c)           (1463 real params, H0-invariant)
T[b,c] = tau(A_b H A_0(Q0) A_c)           (3082 real params, complex)
```

with `H0 = S_{m-1} x Aut(C7^2)_{Q0}` (`Aut_{Q0} = D4`, order 8).
Zero-product masks kill 162 of 1625 E orbits and 84 of 1625 T orbits.
Parameter total at m=10 and m=11: `392 + 20 + 1463 + 3082 = 4957`.

**Included PSD blocks** (in `assemble_clique_sdp`):
1. baseline `M2_triv` (50x50) and `M2_std` (49x49) degree-2 moment blocks;
2. baseline ten site localizers `L_{A_a}` (sizes `21,10,6,3,12,6,12,6,24,12`);
3. ten doubled clique localizer blocks `K_0(Q0)` (sizes
   `42,20,12,6,24,12,24,12,48,24`), i.e. `L_{H^2}`, `L_{H A_0(Q0)}`,
   `L_{A_0(Q0) H}`, `L_{A_0(Q0)^2}` reduced under `H0`; their compressions
   give `L_{(H-A_0(Q0))^2} >= 0` and `L_{H^2} >= 0`;
4. baseline sum identities / level-2 equality / scalar inequalities
   (`p>=0`, `49p<=1`, `S_a=S_b`, `S<=p`, `a_d,b_d in [0,S]`, closed `b=0`).

**Excluded** (so this is a relaxation of the full degree-4 NPA, not the full
level):
- the full `M_2` PSD condition on length-<=2 words (80 blocks above) is
  **not** imposed; only the degree<=1 moment matrix and site localizers are
  kept.  In particular the degree-4 sum rules and PSD blocks of the full
  moment matrix beyond the localizer compressions are absent;
- `A_a^2` site localizers are not separately added in this lift (they are
  not implied by the clique blocks and would be an additional valid block);
- no invalid `sum_i A_i(Q) <= H`, `R_Q >= 0`, or `L_{R_Q}` constraint is
  imposed; `tau(H)=1/d`, not `1`.

**Result:** no run was completed before the wrap-up, so there is **no**
CLARABEL status, primal/dual objective, residual, eigenvalue or dual margin
to report from w02.  `scripts/run_clique_lift.py` is the runnable entry point
(it calls `solve_m(m, mode="maxp", out_arrays=...)` for m=10,11 and writes
the JSON + primal/dual `.npz` into `outputs/`).

## 4. Files

| file | content |
|---|---|
| `work/count_orbits.py` | exact degree<=4 orbit/reversal counter; writes `outputs/orbit_counts.json` |
| `work/blocks_estimate.py` | Aut character table, multiplicities, M2 block sizes |
| `scripts/save_structure.py` | saves `outputs/block_structure.json` (irreps, multiplicities, all 80 blocks, dimension check, w01 rank record) |
| `scripts/run_clique_lift.py` | runner for the tractable 4957-parameter clique lift with CLARABEL (`m=10 11`) |
| `outputs/orbit_counts.json` | corrected orbit counts (see table above) |
| `outputs/block_structure.json` | full block data and dimension checks |

## 5. Falsifier / what would settle it

A valid run of `scripts/run_clique_lift.py` (or any full degree-4 NPA solve)
with CLARABEL would either return a dual certificate of infeasibility at
m=11 (after rescaling/Phase-I) or a primal feasible moment vector.  Any
claimed m=11 exclusion needs an explicit dual PSD margin and primal/dual
residuals; no such claim is made here.  The full degree-4 symmetric reduction
is fully specified by the orbit counts and 80 block sizes on disk, but was
not numerically solved.

## 6. Provenance

Baseline degree-3 formulation and old code: read-only
`research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/`
(README, `notes/npa2_sdp.md`, `notes/gap_lemma.md`, `checks/npa2_sdp.py`).
Seat-6 shared reduced formulation:
`upper/agents/lq-p4u-w06/clique_localizers.py` (read-only import).
Independent orbit-counter cross-check: message from `lq-p4u-w03`.
Degree-4 relation rank: `upper/agents/lq-p4u-w01/explore_k4.py` run at m=4
(log observed 2340 rank / 31444 quotient).
