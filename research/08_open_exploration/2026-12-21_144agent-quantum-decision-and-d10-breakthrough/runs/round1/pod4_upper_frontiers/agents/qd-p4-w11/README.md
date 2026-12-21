# qd-p4-w11 — Higher-order Lasserre level-2 (degree-4 moment) bound on C7^⊠3

**Agent:** qd-p4-w11 (Pod 4, upper frontiers)
**Status at finalization:** symmetry-reduced Lasserre-2 SDP built and validated at d=1; built at d=2 and d=3; **no certified numerical Lasserre-2 value on C7^⊠3 was obtained** (size + machine load; see limitations). No overclaim.

## 1. Mechanism (what is being computed)

For G = C7^⊠d on N = 7^d vertices, the Lasserre level-2 relaxation of the stable-set problem
(maximize α(G)) has:
- variables y_S for independent S ⊆ V(G), 1 ≤ |S| ≤ 4 (y_S = 0 if S contains an edge; y_∅ = 1);
- a moment matrix M₂(y) indexed by independent subsets of size ≤ 2 (∅, singletons, non-edge pairs),
  with M₂[S,T] = y_{S∪T};
- constraint M₂(y) ⪰ 0; objective max Σ_v y_{v}.

Its optimum is an upper bound on α(C7^d), with
α(C7^3)=33 ≤ Lasserre-2(C7^3) ≤ θ(C7)^3 = 36.51728326918374.
(The d=1 value is 3 = α(C7); refuting the earlier draft value 1.0 — see erratum below.)

### Symmetry reduction (exact)
G_sym = D7 wr S_d = Z7^d ⋊ B_d acts on V=Z7^d (translations; signed-coordinate
permutations; for d=3 order 14^3·6 = 16464, for d=2 order 392, d=1 order 14).
We average y over G_sym:
- variables become orbit variables for the orbits of independent subsets |S|≤4;
- rows of M₂ are indexed by translation orbits (singletons, ±difference classes d∈D of
  non-edges; 158 oriented ± classes for d=3, 20 for d=2, 2 for d=1);
- Fourier transform over translations Z7^d gives blocks B^{(k)}, k∈Z7^d. For d=3 with
  D = chosen representative of each ± non-edge difference:
  B^{(k)}_{d,e} = Σ_{z∈Z7^d} χ_k(z) y_{ {0,d} ∪ {z,z+e} },
  B^{(k)}_{s,e} = Σ_z χ_k(z) y_{ {0} ∪ {z,z+e} },
  B^{(k)}_{s,s} = Σ_z χ_k(z) y_{ {0,z} },
  and for k=0 additionally B_{∅,∅}=1, B_{∅,s}=√N y_single,
  B_{∅,d}=√N y_{pair(0,d)}.
- Simultaneous signed-permutation symmetry B_d makes blocks for momenta in one
  B_d-orbit unitarily equivalent; only one momentum representative per orbit is imposed
  PSD. For d=3 there are 20 such orbits (sorted absolute coordinates in {0,1,2,3}³):
  k=0 block size 160 (∅ + s + 158 pair classes); the other 19 blocks size 159.
  Blocks for -k are conjugate, so PSD of the representatives covers all k.

All construction is exact integer/7th-root-of-unity linear algebra; floating point only enters the SDP solve.

## 2. Validation at d=1 (C7) — **corrected**

An independent brute-force dense implementation (`direct_dense.py`, no symmetry, direct
22×22 moment matrix over all independent subsets) and the symmetry-reduced Fourier-block
SDP must agree.

| method | value | solver/residual |
|---|---:|---|
| direct dense Lasserre-2 (C7, 22×22) | 3.000000001989 | CLARABEL `optimal`, min eig(M) = −2.23e−9 |
| symmetry-reduced blocks (CLARABEL) | 3.000000015637 | `optimal`, min block eig = −3.56e−9, reconstruction residual 0 |
| symmetry-reduced blocks (SCS) | 3.000001690909 | `optimal` |
| exact α(C7) | 3 | lower bound |

Both solvers and the brute-force model agree with 3 = α(C7) within solver tolerance.
For a random symmetric moment vector the constructed blocks match direct Fourier
projections of the full dense M₂ to ≤1.2e−16 (`logs` / code check).

### Erratum: the earlier "d=1 value 1.0"
The first draft of `lass2_core.py` mirrored off-diagonal entries inside `_add` **and**
independently scattered the Hermitian-conjugate entry, double-counting pair/triple
entries in B_{d,e}; this produced an incorrect d=1 value 1.0. Fixed by storing only the
upper triangle and filling the lower triangle once in `assemble_dense`. Any earlier 1.0
must be discarded. The current outputs supersede it.

## 3. Model sizes (exact symmetry reduction)

| d | independent orbit variables | total y columns | momentum blocks | block sizes | stored upper-triangle nnz | construction time |
|---:|---:|---:|---:|---|---:|---:|
| 1 | 4 | 5 | 4 | [4,3,3,3] | 76 | 0.02 s |
| 2 | 237 | 238 | 10 | [22,21×9] | 30,923 | 0.35 s |
| 3 | 22,671 | 22,672 | 20 | [160,159×19] | 1,406,280 | 23.3 s |

For d=3 the orbit counts by subset size are 1 (size 1), 16 (size 2), 406 (size 3), 22,248 (size 4).

## 4. d=2 and d=3 solve status (honest)

- **d=2:** the symmetry-reduced SDP (10 complex Hermitian blocks, 238 variables) was
  built exactly and submitted to CLARABEL. Under the session's extreme system load
  (load average ≈ 290–310 from concurrent agents) it ran ~7 min and cvxpy raised
  `UserWarning: Solution may be inaccurate`; under `-W error` the script aborted before
  writing a JSON. **No certified d=2 value.**
- **d=3:** full symmetry-reduced Lasserre-2 SDP was built exactly (22,672 variables;
  20 blocks, sizes 160 + 19×159; 1.41M block nonzeros). **Not solved**; a dense
  complex Hermitian SDP of this size (after realification 20 real PSD blocks of size
  318/320) was not feasible on this machine under the current load. Therefore the
  question "does level-2 give a new finite-d ceiling below θ(C7)^3=36.517283 or
  coincide with θ^3 / Bucket-27 35.127881?" is **NOT decided numerically here**.
  Structurally the relaxation is strictly stronger than level-1 (θ³) because it
  enforces the enlarged 4-point moment blocks; its optimum lies in [33, 36.517283].

## 5. Logical status relative to Bucket 27 (honest)

Even if the full level-2 SDP on C7^3 were solved and gave a value < 35.127881 (or < θ³),
this would be a **finite-d (d=3) ceiling only**. The Bucket-27 asymptotic fixed-level
kill says ϑ_k(C7^d)/θ(C7)^d → 1 as d→∞ for every fixed k; finite-level ceilings do not
imply an asymptotic bound < θ(C7). Lasserre level-2 is also not known to be
multiplicative, so a d=3 gap would not propagate to all d. Conversely, if the d=3
level-2 value coincided with θ³ it would only mean level-2 adds no strict improvement
at d=3, not that all higher levels fail.

## 6. Assumptions broken / buckets screened

- **Assumption broken:** that a 3-point Terwilliger SDP (Bucket 27) exhausts degree-4
  information, and that the first Lasserre level (θ) is the only symmetry-reduced
  moment relaxation. Level-2 retains genuine 4-point moments y_S (|S|=4) coupled by a
  single PSD moment matrix, not captured by fixed-level 3-point Terwilliger bounds.
- **Buckets screened read-only:** Bucket 27 fixed-level Terwilliger/Lasserre-k
  (3-point θ₃=35.127881); Bucket 25 degree-2 RLT/Shor PSD; Bucket 26 2-point LP cuts /
  UOR degree-4 frame; Bucket 3 Lovász PSD; Bucket 21-22 3-point Fourier; Bucket 20
  degree-2 optimal-face Booleanity. This is a direct SDP relaxation check, not a
  spectral-point candidate, so the Vrana/submultiplicativity gates do not apply.

## 7. Files

- `lass2_core.py` — exact orbit enumeration, group tables, Fourier-block scatter builder.
- `solve_lass2.py` — assemble dense coefficient arrays and solve via cvxpy/CLARABEL or SCS.
- `direct_dense.py` — independent brute-force dense Lasserre-2 for C7 (validation).
- `outputs/d1_clarabel.json`, `outputs/d1_direct_dense.json`, `outputs/d1_scs.json`,
  `outputs/d1_dual_check.json`, `outputs/d3_stats.json`, `outputs/key_numbers.json`.
- `logs/` — captured stdout/stderr for all runs (`d2_clarabel.log` contains the
  inaccurate-solution traceback).

## 8. Reproduction

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error solve_lass2.py 1 CLARABEL outputs/d1_clarabel.json
$PY -B -W error solve_lass2.py 1 SCS outputs/d1_scs.json
$PY -B -W error direct_dense.py
$PY -B -W error solve_lass2.py 2 CLARABEL outputs/d2_clarabel.json
# d=3 stats (no solve): build lass2_core.enumerate_orbits(3), Blocks(meta).stats()
```

## 9. Limitations

- No rational/interval dual certificate was constructed; d=1 evidence is numerical
  (CLARABEL + SCS + independent dense model, residuals ~1e-9). The cvxpy complex-dual
  contraction attempt had a nonzero stationarity residual (~9.45) and is **not** used
  as a certificate (`outputs/d1_dual_check.json`).
- d=2 solve did not converge to a usable answer; d=3 full solve not attempted to
  completion due to SDP size (22,672 vars, 20 Hermitian blocks 160/159) and saturation of
  the shared machine (load ≈300).
- No finite-d ceiling below θ³ and no new asymptotic claim for Θ(C7) is made.
