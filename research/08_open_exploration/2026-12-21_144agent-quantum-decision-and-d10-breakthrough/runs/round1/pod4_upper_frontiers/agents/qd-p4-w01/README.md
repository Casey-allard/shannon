# qd-p4-w01 — Fractional Haemers over F_2 at strong-product powers k >= 3

**Agent:** `qd-pod4/qd-p4-w01`
**Pod:** Pod 4 (upper-bound frontiers), Round 1
**Campaign root:** `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/`
**Only write directory:** `runs/round1/pod4_upper_frontiers/agents/qd-p4-w01/`

## Verdict (honest)

**KILL — CLOSED.** The fractional Haemers family over F_2 (and every field, every
block/asymmetric/non-uniform/catalytic version that remains a valid capacity
bound) is locked at `H_f^F(C7) = 7/2` and `H_f^F(C7^{⊠k}) = (7/2)^k`.
Finite strong powers never dip below `theta(C7)^k`; the gap factor grows
exponentially: `(3.5/theta(C7))^k`, with `3.5/theta(C7) ≈ 1.054955... > 1`.
No genuinely open survivor remains in this screened family. `assumption_broken = none`.

## Definition used (Bukh–Cox 2018, arXiv:1802.00476, Definition in §2)

A **d-representation** of a graph `G` over a field `F` is a block matrix
`M ∈ F^{(V×[d])×(V×[d])}` with `M_{vv} = I_d` for all `v ∈ V(G)` and
`M_{uv} = M_{vu} = 0_d` whenever `uv ∉ E(G)`. Its normalized rank is `rank(M)/d`.

```
H_f^F(G) := inf { rank_F(M)/d : M is a d-representation of G over F, d >= 1 }.
```

Equivalently (`(n,d)`-representation): matrices `A_v, B_v ∈ F^{n×d}` with
`A_v^T B_v = I_d` and `A_u^T B_v = A_v^T B_u = 0` on non-edges; then
`H_f^F(G) = inf_{n,d} n/d`. This is the definition used by Bukh–Cox and matches
the 256-variable submodular LP.

## 1. Multiplicativity re-derivation (`H_f^F(G ⊠ H) = H_f^F(G) H_f^F(H)`)

We re-derived the Bukh–Cox Theorem 3 proof from the definitions (not merely cited):

**Ingredient A — rank-r representations reduce to uniform r-representations
(Proposition 7).** A *rank-r representation* allows block sizes `d_v ≥ 1` with
`rank(M_{vv}) ≥ r` and zero blocks on non-edges. Pick inside each `M_{vv}` an
invertible `r×r` submatrix, restrict `M` to the chosen rows/cols (rank cannot
increase), and perform row operations using only rows of block `v` to turn
`M_{vv}` into `I_r`. Zero non-edge blocks stay zero, so the result is an
`r`-representation with `rank(M'') ≤ rank(M)`. Thus
`H_f^F(G) = inf { rank(M)/r : M is a rank-r representation of G }`.
We independently verified this normalization over F_2 on 60 deterministic
random rank-r representations with variable block sizes `d_v ∈ {1,2,3}`
(`outputs/multiplicativity_checks.json`, Test 3: 60/60 passed).

**Ingredient B — upper bound (submultiplicativity).** If `M` is a
`d_1`-representation of `G` and `N` is a `d_2`-representation of `H`, then the
Kronecker product `M* = M ⊗ N` is a `(d_1 d_2)`-representation of `G ⊠ H`:
diagonal blocks are `I_{d_1} ⊗ I_{d_2} = I_{d_1 d_2}`, and a non-edge of
`G ⊠ H` makes at least one of the tensor factors zero. Hence
`rank(M*) = rank(M) rank(N)` and, taking infima,
`H_f^F(G ⊠ H) ≤ H_f^F(G) H_f^F(H)`.
Checked explicitly over F_2: the 14×14 rank-7 `d=2` fit of C7 tensored with
itself is a `d=4` representation of `C7 ⊠ C7` of rank exactly `49=7²`
(Test 1).

**Ingredient C — lower bound (supermultiplicativity).** Let `M` be a
`d`-representation of `G ⊠ H`. View `M` as a block matrix indexed by
`u,v ∈ V(G)`, where `[M]_{uv}` collects the blocks `M_{(u,x)(v,y)}` over
`x,y ∈ V(H)`. For each `u`:
- `[M]_{uu}` has `x=y` diagonal blocks `M_{(u,x)(u,x)} = I_d` and zero
  `xy` blocks on non-edges of `H`, so `[M]_{uu}` is a `d`-representation of `H`;
  hence `rank([M]_{uu}) ≥ d · H_f^F(H)`.
- Let `r := min_u rank([M]_{uu}) ≥ d H_f^F(H)`. If `uv ∉ E(G)` then every
  `(u,x)(v,y)` is a non-edge of `G ⊠ H`, so `[M]_{uv} = 0`. Thus `M` is a
  rank-r representation of `G`, and Ingredient A gives
  `H_f^F(G) ≤ rank(M)/r`.

Multiplying: `H_f^F(G) H_f^F(H) ≤ (rank(M)/r)(r/d) = rank(M)/d`; taking the
infimum over `M,d` gives `H_f^F(G) H_f^F(H) ≤ H_f^F(G ⊠ H)`.
The lower-bound block structure was checked on the explicit `d=4` `C7 ⊠ C7`
representation: every diagonal block `[M]_{uu}` is a `d=4` C7 representation
of rank `14`; `r=14`, `rank(M)/r = 49/14 = 7/2` (Test 2).

**Corollary 10.** `H_f^F(G) = H_f^F(G^{⊠k})^{1/k} ≤ H^F(G^{⊠k})^{1/k}`
(integer minrank is ≥ the fractional bound).

## 2. k=1 exact 256-variable submodular LP/certificate over F_2 and every field

Script: `scripts/lp_submodular_c7.py` → `outputs/lp_submodular_certificate.json/.txt`.

For an `(n,d)`-representation over any field `F` (including `F_2`), put
`u(S)=dim(X_S)/d`, `w(S)=dim(Y_S)/d` for all `2^7=128` subsets
(`X_v,Y_v` are the column spaces of `A_v,B_v`), and `t=n/d`.
The LP has **257 variables** (`u(S),w(S)` for 128 subsets each + `t`) and
**27,375** valid constraints:
normalization `u({v})=w({v})=1`, monotonicity, submodularity, independence
`u(I)=w(I)=|I|`, cross-orthogonality `u(S)+w(T) ≤ t` for disjoint non-adjacent
`S,T`, intersection-orthogonality
`u(S)+w(a)+w(b)-w({a,b}) ≤ t` when every `x∈S` is non-adjacent to `a` or `b`,
and `u(V),w(V) ≤ t`.

**Exact rational dual certificate (all weights 1, verified as constraints):**

| inequality | RHS |
|---|---:|
| `u({1,3}) + w({5,6}) - t ≤ 0` (cross orthogonality) | 0 |
| `u({0,2,4}) + w(5) + w(6) - w({5,6}) - t ≤ 0` (intersection orthogonality) | 0 |
| `-u({1,3}) ≤ -2` (independence) | -2 |
| `-u({0,2,4}) ≤ -3` (independence) | -3 |
| `-w(5) ≤ -1` (normalization) | -1 |
| `-w(6) ≤ -1` (normalization) | -1 |

Summing gives `-2t ≤ -7`, i.e. **`t ≥ 7/2`** exactly. Every field is allowed
(the proof uses only finite-dimensional linear algebra/non-degenerate pairing).

**Exact feasible primal point with `t=7/2`:** from the explicit `d=2` F_2
representation `M=P P^T` (clique partition `C_i={(i,0),(i+1,1)}`), set
`u(S)=w(S)=|{cliques incident to S}|/2`; all 27,375 constraints were checked
exactly in integers after clearing the denominator 2. Hence the LP optimum is
exactly `7/2`. Independent float64 HiGHS sanity: `fun=3.5, primal_t=3.5,
status=Optimal`.

## 3. Explicit exact F_2 fitting matrices and GF(2) Gaussian-elimination ranks

Script: `scripts/verify_f2_fractional_haemers.py` →
`outputs/f2_haemers_verification.json/.txt`.

**(A) Independent-set blowups `C7[Kbar_d]`**, explicit symmetric 0/1 fits.
For even `d=2q`: pair copy `(i,2r)` with `(i+1,2r+1)` for all `i∈Z7`,
`r<q`. For odd `d=2q+1`: the same on the first `2q` copies, then match the
last copy along the path `0-1-...-6` as three pairs and leave vertex 6 a
singleton. Each clique gets one coordinate; `M_{xy}=1` iff `x,y` are in the
same clique. `M` is symmetric, diagonal blocks `I_d`, non-edge blocks zero.
Full GF(2) Gaussian elimination gives:

| d | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rank | 4 | 7 | 11 | 14 | 18 | 21 | 25 | 28 | 32 | 35 | 39 | 42 | 46 | 49 | 53 | 56 |

All equal `ceil(7d/2)`; combined with the LP lower bound this proves
`minrank_{F_2}(C7[Kbar_d]) = ceil(7d/2)` for these `d` and
`H_f^{F_2}(C7)=7/2`. (d=1 explicit 7×7 and d=2 explicit 14×14 matrices are
saved as binary rows in the JSON.)

**(B) Strong powers `C7^{⊠k}`, k=1,2,3,4:** explicit cube-clique `d=2^k`
representations over F_2 via
`M[(x,ε),(y,δ)] = 1 ⇔ x - ε ≡ y - δ (mod 7)` for `x,y ∈ (Z/7Z)^k`,
`ε,δ ∈ {0,1}^k`. The cliques `C_a = {(a+ε, ε)}` partition
`(Z/7Z)^k × {0,1}^k` into `7^k` cliques of size `2^k`. Each row was checked
to be a clique indicator, diagonal blocks `I_{2^k}`, non-edge blocks zero,
full symmetry. Exact GF(2) elimination (no float for rank):

| k | vertices 7^k | d=2^k | matrix size | GF(2) rank | H_f exact `(7/2)^k` | theta(C7)^k (float ref) | ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2 | 14 | 7 | 7/2 = 3.5 | 3.317667 | 1.054958 |
| 2 | 49 | 4 | 196 | 49 | 49/4 = 12.25 | 11.006916 | 1.112937 |
| 3 | 343 | 8 | 2744 | 343 | 343/8 = 42.875 | 36.517283 | 1.174102 |
| 4 | 2401 | 16 | 38416 | 2401 | 2401/16 = 150.0625 | 121.152193 | 1.238628 |

Thus `H_f^{F_2}(C7^{⊠k}) = (7/2)^k` exactly for k=1..4, and for every k≥1 by
multiplicativity plus the explicit upper witness at `d=2^k, rank=7^k`.

**Comparison with `theta(C7)^k` and no finite-k dip.** `theta(C7)=7c/(1+c)`
with `c=cos(π/7)<1`; hence `theta(C7)<7/2` exactly (no floating point needed),
so `theta(C7)^k < (7/2)^k` for every finite `k≥1`. Since `H_f` is
multiplicative, the exact finite-k values are `(7/2)^k` and can never dip below
`theta(C7)^k`; the ratio `(7/2)^k/theta^k` grows from ≈1.05496 at k=1 to
≈1.23863 at k=4. Integer minrank corollary:
`minrank_F(C7^{⊠k}) ≥ ceil((7/2)^k)` (13 at k=2, 43 at k=3, 151 at k=4).
No new upper bound on `Theta(C7)` or corridor move is claimed.

## 4. Variant screening (`scripts/variant_screening.py`, `outputs/variant_screening.json`)

| Variant | Validity | Submultiplicativity / bound | Verdict |
|---|---|---|---|
| Asymmetric fitting matrices (`M_uv ≠ M_vu` allowed) | valid; explicit non-symmetric rank-4 F_2 fit of C7 found (`rows 1000001, 0000110, 0000110, 0011000, 0111000, 0100000, 1100001`, GF(2) rank 4) | 256-var LP uses separate `u,w` and never assumes symmetry; lower bound 7/2 holds | closed; asymmetry cannot improve |
| Block/matrix-algebra fits with invertible diagonal blocks | valid; reduces to `d=t` representation; explicit t=2 rank 7 → rank/t=7/2 | follows from rank-r representation / Proposition 7 | closed; cannot beat 7/2 |
| Block fits with merely **nonzero** (possibly singular) diagonal blocks | **invalid**: edgeless 2-vertex graph `Kbar_2`, t=2, diagonal blocks `[[1,0],[0,0]]`, matrix rank 2, rank/t=1 < α=2 | fails Gate 1 validity | kill as invalid variant |
| F_2 characteristic-specific behavior / extension fields `F_{2^r}` | lower bound field-independent; explicit 0/1 F_2 fits have same rank over any extension | `H_f=7/2` in all characteristics | closed |
| Non-uniform block sizes `d_v` | valid; Proposition 7 normalization 60/60 exact F_2 tests | `H_f` invariant; no improvement | closed |
| Catalytic ratio `H_f(C7 ⊠ H)/H_f(H)` | valid; multiplicativity gives `7/2` for every `H` | integer `minrank_F(C7⊠H) ≥ (7/2) H_f(H)` | closed (Bucket 28 subsumed) |

## 5. Bucket screen and exp168–173 absence

- **Bucket 16** (fractional/non-commutative Haemers, exact submodular/256-var LP,
  `H_f^F(C7)=7/2` over every field, k=2 realization): re-verified independently
  with the 256-var LP + explicit F_2 fits. No assumption broken; the
  characteristic-2 / block / asymmetric variants all reduce to or remain above
  the same LP lower bound. **Closed.**
- **Bucket 28 / Bukh–Cox multiplicativity**: re-derived Theorem 3 (both
  inequalities) and Proposition 7 normalization; explicit k=2 tensor test
  rank 49; block-extraction test r=14, ratio 7/2. Catalytic Haemers ratio
  ≥7/2 and integer minrank corollary verified. **Closed.**
- **exp168–173**: not present in the prior repository. `outputs/exp_ledger_absence.txt`
  records the bounded read-only scan: no prior files/mentions under `research/`
  outside the current campaign; `MASTER_OBSTRUCTION_MAP_2026-12-20.md` header
  states scope `exp79–exp133` and its highest `expNN` token is `exp133`.

## 6. Calibration

| Quantity | Exact certificate / value |
|---|---|
| `H_f^F(C5)` (all fields) | `5/2 = 2.5` (same odd-cycle 4-line proof; `minrank_{F2}(C5[Kbar_2])=5`, d=1 rank 3) |
| `H_f^F(C7)` over F_2 | `7/2 = 3.5` exact (LP dual t≥7/2; explicit d=2 rank 7) |
| `H_f^F(C9)` (all fields) | `9/2 = 4.5` |
| `theta(C7)` float reference | `3.3176672073940954` |
| `7/2` vs `theta(C7)` | exact gap `>0` via `cos(π/7)<1`; ratio ≈1.054955 |
| `H_f^F(C7^{⊠k})`, k=1..4 | `7/2, 49/4, 343/8, 2401/16` exact; ranks 7,49,343,2401 via GF(2) elimination |
| `alpha(C7^2)` / `theta(C7)^2` reference | `10` / `11.006916` |

## 7. Evidence files

- `scripts/gf2_linalg.py` — bit-packed exact GF(2) Gaussian elimination.
- `scripts/verify_f2_fractional_haemers.py` — blowup table d=1..16, strong powers k=1..4, explicit fits and GF(2) ranks.
- `scripts/lp_submodular_c7.py` — 257-var (256 submodular variables + t) LP, exact rational dual certificate, exact primal point, optional HiGHS float sanity.
- `scripts/verify_multiplicativity.py` — Kronecker test, block-extraction test, Proposition 7 normalization tests.
- `scripts/variant_screening.py` — asymmetric/block/characteristic/catalytic screen and invalidity counterexample.
- `outputs/f2_haemers_verification.json` / `.txt`
- `outputs/lp_submodular_certificate.json` / `.txt`
- `outputs/multiplicativity_checks.json` / `.txt`
- `outputs/variant_screening.json` / `.txt`
- `outputs/exp_ledger_absence.txt`
- `submission.json`

Run (pinned env, no bytecode):
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/lp_submodular_c7.py --json-out outputs/lp_submodular_certificate.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_multiplicativity.py --json-out outputs/multiplicativity_checks.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/variant_screening.py --json-out outputs/variant_screening.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_f2_fractional_haemers.py --json-out outputs/f2_haemers_verification.json
```

## 8. Limitations / honesty

- The multiplicativity theorem is re-derived in prose/README from the
  Bukh–Cox definitions; it is not formalized in Lean here. The computational
  checks verify its ingredients on concrete exact F_2 instances.
- `theta(C7)^k` numbers are float64 references; the inequality `(7/2)^k > theta^k`
  is proved exactly by `cos(π/7)<1` and does not rely on floats.
- Verification of the 256-variable LP: the dual certificate and primal point are
  exact rational/integer checks; the HiGHS output is only an independent sanity
  check (float64).
- Round-1 isolation: no other pod's new outputs were read. Only prior repository
  sources and the campaign brief/targets/prior-state/map were consulted.
- No git commands, installs, protected-path modifications, `__pycache__`, or
  binaries were produced in this work directory.
