# c7-a-w4 — Phase 5: partition pinching and the DP threshold for `G_p(C7)`

**Agent:** `c7-a-w4` (Pod A), task-75. **Date:** 2026-12-21 (Phase 5).
**Scope:** `G_p(C7)` for `p < 0.6162986961`: verify/strengthen the partition
pinching DP. **No new long runs; exact/certified claims only.**
**Outcome:** partition-pinching inequality is verified for arbitrary orthogonal
projections (unequal ranks), the DP recursion is re-derived and checked in
80-digit arithmetic, and the threshold is reproduced with an **explicit
closed form**
```
p* = log_2( ( sqrt(25 + 8 theta) - 5 ) / 2 ) = 0.12381820485186351...
```
from the partition `A={0,2,4,5}` (= K2 ⊔ 2 K1) vs `B={1,3,6}`
(= independent 3-set): `G_p(C7) ≥ 2^{p-1}(2^p+5)`, which equals `θ` at `p*`.
Thus **`G_p(C7) ≥ θ(C7)` for all p ≥ p*`** (this includes and supersedes the
Phase-4 threshold 0.6162986961). Only `0 < p < p*` remains open.
No new sharper pinching constant was found: the rank-dependent candidate
constant is false (ranks [1,2] attain the general `k^{1-p}`).

---

## 1. Partition pinching with arbitrary orthogonal projections

Let `P_1,…,P_k` be mutually orthogonal orthogonal projections on `C^N` with
`Σ_i P_i = I` (no equal-rank assumption; in our application `P_i` is the
coordinate projection onto the vertices of part `V_i`, rank `d|V_i|`).
Let `E(M)=Σ_i P_i M P_i` be the pinching. Then for every `M∈M_N(C)` and
`0<p≤1`
```
||E(M)||_p^p ≤ k^{1-p} ||M||_p^p.        (PP)
```
**Proof.** Let `ω=e^{2πi/k}` and `Z=Σ_{i=1}^k ω^i P_i`. Since the `P_i` are
orthogonal, `Z^*Z=Σ_i P_i=I` and `Z` is unitary. For `t=0,…,k-1`,
`Z^t M Z^{-t}` is unitarily similar to `M`, hence has the same singular
values/`||·||_p^p`. Block `(i,j)` of `Z^t M Z^{-t}` equals
`ω^{t(i-j)} M_{ij}`; averaging over t kills all blocks with `i≠j`, so
`E(M)=k^{-1}Σ_{t=0}^{k-1} Z^t M Z^{-t}`.  By the Rotfel'd–Thompson
subadditivity `||A+B||_p^p ≤ ||A||_p^p+||B||_p^p` (proved in Phase 4,
Theorem 4.1), iterated,
```
||E(M)||_p^p = k^{-p} ||Σ_t Z^t M Z^{-t}||_p^p
             ≤ k^{-p} Σ_t ||Z^t M Z^{-t}||_p^p = k^{1-p}||M||_p^p.  ∎
```
No equal-rank or balanced-projection hypothesis is used.  Numerically checked
(`scripts/unequal_pinching_test.py` → `outputs/unequal_pinching_test.txt`,
4000–8000 random/structured matrices per case for ranks `[1,2]`, `[1,3]`,
`[2,1]`, `[1,1,2]`, `[1,1,1,2]`, `[1,2,3]`, `[2,2,1]` and `p=0.1,0.3,0.5,0.8`):
**no violation of (PP)**.

### Application to a graph partition
Let `V(G)=V_1⊔…⊔V_k`, `P_i` project onto the coordinates of `V_i`, and
`M` be any `d`-representation of `G`.  Then `E(M)` is block diagonal with
blocks that are `d`-representations of the induced subgraphs `G[V_i]`; hence
```
d Σ_i G_p(G[V_i]) ≤ ||E(M)||_p^p ≤ k^{1-p} ||M||_p^p.
```
Taking the infimum over `d,M` (the left side is independent of M):
```
G_p(G) ≥ k^{p-1} Σ_{i=1}^k G_p(G[V_i]).       (P)
```

### Rank-sharpening test (negative)
A candidate sharper constant was
`||E(M)||_p^p ≤ (Σ_i m_i^p / N^p)||M||_p^p` for projection ranks `m_i`.
It is **false**: for ranks `[1,2]` at p=0.5 random/structured search attains
ratio `1.414214 = 2^{1-p}`, while the candidate is `1.393847`
(`outputs/unequal_pinching_test.txt`, `viol_cand=True`).  Thus the general
constant `k^{1-p}` is sharp even for unequal ranks and cannot be improved by
rank bookkeeping.

---

## 2. DP recursion over induced subgraphs of C7

For every subset `S ⊆ {0,…,6}` (identified with `G[S]`) we compute `L[S]`, a
lower bound on `G_p(G[S])`, by increasing `|S|`, using only proved rules:
1. **Independent set:** if `S` is independent, `L[S]=|S|` (exact:
   `G_p(\bar K_m)=m` for all p; any d-representation is block diagonal
   `diag(I_d,…,I_d)`, so `||M||_p^p/d=m`).
2. **α:** `G_p(G[S]) ≥ α(G[S])`.
3. **Block identity (Phase 4):** `G_p(G[S]) ≥ |S|^p` for all `0<p≤1`.
4. **Component additivity (exact):** for disjoint graphs,
   `G_p(G⊔H)=G_p(G)+G_p(H)`.  Proof: cross-blocks of any d-representation are
   forced to be zero (all cross pairs are non-edges), so
   `M=diag(M_G,M_H)` and `||M||_p^p/d=||M_G||_p^p/d+||M_H||_p^p/d`; matching d
   is achieved by padding `M→M⊗I_l` (normalized value unchanged), giving both
   inequalities.  Hence for disconnected `S`,
   `L[S]=Σ_{components C} L[C]`.
5. **Partition pinching (P):** for every set partition of `S` into `k≥2`
   nonempty parts `S_1,…,S_k`,
   `L[S] ≥ k^{p-1} Σ_i L[S_i]`.
6. **K2 exact:** for `|S|=2` edge, `G_p(K_2)=2^p` (lower from (P) with two
   singletons: `2^{p-1}(1+1)=2^p`; upper from the d=1 matrix `J_2`,
   singular values `2,0`).  This is automatically reproduced by rule 5.

The DP takes the maximum of all these bounds; every rule is a proved
inequality, so by induction on `|S|`, `L[S] ≤ G_p(G[S])`.  For `S=V(C7)`
this is a rigorous lower bound (no numerical fitting enters the DP).

Implementation: `scripts/partition_dp.py` (80-digit `decimal` arithmetic;
enumerates all set partitions of every subset; deterministic).  Output:
`outputs/partition_dp.json`.

### Verification results
| p | 0.001 | 0.01 | 0.02 | 0.05 | 0.08 | 0.10 | 0.12 | 0.123 | 0.124 | 0.13 | 0.2 | 0.5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DP bound | 3.0024 | 3.0244 | 3.0490 | 3.1240 | 3.2012 | 3.2538 | 3.3073 | 3.3154 | 3.3182 | 3.3345 | 3.5315 | 4.5355 |
`beats_theta=True` from p=0.124 onward.  Bisection (~40 steps, 80-digit)
localizes the threshold to
`p* = 0.12381820485186…`.

### Exact final partition and closed form
At the threshold the DP's optimal final step is the 2-partition
```
A = {0,2,4,5} = edge (4,5) ⊔ isolated 0 ⊔ isolated 2  → G_p(A) = 2^p + 2,
B = {1,3,6}   independent 3-set                        → G_p(B) = 3.
```
By (P) with k=2,
```
G_p(C7) ≥ 2^{p-1} ( (2^p+2) + 3 ) = 2^{p-1}(2^p+5)
        = (1/2)( (2^p)^2 + 5·2^p ).
```
Setting this equal to `theta=7cos(π/7)/(1+cos(π/7))` and solving the
quadratic `y^2+5y-2θ=0` for `y=2^p>0` gives
```
y = (sqrt(25+8θ)-5)/2,    p* = log_2(y) = 0.12381820485186351...
```
(`scripts/threshold_formula.py` → `outputs/threshold_formula.json`;
bound at p* equals θ to 8.9e-16 in float64, and the DP in 80-digit Decimal
confirms `DP(p*) = θ` to >13 digits in the bisection bracket).
Since `2^{p-1}(2^p+5)` is strictly increasing in p, **(P) proves
`G_p(C7) ≥ θ(C7)` for every p ≥ p***.  No numerical fitting or finite-level
Theta claim is involved: this is a proof of a lower bound on the relaxation
`G_p(C7)`.

---

## 3. Strengthening attempts / status

- **Unequal ranks:** general constant `k^{1-p}` is sharp (ranks [1,2] attain
  it); rank-dependent candidate false → no improvement from rank weights.
- **Weighted/extra averaging:** to express `E(M)` as `Σ w_t U_t M U_t^*`,
  with scalar phase unitaries the block-independence constraints force
  uniform weights on k distinct characters (`k^{1-p}`); extra support does not
  lower the minimal `Σ|w|^p` for p<1 (concavity concentrates mass at the
  minimal support).  No improvement found.
- **Component additivity, independent sets, K2 exact** are all already in the
  DP; the DP maximizes over all hierarchical partitions, so two-step pinching
  gives nothing beyond it.
- **Remaining open:** `p < p* = 0.12381820485186…`: prove
  `G_p(C7) ≥ θ(C7)` or at least `G_p(C7) ≥ H_f(C7)=3.5` (which would cover
  small p).  Threshold `p*` is the exact limit of the partition/DP method with
  the available base bounds; further progress needs an inequality beyond
  vertex partitions (or `G_p≥H_f`).  The range `[p*,1]` is now proved
  `G_p(C7) ≥ θ(C7)` (Phase 4 covered `[0.6163,1]`; the partition argument
  extends it down to `p*`).

**Proof gaps:** none in Section 1–2 (analytic proof + exact DP induction);
the only gap is the mathematical lower bound itself for `p<p*`.
The DP numerical threshold uses high-precision Decimal (not interval-certified
transcendentals), but the closed-form partition bound
`2^{p-1}(2^p+5)` is an exact algebraic expression, and the proof of
`≥θ ⇔ p≥p*` is exact by monotonicity of `2^p` and the quadratic root.

## 4. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| script | output | purpose |
|---|---|---|
| `scripts/unequal_pinching_test.py` | `outputs/unequal_pinching_test.txt` | unequal-rank pinching verification; rank-sharp candidate refuted |
| `scripts/partition_dp.py` | `outputs/partition_dp.json` | 80-digit DP over all induced subgraphs of C7; threshold and witness |
| `scripts/threshold_formula.py` | `outputs/threshold_formula.json` | closed-form `p*=log_2((sqrt(25+8θ)-5)/2)` and partition values |
| `scripts/validate_deliverables.py` | — | submission/artifact validation |
