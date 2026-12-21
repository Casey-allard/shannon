# Seat 8 — falsifier / obstruction search for `alpha*(C7 ⊠ C7)`

| Field | Value |
| :--- | :--- |
| Agent | `lq-p4u-w08` (Pod 4 Upper, seat 8) |
| Task | Try to construct an m=11 operator/POVM tuple or a strip-local falsifier; otherwise report the strongest obstruction |
| Status | **no exact m=11 tuple found; numerical + partial rigorous obstructions** |
| Outcome | `alpha*(C7 ⊠ C7) in {10,11}` remains open. New quantitative obstructions and one **near-feasible PSD extraction candidate** (not exact) |

## Files

- `falsifier.py` — single self-contained CPU script; imports the read-only old
  `2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py` only for the baseline
  reconstruction. Writes `outputs/falsifier.json` and `outputs/strip_matrices.npz`.
- `outputs/falsifier.json` — all numbers below (captured run, exit 0, 81.8 s).
- `outputs/baseline_m11_x_p0.0005.json` — copy/provenance of the old SCS
  `m11.fixed_p_SCS["0.0005"].x_vector` (392 real parameters).
- `outputs/strip_matrices.npz` — explicit 4×4 projections for the strip
  equality pattern `[1,2,2,2,1,2,2]` (sum ranks 12 = 3d).
- `_strip*.py`, `_explore*.py`, `_diag16.py` — exploratory scripts (kept for
  provenance; findings reproduced in `falsifier.py` where noted).

Reproduce:

```bash
cd runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error falsifier.py
```

## 1. Baseline p=0.0005 pseudo-moment audit (old SCS witness)

Reconstructed full `M2` (540×540) and `L_{0,0}` (540×540) from the 392-parameter
vector. Independent reproduction:

- `min eig(M2) = -1.6619e-12`, `max eig = 1.00013475`, Hermiticity error `0`;
  `min eig(L) = -1.92035e-09`, `max eig = 5.00508e-04` (matches old campaign).
- `p = 0.0005`, `S = 1.4095086e-05`, `S_a = S_b`.
- **Exact necessary identities for any protocol** (`tau=Tr/d`, `Tr H=1`,
  `d=dim(support)`): `p = 1/(49 d)`, `S = Tr(H^2)/(49 d)`, so `S/p = Tr(H^2)`
  and `S >= 49 p^2` with equality iff `H = I/d` (uniform H).
  - `d = 1/(49 p) = 40.8163` → the witness cannot be the moment point of an
    integer-dimensional protocol; the closest is d=41.
  - `Tr(H^2) = S/p = 0.0281902` → `d >= ceil(1/Tr(H^2)) = 36`.
  - `S/(49 p^2) = 1.150619` → H would be non-uniform (15% above the minimum).
- **Moment-rank obstruction:** `M2` is the Gram matrix of `{1, A_a}` in the
  GNS Hilbert space `L^2(M_d)`, whose dimension is `d^2`; hence any genuine
  protocol satisfies `rank(M2) <= d^2`. Here numerical rank (eigenvalues
  `>1e-12`) is **530** = 540 − 10 (the 10 structural zero modes are the
  message-sum identities `sum_u A_i^u = H`). Therefore `d >= ceil(sqrt(530)) = 24`.
  - Best rank-`d^2` PSD truncation Frobenius tail: `3.20e-4` (d=4, r=16),
    `3.01e-4` (d=8, r=64), `2.11e-4` (d=16, r=256). The tail is small only
    because `M2` is dominated by the `M00=1` vacuum eigenvalue; the exact rank
    mismatch is structural and rules out d<=23 for this point.
- **Conclusion:** the p=0.0005 SCS pseudo-moment cannot be a low-dimensional
  operator tuple; it lives at effective purity `d_eff = p/S = 35.47` and
  non-integer `1/(49p)=40.82`. It is not a usable starting point for d=4..16
  rounding.

### 1.1 GNS / multiplication-operator extraction (unexpected near-feasible candidate)

For a genuine tuple, `L_a[b,c] = tau(A_b A_a A_c) = <v_b, pi(A_a) v_c>` with
`v_b = A_b` in `L^2(tau)` and `M2 = V^dag V`. Truncating `M2` to its top `r=d^2`
PSD part and setting `V = diag(sqrt(lambda)) E^T`, the multiplication operators
on the truncated space are

`G_a = diag(1/sqrt(lambda)) E^T L_a E diag(1/sqrt(lambda))`.

`L_a` for all 539 other sites was obtained from `L_{0,0}` by the
`S_m x Aut(C7^2)` permutations. Results (`outputs/falsifier.json` →
`gns_extraction`):

| d | r=d² | min eig of all `G_a` | min eig `H_0=sum_v G_(0,v)` | `Tr H_0` | max_i ||H_i−H_0|| | max confusable ||G_(0,u)G_(1,v)||_F |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | **+1.632e-6** | **+7.996e-5** | 0.462238 | 8.7e-17 | **4.895e-6** |
| 5 | 25 | −1.996e-6 | −9.780e-5 | 0.722341 | 1.4e-16 | 8.730e-6 |
| 6 | 36 | −1.999e-6 | −9.795e-5 | 1.012362 | 1.3e-16 | 8.818e-6 |

Interpretation:

- For **d=4 (r=16)** the extracted 16×16 operators are **all PSD**, all message
  sums equal a single PSD `H_0` to machine precision, **but** the confusable-pair
  products are only as small as `4.895e-6` (Frobenius). After rescaling to
  `Tr H=1` this is `2.29e-5` — six orders of magnitude above the required
  `<1e-12`. So this is **not** a valid m=11 code; it is a **near-feasible PSD
  candidate** on `C^16` that deserves a polish attempt (nonconvex projection of
  the 16×16 `G_a`, fixing sums) rather than being dismissed.
- For d=5,6 the truncated `G_a` already have tiny negative eigenvalues (`~-2e-6`)
  and cross products `~9e-6`; no exact tuple.
- The published old-campaign claim "pseudo-moment is not an operator tuple" is
  confirmed in the exact sense; however the rank-16 GNS rounding is much closer
  to feasibility than a naive random search (orthogonality residual `~5e-6`),
  and is recorded here as the strongest extraction lead.

## 2. Strip-local falsifier test (lead request)

Strip `P_a = rows {a,a+1}`: `S_a = 7 - 2 Tr V_{P_a}`, `D = sum_a S_a = 49-4m`,
target `S_a >= 1` ⇔ `Tr V_{P_a} <= 3`. Local one-message-per-column ansatz:
7 orthogonal projections `P_0..P_6` on `C^d` with `P_b P_{b+1}=0` (indices
cyclic mod 7), `Tr V_P = (1/d) sum_b rank P_b`.

- Trivial pair inequality: `P_b + P_{b+1} <= I` gives `sum ranks <= 3.5 d`.
- Riemannian Adam on Stiefel factors, pattern search d=1..9:

| d | equality pattern (ranks) | sum | best loss |
|---:|:---|---:|---:|
| 1 | `(1,0,1,0,1,0,0)` | 3 = 3d | 0 |
| 2 | `(1,1,1,1,1,1,0)` | 6 = 3d | 1.0e-17 |
| 4 | `(1,2,2,2,1,2,2)` | 12 = 3d | 8.5e-17 (explicit matrices saved) |
| 5 | `(2,2,3,2,2,3,1)` | 15 = 3d | 8.4e-21 in exploratory seed-0 run (`_strip_more.log`); final-run seed gave 1.5e-2 (not converged) |
| 6 | `(3,2,3,2,3,3,2)` | 18 = 3d | 2.7e-17 in exploratory seed-0 run (`_strip_more.log`); final-run seed gave 9.9e-3 (not converged) |

- Every tested pattern with `sum ranks >= 3d+1` is infeasible with a **strict
  positive loss floor** `≈0.3466`:

| d | ranks (excess 1) | sum | best loss |
|---:|:---|---:|---:|
| 2 | `(1^7)` | 7 | 0.3466 |
| 3 | `(2,1,2,1,2,1,1)` | 10 | 0.3469 |
| 4 | `(1,2,2,2,2,2,2)` | 13 | 0.3466 |
| 5 | `(2,2,3,2,3,2,2)` | 16 | 0.3506 |
| 6 | `(2,3,3,3,2,3,3)` | 19 | 0.3466 |

  Larger d tested (`_strip_theta.py`, `_strip9.py`): d=7 sum22 loss 0.3621;
  d=8 sum26/27 losses 0.734/1.096; d=9 constant rank 4 sum28 loss 0.4339;
  d=10 sum31 loss 0.4575; d=12 constant 5 sum35 loss 0.253 (optimizer less
  reliable at large d). **No >3d feasible pattern found.**
- C5 sanity check: d=4 pattern `(2,2,1,2,1)` reaches sum 8 = 2d
  (loss 9.5e-21); patterns with sum>2d have loss floor `≈0.4775` for d=3..7.
- **Finding:** numerically the maximum strip-local ratio is **3d**
  (`Tr V_P <= 3` holds on this one-message-per-column projection ansatz);
  **no strip-local falsifier was found**. A proof of `sum ranks <= 3d` for
  cyclic 7-tuples of projections is not given here (open; C5 analog appears to be 2d).
- Explicit matrices for d=4 are in `outputs/strip_matrices.npz` and
  `outputs/falsifier.json` (`strip_local.explicit_projection_matrices`), with
  adjacent product residual `<1e-15`.

## 3. Restricted families

- **Commuting / diagonal:** rigorously excluded for m=11. Simultaneously
  diagonalize; for each basis vector `e_s`, supports `S_i(s)={u:<e_s,A_i^u e_s>>0}`
  are pairwise cross-nonconfusable (confusable pair would give positive product of
  diagonal entries, contradicting `A_i^uA_j^v=0`). Picking one vertex per message
  yields an independent set of `C7 ⊠ C7` of size m; exact MILP (SciPy/HiGHS) gives
  `alpha(C7 ⊠ C7) = 10` (`n_edges=196`, optimal). Hence m<=10 for every diagonal
  protocol.
- **Uniform H (= maximally entangled general-POVM operator form):** exact
  identities in `falsifier.json → restricted_families.uniform_H_identities`:
  `p=1/(49d)`, `S=Tr(H^2)/(49d)`, `S>=49p^2` iff uniform. The baseline point has
  `S/(49p^2)=1.1506`, violating uniformity, and `p` fixes `d=40.816` — so the
  baseline cannot be a uniform-H witness.
- **Covariant ansatz over Aut(C7²):** proved lemma — for vertex-transitive
  covariance `P_i^{g u0}=U_g P_i^{u0} U_g†`, at u0 `P_i^{u0}P_j^{u0}=0` gives
  pairwise orthogonal ranges, so `sum_i rank B_i <= d` and all `Tr B_i=d/49>0`;
  hence **d >= m = 11**. Consequences: translation-covariant Weyl POVMs on C^7
  (d=7) are impossible; irreducible representations of
  `Aut(C7²)=(D14×D14)⋊S2` have dimensions `{1,2,4,8}` (from `2 dim(rho) dim(sigma) <= 8`,
  equal-factor tensors split), so **no irreducible Aut-covariant solution exists
  for d=11..16** (reducible d=11..16 reps were not exhaustively searched).
- **Direct gradient POVM search (uniform H, real, d=2,3,4; one short run each):**
  no feasible tuple; best residuals
  d=2: `povm_err=0.056`, `orth=0.108`; d=3: `0.426 / 0.161`; d=4: `1.14 / 0.254`
  (`outputs/falsifier.json → direct_povm_gradient_search`). These are short
  diagnostic searches only, not exhaustive.
- **Maximally entangled + projective POVMs:** known literature value
  `alpha_q(C7 ⊠ C7)=10` (recorded in old campaign notes, not re-proved here);
  consistent with our covariant/commuting no-gos.

## 4. Explicit local operator configurations with D=5 defect

(a) **Proportional uniform family** (`d=16`, `H=I_16/16`, `A_i^u=H/49` for all
i=1..11, u∈Z7²): `sum_u A_i^u=H`, all `A_i^u>=0`; for each of the 49 squares
`A_i(Q)=4H/49`, `V_Q=44H/49`, `R_Q=5H/49>=0`, `d(Q)=5/49`, `D=49·5/49=5`;
`psi(Q)=(1-sqrt(44/49))^2=0.002745<=d(Q)` (L1 holds). Fails global orthogonality
(`A_i^uA_j^v=H²/49² != 0`), so it is not a protocol.

(b) **Non-uniform diagonal 49-square family with indefinite R_Q** (`d=16`,
`H=I_16/16`; exact rational entries): for diagonal index k=0 put
`a_i^u(0)=(1/16)·(1/4)` on `u∈Q0={(0,0),(0,1),(1,0),(1,1)}` and 0 elsewhere;
for k=1..15 put `a_i^u(k)=(1/16)·(1/45)` for `u∉Q0` and 0 on Q0. Then
`sum_u A_i^u=H` **exactly** for every message, all `A_i^u>=0` diagonal,
all 49 square defects are `>=0` with `min d(Q)=1/12`, `sum_Q d(Q)=5`
(exact Fractions), and `R_Q` is **indefinite for 9 of 49 squares**
(for Q0 the diagonal eigenvalues are `-5/8, 1/16 (×15)`). It fails global
orthogonality (`A_i^uA_j^v` has positive (0,0) entry for u,v∈Q0, i≠j).

(c) **Single-clique indefinite example** from the old gap note:
`H=[[1/2,3/10],[3/10,1/2]]`, `A1=(8/25)diag(1,0)`, `A2=(8/25)diag(0,1)`:
`R` eigenvalues `-0.12, +0.48` (indefinite), `d=0.36`, `psi=0.1221067<=d`,
`||R||_1=0.60`.

(d) **Scope boundary (proved implication):** if the per-clique constraints are
taken to include the cross-message products `A_i(Q)A_j(Q)=0` for every 2×2
square Q and all i≠j, then they already imply the global zero-product condition:
`0<=A_i^u<=A_i(Q)` gives `ran A_i^u ⊆ ran A_i(Q) ⟂ ran A_j(Q) ⊇ ran A_j^v`,
and every confusable pair lies in some square. Hence **no strictly local D=5
counterexample can satisfy all per-square product constraints**; only the
positivity/trace/root-distance constraints admit the D=5 models (a)-(c).

## 5. Bottom line

- No explicit m=11 operator/POVM tuple with orthogonality residual `<1e-12`;
  best extraction candidate is a 16×16 PSD near-feasible tuple with
  `min eig(G_a)=+1.63e-6`, `min eig(H_0)=+8.0e-5`, `max orth product=4.90e-6`
  (2.29e-5 after `Tr H=1` scaling). **Not claimed as a code.**
- The old p=0.0005 pseudo-moment is obstructed by `d=1/(49p)=40.82` (non-integer),
  purity `d>=36`, and moment rank `530 => d>=24`.
- Strip-local inequality `Tr V_P<=3` survived all tested projection patterns
  (max ratio exactly 3, excess patterns have loss floor ≈0.3466); no falsifier.
- Commuting/diagonal m=11 is rigorously impossible; covariant ansätze require
  d>=11 and irreps of Aut(C7²) have dim<=8.
- D=5 local models exist under positivity/trace per-square constraints only;
  adding per-square cross-message products is already global.
