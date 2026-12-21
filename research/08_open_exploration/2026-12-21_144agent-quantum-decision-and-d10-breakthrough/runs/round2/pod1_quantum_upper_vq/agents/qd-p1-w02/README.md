# qd-p1-w02 — independent first-principles rebuild of the 10 V_Q Gram blocks

**Pod 1, Round 2 (task-41)** · tree `tree-a7e8c2de89848c9d`
**Status:** all checks PASS; **no indexing/validity bug in the exported VQ blocks**.
One documentation discrepancy found in `VQ_MODEL_INTERFACE.md` line 52 (stale
candidate reference, details below). No SDP solved and no `alpha*` bound claimed.

Deliverables in this directory:
[`outputs/independent_rebuild.json`](outputs/independent_rebuild.json),
[`scripts/independent_vq_rebuild.py`](scripts/independent_vq_rebuild.py),
[`scripts/vq_independent_lib.py`](scripts/vq_independent_lib.py),
[`submission.json`](submission.json),
[`logs/independent_vq_rebuild.log`](logs/independent_vq_rebuild.log).

## What was rebuilt independently

`scripts/vq_independent_lib.py` implements from scratch (no import of prior w06
`clique_localizers.py`, no reuse of the lead's `build_vq_blocks.py`):

- graph `C7⊠²`, `Q0`, `W = span{1} ∪ {A_i^u}` (dim 540), ordering
  `W[1+i*49+u] = A_i^u`;
- the old degree-3 moment parameterization (392 real vars: `p`, ten `a_d`, ten
  `b_d`, 371 triple `T3`), from the vertex-triple `same/two/dist` orbit
  definitions;
- the 4,957-variable layout: `old 392 + X 20 + E 1,463 + T 3,082`, including
  the 162 zero E orbits and 84 zero complex T orbits (verified);
- `D4(Q0)` and the `H0=S_10×D4(Q0)` adapted orthonormal bases `Q` for all 10
  isotypic sectors (orthonormality errors < 1e-12);
- the full **1080×1080 complex Hermitian** `K_V(x) = [[L_{H²},L_{H V_Q}],
  [L_{V_Q H},L_{V_Q²}]]` at any parameter vector `x`, from the moment
  definitions (old scalar functionals `cH2, cHA, cA2, cH2A, cHA1_rel,
  cAH1_rel, cAA1_rel`; X; T_V and E_V message-category sums);
- projection of full `K_V` onto the 10 `H0` multiplicity-space blocks and their
  realified row-major `sqrt2` svec rows.

## Results (exact numbers in `outputs/independent_rebuild.json`)

### Hashes / rows / conventions — all PASS

- `model/VQ_blocks_rowmajor.npz` sha256
  `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` matches
  the interface and `VQ_MODEL_SHA256.json`; all checked model files match their
  recorded hashes.
- 10 blocks, shapes `(rows,4957)`:
  rows `[3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176]`, total
  **13,552**; realified dims `[84,40,24,12,48,24,48,24,96,48]`.
- `VQ_blocks_rowmajor.npz` stores the **positive** rows `R_k`; the full
  row-major matrix stores `A_vq = -R_k` exactly (`max|A_vq + stacked R| = 0.0`),
  with all VQ `b_psd` rows zero. Hence in `A x + s = b` the VQ slack is
  `s_vq = b - A x = +R_k x = svec(K_V block)` (sign/slack convention verified).
  The only nonzero `b_psd` entry is row 3444 = 1 (`old:M2_triv` constant).
- Column-major map independently reconstructed from the 32 PSD dims equals
  `model/VQ_svec_col_row_perm.npy` exactly; `Acolmajor == Arowmajor[perm]`
  exactly; VQ part is blockwise column-major. `nnz` 3,463,538 both.

### Algebra / spectra — all PASS

- **Current round-1 strengthened SCS candidate** (`scs_vq_x.npz`,
  `p = 0.00016973879645575465`, equality residual 4.96e-8):
  - independent full 1080×1080 `K_V` min eig = **−2.126492592242528e-6**;
  - model 10-block union min eig = **−2.1264925190153423e-6** (match 7e-14);
  - svec max abs diff vs `R_k x`: **1.20e-13**;
  - full spectrum vs `H0`-copy-weighted union of blocks: max diff
    **6.8e-21** over 1080 eigenvalues.
- **Old (unstrengthened) SCS candidate** `x = T_old @ scs_probe_x`
  (`p = 0.020405447160986193`, the candidate behind the interface's
  −0.0426222975 line): independent `K_V` min eig =
  **−0.0426222974772935**, matching the interface value −0.0426222975257396
  to 4.8e-11; svec max abs diff vs model 3.1e-8 (relative 2.5e-8, float32
  model storage); full vs weighted blocks max diff 4.3e-15.
- **Random `S11×Aut`-symmetric equality-feasible points** `x = T_4208 z`
  (3 trials, `Aeq793@T` max 0.0): svec relative diffs
  `4.1e-8, 4.6e-8, 3.4e-8` (consistent with float32 `R_k` storage; max abs
  ≤2.8e-4 on svec entries of magnitude ~10^3–10^4); full-vs-weighted-block
  spectra max diffs ≤2.8e-11.
- Raw unconstrained random `x∈R^4957` also agrees to relative 2.4–3.3e-8
  (so the exported linear coefficient maps match our first-principles formulas
  as linear maps, not only on the equality subspace).
- **Direct-moment check** of the exported message-independent formula
  `tau(H V_Q A_{j,v}) = cHA1_rel[0,v]+(m−1)cHA1_rel[1,v]` against the raw
  definition `sum_i sum_{p,u} tau(A_0^p A_i^u A_{j,v})`: max diff ≤3.5e-13 at
  SCS and random `T z` (confirms the sum-rule equivalence; no discrepancy).

### Explicit valid protocols: `K_V >= 0` — PASS

`K_V` is the Gram matrix of `{H w, V_Q w}_{w∈W}` in the Hilbert–Schmidt inner
product `tau(U†V) = Tr(U†V)/d`; the operator-level test constructs it directly
from explicit matrices (not from the 4,957-var x map).

| protocol | dim K_V | constraint residuals | min eig `K_V` |
|---|---:|---|---:|
| m=10 Hales rank-1 (10-site independent set) | 982×982 | sum-rule 0, zero-product 0, effects PSD | −5.6e-15 |
| m=10 random direct sum of 8 Hales automorphism images, random weights | 982×982 | sum-rule 0, zero-product 0, effects PSD | −1.2e-17 |
| m=11 arbitrary random POVM tuple (d=3, Ginibre/power effects normalized per message; not zero-product-valid) | 1080×1080 | sum-rule 5.6e-16; zero-product violation 4.9e-4 | −1.1e-16 |

(The random m=11 POVM tuple is not a protocol; it confirms the purely
algebraic Gram PSD property for arbitrary self-adjoint H, V_Q. No explicit
valid m=11 protocol is known: that is the open `alpha*(C7⊠²)∈{10,11}`
question. Valid m=10 protocols are tested exactly.)

## Discrepancy found (documentation only; no block error)

`VQ_MODEL_INTERFACE.md` line 52 states: "Full-space validation at the Round-1
SCS candidate: direct 1080×1080 `K_V(x)` min eig = −0.042622297525739636".
That value belongs to the **old, unstrengthened** SCS candidate
(`scs_probe_x.npz`, `p=0.020405447160986193`, reconstructed via
`reduction_map.npz`); we reproduce it to 5e-11. The current round-1
strengthened SCS candidate `scs_vq_x.npz` (`p=0.00016973879645575465`,
the one in §5) gives `K_V` min eig **−2.1265e-6**, matching the model VQ
blocks and the SCS PSD residual. **No indexing or validity issue in
`model/VQ_blocks_rowmajor.npz` or `VQ_full_*`; line 52 should say "old
pre-strengthening SCS candidate" or quote −2.1265e-6 for the current one.**
Also note the old candidate's `Aeq793 @ x` residual is 4.27 (expected: it was
not solved on the augmented 793-row system).

## Reproduce (CPU only, pinned interpreter)

```bash
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w02
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/independent_vq_rebuild.py
```

~40 s, writes `outputs/independent_rebuild.json`; log captured in `logs/`.
No `__pycache__`/`.pyc` left. No SDP solve, no certificate, no `alpha*` claim.
