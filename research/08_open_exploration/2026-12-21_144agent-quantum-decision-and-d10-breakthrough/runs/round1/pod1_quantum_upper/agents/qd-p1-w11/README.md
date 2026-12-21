# qd-p1-w11 — independent from-first-principles rebuild and audit of the degree-4 clique-localizer K-lift

**Status: PASS (57/57 checks; 3 reporting/strength discrepancies, none invalidating the SDP or any Farkas certificate derived from it).**

- Tree: `tree-a7e8c2de89848c9d`, shared task `task-35`, pod `pod1_quantum_upper`.
- Writes only under this directory. No git, no installs, CPU only
  (`CUDA_VISIBLE_DEVICES=""`, pinned Python 3.15 with `-B -W error`,
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`).
- Deliverables: `scripts/rebuild_blocks.py`, `outputs/rebuild_check.json`,
  `README.md`, `submission.json`.
- Runtime: ~12.5 s. Reproduce:

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w11
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/rebuild_blocks.py
```

Read-only inputs: the prior w06 export
`2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/`
and the w01/w05 diagnostic JSONs (for the nnz-claim audit). No prior Python
code is imported or executed by the rebuild.

## Verified structure of the prior export (all exact / tight tolerance)

| item | result |
| :--- | :--- |
| variables | **4,957** = old 392 + X 20 + E 1,463 + T 3,082; offsets old/X/E/T = 0/392/412/1875 |
| PSD blocks | **22 realified** = 12 old + 10 doubled K-master blocks |
| realified dims | **[42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]** |
| K complex sizes / copies | plain K sizes `[42,20,12,6,24,12,24,12,48,24]`; copies `[1,9,1,9,1,9,1,9,2,18]`; weighted realified dim 2160; old weighted 1620 |
| PSD svec rows | 19,496 (`Σ n(n+1)/2`) |
| A | **19,593 × 4,957**; stored nnz **749,500**; true nnz **269,877**; A stored pattern includes dense explicit-zero equality/inequality rows |
| equality | 53 rows = 3 closed-b + 50 E_sum rows; **exact rank over Q = 27**, nullspace 4,930; 36 distinct rows; 955 true nonzeros; rebuilt **elementwise exactly** |
| inequality | 44 rows; **exact rank over Q = 21**, 23 rank-redundant; 251 true nonzeros; labels and rows rebuilt **elementwise exactly** |
| b, q | b has 2 nonzeros (PSD const 1 at row 3444, ineq rhs 1 at row 19550); q = −e_p at index 0 |
| X orbits | **20** real orbits = {same, different} message × 10 Aut vertex-difference orbits; **3 identically-zero X orbits** `[0,1,4]` with keys `(0,0,0),(0,0,1),(0,1,1)` = different messages & confusable vertices; columns **392,393,396** |
| extra exact zero rows | E: 177 orbits / 177 real cols; T: 186 orbits / 372 cols; with the 3 X cols = **552** missing scalar zero columns (consistent with w01; not added to the export) |
| export hashes | all m=11 export SHA-256 entries match |

### Independent rebuild method

1. Geometry: `Z7^2`, C7⊠C7 closed neighbourhood = Chebyshev distance ≤ 1,
   representative clique `Q0={(0,0),(0,1),(1,0),(1,1)}`.
2. `D4(Q0)` and `D4(vertex0)` are generated explicitly (order 8, relations
   checked); integer isotypic bases are built by exact character projection
   `M_ρ = Σ χ_ρ(g) U_g` and exact rational RREF pivot columns. Multiplicities
   `A1:10, A2:3, B1:6, B2:6, E:12` (both groups), intertwining error 0.
3. The complete 392-parameter degree-3 moment parameterization (vertex/triple
   orbits, `same/two/dist`, re/im pairing) is rebuilt from scratch; its 392
   variable names match `variable_ordering.json` **exactly**.
4. The full single-message clique master localizer
   `K_0(Q0) = [[L_{H²}, L_{H B₀}], [L_{B₀ H}, L_{B₀²}]] ⪰ 0`,
   `B₀=Σ_{u∈Q0}A_0^u`, `H=Σ_u A_0^u`, `L_P[w,w']=τ(w†Pw')` on
   `W=span{1}∪{A_{j,x}}` (dim 540 at m=11), is compressed with integer
   symmetry-adapted bases `R_g` for `H0=S_{m-1}×D4(Q0)`. The orbit-sum formula
   is evaluated in **exact int64 Gaussian arithmetic**:
   - `HH`/X columns: `Σ_{(s,t)∈orbit} R_s^T R_t` with message factors
     `K'` / `K'(K'-1)` (trivial) and `+2` / `−2` (standard);
   - `HA`/T columns: same with coefficient `+1` and `±i` for the paired real/imag variables;
   - `AA`/E columns: same with the Hermitian `E[swap(o)]=conj(E[o])` pairing;
   - old degree≤3 parts: `cH2, cHA, cA2, cH2A, cAA1, cHA1, cAH1` rebuilt
     exactly from the triple-moment parameterization.
5. The same is done for the ten old degree-3 localizer blocks with
   `D4(vertex0)` bases and for the two old real M2 blocks
   (`M2_triv`: `√11 p` couplings and constant 1; `M2_std`).

### Consistency with w06/w03

- All **10 K master blocks**: after recovering the orthogonal multiplicity-basis
  change `O` (from the stacked Sylvester equation at two random points),
  `max |O† A_w06 O − A_ours| = 2.39e-12` elementwise over the full coefficient
  arrays (`HH,HA,AA`); relative Frobenius error ≤ ~1e-13; converting back to the
  exact integer rational basis rounds to the **exact rebuilt Gaussian integers
  with 0 mismatches** (all 10 blocks).
- All **10 old localizer blocks**: same test, `max |diff| = 1.08e-13`, relative
  Frobenius ≤ 5.1e-14, **0 integer mismatches**. The old localizer blocks have
  deterministic kernels (zero-product annihilation of `A_0^{(0,0)}` on
  `A_j^v`, `j≠0`, `v` confusable with 0) with dimensions
  `[3,3,0,0,1,1,1,1,2,2]` for `[A1_triv,A1_std,A2_triv,A2_std,B1_triv,B1_std,B2_triv,B2_std,E_triv,E_std]`;
  the comparison accounts for that kernel and still matches to ~1e-13.
- Both **M2 blocks**: coefficient and constant matrices match exactly
  (max abs diff 0.0).
- Full independent `K(x)` (1080×1080, built directly from operator moments at a
  random parameter vector): Hermiticity error 0; compression
  `Q_g† M_full Q_g` vs rebuilt reduced blocks max abs error **1.36e-12**;
  spectrum vs union of exported reduced blocks repeated by copies max abs
  error **4.00e-11** (1080 eigenvalues); `H0`-generator invariance
  (message transposition (1 2), D4(Q0) rotation) error **3.66e-15**.
- w03's structure checks (block sizes, copies, weighted dims, 19,496 rows)
  are reproduced; see discrepancy D2 for one auxiliary orbit-split count.

## Discrepancies / cautions (none invalidates the SDP)

**D1 — the claimed “conic svec nnz 1,523,393” is NOT the true exported svec support.**
- Exact exported PSD-svec nonzero support: **268,671** = 212,352 (K blocks) + 56,319 (old blocks + M2).
- Including the 1,206 true nonzeros of the equality/inequality rows (955+251) gives the exact true A support **269,877** (749,500 stored entries because the linear rows are saved dense with explicit zeros).
- 1,523,393 is reproduced in `w01/outputs/reduction_r2.json` and equals w05's pre-threshold `SvecBlock.coef_svec.nnz`; it **varies with m** (w05's own m=10 build reports `coef_nnz = 1,528,868`, difference 5,475), so it counts floating-point roundoff nonzeros in w06's raw coefficient arrays, not structural support. The exported numeric A is correct; do not cite 1,523,393 as an exact nnz or use it as a structural invariant.

**D2 — w03 auxiliary split count.** w03 `structure_r2.json` reports
`E_fixed_orbits_active=173, E_paired_orbit_pairs=645`; the correct full-TE-orbit
swap decomposition is **105 fixed active orbits + 679 swapped pairs**
(105+2·679=1463). Both splits sum to the same 1,463 real E parameters, so the
SDP/model is unaffected; the counts in `structure_r2.json` are an auxiliary
diagnostic error (their per-category vertex-orbit counting ignores that the
full TE swap maps message category cat1↔cat2).

**D3 — missing valid constraints confirmed (validity not affected).** The
export leaves the 3 X zero orbits, 177 E extra-zero orbits and 186 T
extra-zero orbits (552 scalar columns) free, and the X/E/T sum-rule identities
are not added. Missing valid constraints only weaken the relaxation; no wrong
orbit sum, missing localizer block, Hermiticity/sign error, or invalid
constraint was found in the 10 K master blocks or the old 12 blocks. An
infeasibility/Farkas certificate for this relaxation would remain valid for
the true degree-4 moment cone (though the missing rows may need to be added to
make the relaxation strong enough to be infeasible).

## Honest scope

This work verifies the model/export structure and rebuilds the block
coefficients; it produces **no `alpha*(C7⊠²)≤10` certificate** and no claim
about `alpha*(C7⊠²)` (still in {10,11}). It has no dependence on any other
Pod-1 Round-1 outputs.
