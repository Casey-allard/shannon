# qd-p4-w03 — Round-2 independent validation of the 10 V_Q Gram localizer blocks (13,552 svec rows)

**Agent:** `qd-pod4/qd-p4-w03` (Round-2 task-44).
**Write dir:** `runs/round2/pod4_vq_certification/agents/qd-p4-w03/` only.
**Verdict: VALID_BLOCKS — no critical invalidity found in the corrected V_Q blocks/rows.**
Minor numerical caveats below; they do not invalidate the blocks or the corrected sign.

## Inputs read (read-only)

* `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` (updated erratum/interface)
* `runs/round2/pod1_quantum_upper_vq/model/*` — **corrected 16:23:35Z (11:23 ET) export**, manifest
  `VQ_MODEL_SHA256.json` (`ab7f1a54…` aggregate; 18/18 listed files hash-verified)
* `runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/` — `reduction_map.npz`,
  `scs_probe_x.npz` (Round-1 SCS candidate on the old unstrengthened K-lift),
  `scs_vq_x.npz` (withdrawn invalid-sign run), `vq_blocks.npz`, `vq_blocks_meta.json`
* prior `lq-p4u-w06/clique_localizers.py` (read-only orbit/layout/old functionals) for the direct
  1080×1080 reconstruction.

## 1. Corrected export / sign / assembly checks (all exact)

* All **18/18** manifest files match expected sha256 + byte size; exported_utc `2026-12-21T16:23:35Z`.
* `VQ_blocks_rowmajor.npz` sha256 `b05bd57f…0dd315` equals the Round-1 `vq_blocks.npz`; 10 blocks
  `R0..R9`, shapes `rows × 4957`, total **13,552 rows** = 19,496 old + 13,552 VQ = 33,048 PSD rows.
  Each block has `rows = d(d+1)/2`, `d = nreal = 4b`, `nc = d/2 = 2b` (dims 84,40,24,12,48,24,48,24,96,48).
* **Sign corrected:** last 13,552 rows of `VQ_full_Apsd_rowmajor.npz` equal **−Rstack exactly**
  (`max|tail+R|=0`; `max|tail−R|=1.4e3`, so not +R); `b_psd` VQ tail is all zero. With conic
  `Ax+s=b`, VQ slack is `b−Ax = +svec(K_V(x)) = +R x`, as required. (The earlier +R export would
  have imposed −K_V⪰0; superseded.)
* Row-major/column-major: `Apsd_colmajor == Apsd_rowmajor[perm]` exactly (maxdiff 0); `perm` is a
  permutation and its VQ tail is exactly the per-block column-major ordering (outer j, inner i≤j).
* Reduced exports: VQ tail of `red4208_Apsd_rowmajor == (full VQ tail) @ T` exactly (maxdiff 0);
  reduced colmajor tail equals permuted reduced rowmajor tail exactly (maxdiff 0).

## 2. svec symmetry / structural rank / duplicate and zero rows

For each of the 10 blocks we checked the realified-Hermitian structure
`S = [[A,−B],[B,A]]` (`K = A+iB` Hermitian), i.e. for row-major upper-triangle svec of a
`d×d` real symmetric matrix (`d=2nc`):

* **A duplicate rows:** top-left `(i,j)` rows equal bottom-right `(nc+i,nc+j)` rows.
  Bitwise **exact** for all blocks: e.g. A1_triv 903/903, E_triv 1176/1176, total all expected
  pairs (maxdiff 0.00e+00).
* **B antisymmetry:** rows `(i,nc+j)` equal negative rows `(j,nc+i)`, `i<j`; and top-right diagonal
  rows `(i,nc+i)` are zero. These hold to float32 subnormal roundoff, max absolute deviation
  **≤2.01e−14** (complex Hermitian noise ~1e−14 cast to float32); they are **not bitwise exact zero**
  (this is a benign numeric rounding artefact, not a structure/validity error).
* Structural counts per block (redundant rows = `dup_pairs + zero_diag_rows + neg_pairs`):
  effective independent row ceiling `nc²`; redundant = `nc²+nc`. E.g. A1_triv: 903 dup pairs,
  42 zero-diag rows, 861 neg pairs → redundant 1806, effective 1764; E_triv: 1176 dup, 48 zero,
  1128 neg → redundant 2352, effective 2304.
* All **13,552 rows hashed** (float32 exact bytes): unique rows **8112**, duplicate rows beyond first
  **5440**, duplicate groups 3481, max group size 1752. Whole-matrix exact-zero rows per block:
  `[504,102,40,10,154,37,148,37,587,148]`, sum **1767** (includes structural zero entries/rows;
  all blocks are nonzero coefficient arrays; whole-block arrays all distinct). No duplicate blocks.

## 3. Evaluation at candidates (float64 eigenvalues of exported float32 R)

### Round-1 SCS candidate `x = T @ scs_probe_x["x"]` (old K-lift feasible point, `p=0.020405447160986193`)

Union min eigenvalue of the 10 reduced blocks: **−0.04262229752573979**.
5 trivial-sector blocks are indefinite, 5 standard-sector blocks are positive:
`A1_triv −4.26222975257e−2` (3 complex eigs <−1e−6), `A2_triv −9.24004353108e−3` (2),
`B1_triv −8.94419972281e−4` (1), `B2_triv −9.78097511457e−4` (2), `E_triv −1.19534728618e−3` (3);
all five `*_std` blocks min eig ≥ +1.895e−3. All 10 blocks have full numerical rank (`nc/nc`) at
threshold 1e−8. Reconstructed complex blocks have Hermitian error 0 and realification consistency
error ≤5.6e−17. This is the intended signal: the old candidate violates the new valid V_Q constraint.

### Withdrawn invalid-sign SCS point (`scs_vq_x.npz`, produced with the old +R model)

Labeled **withdrawn / not evidence** per interface erratum. Evaluated only as a diagnostic:
union min eig −2.12649259e−6 (max +5.77e−6); all blocks nearly zero scale; scalar τ(V_Q²) is
negative (§5). It is not a feasible point for the corrected model.

### Zero point `x=0` (exact feasible point of corrected homogeneous conic system)

`Aeq x=0`, min `b_psd=0`, min `b_ineq=0`, all 10 VQ matrices exactly zero (rank 0, PSD).
This is the PSD-by-construction trivial Gram factorization (zero vectors); no nontrivial feasible
candidate was on disk to numerically factor a nonzero PSD Gram matrix. The Gram identity
`K_V = Gram{Hw,V_Qw}` is verified through the direct operator-moment reconstruction below.

## 4. Full-space direct 1080×1080 reconstruction vs reduced union (Round-1 candidate)

Direct full-space `K_V(x)` built independently from `W=span{1}∪{A_{j,x}}` (540×2 = 1080) using the
old orbit/functionals (no reliance on `vq_blocks.npz`):

* Hermiticity error before symmetrization: **0.0**; shape (1080,1080); eigenvalues float64.
* **Direct min eig = −0.042622297477293514**; max eig 2.6737433987330474; 14 complex eigenvalues
  <−1e−6; numerical rank 1080/1080 (|eig|>1e−8).
* Reduced-block union min = −0.04262229752573979; difference `union − direct = −4.844627e−11`
  (absolute 4.845e−11; relative 4.845e−11 ≈ 1e−10, ~9 significant decimals agreement).
  **The interface line quoting the same −0.042622297525739636 for direct and reduced is a minor
  float32-rounding overstatement:** the reduced union is −0.042622297525739636…, the direct
  float64 value is −0.042622297477293514; they agree to ~4.8e−11 absolute, not last-digit exact.
  No sign/permutation/scale error — the difference is consistent with float32 quantization of
  exported R. Both values violate PSD by ~4.26e−2.
* Full-space compressions at Round-1 candidate:
  `L_{H²}` (top-left 540 block) min eig **+6.249611e−3**; `L_{V_Q²}` (bottom-right) min eig
  **+2.589349e−3**; `L_{(H−V_Q)²}` compression min eig **−7.508609e−2** (indefinite).
* `K_0` (prior old localizer) at same candidate min eig −1.6185921796222306e−17 (reproduces Pod1).

## 5. Trace / scalar operator-inequality evaluation

At Round-1 candidate (`p=0.020405447160986193`), with normalized trace τ:
`τ(H)=49p=0.999866911`, `τ(V_Q)=44p=0.897839675`, `τ(R_Q)=τ(H)−τ(V_Q)=0.102027236`;
`τ(H²)=0.999743621`, `τ(H V_Q)=0.897728966`, `τ(V_Q²)=0.897161556`,
`τ(R_Q²)=τ(H²)−2τ(HV_Q)+τ(V_Q²)=0.101447246`; 2×2 principal block
`[[τ(H²),τ(HV_Q)],[τ(HV_Q),τ(V_Q²)]]`: det **+0.091014247**, min eig +0.049259580,
Schur margin `τ(V_Q²)−τ(HV_Q)²/τ(H²)` = +0.091037587. All scalar inequalities valid for a genuine
protocol hold at this candidate (τ(H²)≥0, τ(H²)≤τ(H), τ(V_Q²)≥0, det≥0, τ(R_Q²)≥0, τ(V_Q)≤τ(H)).
Thus the indefiniteness of K_V at this point is a genuinely higher-dimensional/operator effect,
not a failure of these scalar trace tests.

At the withdrawn invalid-sign point: `τ(V_Q²)=−1.584831e−7<0`, 2×2 det `−1.22758e−11<0`,
`τ(R_Q²)=−3.18679e−6<0` — scalar inequalities already fail; not a feasible point of the corrected
model (p=1.697e−4). At x=0 all quantities are zero.

## 6. Critical-invalidity assessment

No critical invalidity in the 10 V_Q blocks / corrected export:
* hashes match; corrected sign `A=−R` verified exactly on all 13,552 rows; column-major permutation,
  reduced T-multiplication and blockwise ordering verified exactly;
* realified-Hermitian svec structure holds (A duplicate rows bitwise exact; zero-diagonal/B-antisymmetry
  to ≤2.01e−14 float32 roundoff);
* the Round-1 SCS candidate is correctly detected as violating the new valid constraint
  (K_V min eig ~−0.042622); the old +R export and its withdrawn point are properly superseded;
* the only caveats are (i) the interface's "exact match" of direct vs reduced is actually ~4.8e−11
  absolute (float32 rounding), and (ii) top-right diagonal zero/B-neg rows are tiny float32-roundoff
  values rather than bitwise zero. Neither changes any block, sign, or margin materially.
* No nontrivial feasible point of the corrected strengthened model was on disk; PSD-by-construction
  was verified at x=0 (zero blocks) and via the exact Gram/operator construction identities.

## 7. Files

* `scripts/validate_vq_blocks.py` — runnable exact/float64 validation script (pinned python `-B -W error`).
* `outputs/validate_vq_results.json` — full machine-readable results.
* `outputs/validate_vq_log.txt` — captured log.
* `outputs/run_stdout.txt` — raw stdout of final run.
* `README.md`, `submission.json`.

Run:
```bash
cd "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w03"
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/validate_vq_blocks.py
```
Exit 0; no `__pycache__`/binaries. Only this agent directory was written.
