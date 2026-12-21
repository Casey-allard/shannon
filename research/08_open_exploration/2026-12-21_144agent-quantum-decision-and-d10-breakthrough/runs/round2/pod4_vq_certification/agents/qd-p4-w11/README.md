# qd-p4-w11 — Round-2 symmetry / facial / redundant-constraint reduction of the V_Q-strengthened degree-4 SDP

**Agent:** qd-p4-w11 · **Pod:** pod4_vq_certification · **Task:** task-44 (Round 2) · **Status:** complete (structural/reduction analysis only; no SDP certificate claimed).

Inputs (read-only): Pod1 corrected model in
`../../pod1_quantum_upper_vq/model/` (re-exported 11:23 ET after the sign-bug erratum),
`VQ_MODEL_INTERFACE.md`, `../../../../round1/pod1_quantum_upper/agents/qd-pod1/outputs/`,
`.../qd-p1-w01/outputs/inequality_redundancy.json`, `.../qd-p1-w14/outputs/`.

## 0. Sign-bug erratum verified and covered

The first Pod1 export (11:11 ET) stacked the 10 V_Q blocks as **+R** in `Apsd` although the
conic convention requires `A=-R`; that enforced `K_V(x)<=0` (invalid). We independently
detected this (for every VQ block `max|A+R|=0.0`), and re-ran the whole analysis on the
**corrected 11:23 ET export** where `A_red = -R @ T` exactly
(`max|A_red + R T|=0.0`, all 10 blocks). All numbers below are sign-invariant structural
counts and apply equally to the corrected model; the assembled reduced system uses the
corrected `A=-R` sign. The Round-1 `scs_vq_probe.py` result (`p≈1.70e-4`) used `+R` and
is withdrawn by Pod1; we make no claim from it.

## 1. Symmetry / orbit / quotient counts (independently recomputed)

- `Aut(C7⊠C7) = D7 wr S2`, order **392** (392 distinct affine permutations; all verified
  graph automorphisms; pointwise Q0 stabilizer trivial). `S11` order **39,916,800**;
  combined `S11 × Aut` order **15,647,385,600**; stabilizer `H0 = S10 × D4(Q0)`
  order **29,030,400** (`D4(Q0)` order **8**; Q0 a 4-clique).
- `Aut` orbits: vertices **1**; unordered pairs incl. diagonal **10**; edges **2**;
  ordered pairs **10**; maximal 4-cliques **1**. `D4(Q0)` on ordered vertex pairs:
  **325** orbits. H0 site-pair orbit index: `5 × 325 = 1625`.
- Variable/orbit counts (as built): old degree-3 **392** (`p`1 + `a_d`10 + `b_d`10 +
  third-moment real 371); `X` **20**; `E` **1,463**; `T` **3,082**; total **4,957**.
  `E`/`T` come from 5 orbit categories × 325 site-pair orbits = 1,625 each (zero-product
  rules remove 162 E and 84?/372 real T columns; net counts above are the exported ones).
- D4 isotypic multiplicities `(A1,A2,B1,B2,E)=(10,3,6,6,12)`. Exported block structure:
  12 old blocks (10 complex Hermitian sizes `[21,10,6,3,12,6,12,6,24,12]` + 2 real symmetric
  sizes `[50,49]`) + 10 K blocks + 10 V_Q blocks with realified dimensions
  `[84,40,24,12,48,24,48,24,96,48]` (complex sizes `[42,20,12,6,24,12,24,12,48,24]`).
- **Block-diagonalization status:** the model is already fully reduced to the
  `S11` triv/std × D4 irreps (32 blocks). No further group block decomposition remains.
  The remaining exact tractability gains are: native complex Hermitian cones,
  exact equality elimination (already `T`), and facial/common-kernel reduction.

## 2. Exact redundancy / reduction counts (corrected model)

| item | raw | reduced / finding |
|---|---:|---|
| variables | 4,957 | **4,208** after exact equality elimination `x=T z` (`T`: 4957×4208, nnz 18,745); `max|Aeq793 T|=0.0` |
| PSD blocks / svec rows | 32 / **33,048** | 22 base (19,496 rows) + 10 VQ (13,552 rows) |
| augmented equality rows | 793 | exact rank **749** (primes 1e9+7 and 998244353 agree) → **44 redundant** rows; old 53 eq rows exact rank **27** (26 redundant) |
| inequality rows | 44 | rank 21 over Q; restricted to free space rank **17**; **19 essential / 25 implied** modulo equalities with nonnegative RHS-compatible witnesses (independent HiGHS LP; matches w01) |
| zero PSD svec rows | 5,134 / 33,048 (15.54%) in raw 4,957 coords | **5,282 / 33,048 (15.98%)** after `T` (base 3,477, VQ 1,805) — constant-zero matrix entries |
| common-kernel facial reduction (free coords) | 1,219 real block dims | **1,158** dims (−61); rows **33,048 → 30,517** |
| — base 22 blocks | 771 dims, 19,496 rows | 718 dims, 17,449 rows (53 kernel dims; matches w14) |
| — VQ 10 blocks | 448 dims, 13,552 rows | 440 dims, 13,068 rows (8 kernel dims: `VQ:A1_triv` 4, `VQ:A1_std` 4; the other 8 VQ blocks have kernel 0) |
| native complex Hermitian cones | 33,048 realified rows | **17,494 rows** before facial (−15,554 = 47.1%); **16,219 rows** after facial (−14,298) |

- **Native complex Hermitian reformulation** replaces realified `2n×2n` PSD blocks for the
  10 old complex + 10 K + 10 VQ blocks by `n×n` complex Hermitian PSD blocks (same feasible
  set; real cone dimension `n(2n+1)→n²`); the two `M2` real symmetric blocks (`50,49`) are
  unchanged. This is the single largest exact row reduction.
- **Facial reduction** uses exact-coordinate-derived `G=Σ_j A_j²`; kernel dims by relative
  eigenvalue threshold (`tol=max(1e-9*maxeig,1e-8)`), residual of kernel bases ≤1.4e-8
  (largest on `VQ:A1_triv`; most are ~1e-12). Numerical structure, not an exact algebraic proof.
  Combined `K+VQ` common kernels: 4 in `A1_triv`, 4 in `A1_std`, 0 in all other sectors
  (so the VQ kernel is contained in the K kernel in A1; in B1/E the VQ block is positive
  definite on the K-kernel directions).
- **V_Q block structural facts (threshold 1e-9):** zero svec rows (full coords) 534, 110, 48,
  12, 170, 42, 168, 42, 626, 156 for the 10 VQ blocks; duplicate nonzero rows 1439, 210, 117,
  21, 468, 78, 468, 78, 1872, 300 (many are structural repeats from realifying `[[Re,-Im],[Im,Re]]`,
  where the A-part appears in both diagonal blocks; they are **not** dropped from PSD
  semantics). VQ blocks couple `X` (all 20), large parts of `E`/`T`, and only
  `VQ:A1_triv` sees old columns (288 of 392); every VQ block touches all 4,957 raw columns
  because the 552 zero-product columns eliminated by `T` still appear linearly in VQ rows.
- **Constraint retention:** all semantic equality/inequality rows stay in the ledger;
  the `Aineq19` subset is an optional exact nonnegative-consequence compression only.

## 3. Assembled reduced system (`outputs/reduced_system/`)

- `T_4208.npz` — exact equality-elimination parameterization (4957×4208, 18,745 nnz).
- `Apsd_red_rowmajor_corrected.npz` — 33,048×4,208 row-major PSD map, corrected sign
  (`A=-R`), 6,811,320 nnz; ours equals Pod1's corrected reduced matrix exactly.
- `Aineq44_red.npz`, `bineq44_red.npy`, `q_red4208.npy` — equality-eliminated inequalities
  (full 44-row semantic ledger) and objective.
- `Aineq19_essential_red.npz`, `bineq19_essential_red.npy` — optional 19-essential-row subset
  (indices `[1,2,6,10,14,15,18,19,22,26,27,30,31,34,35,38,39,42,43]`).
- `block_metadata.json` — per-block dims, row ranges, kernel dims, facial row counts, native
  complex Hermitian dims/rows, reduced zero-row counts.
- `../facial_reduction.json`, `../facial_kernels.npz`, `../facial_complements_Q.npz` —
  per-block common kernels `K_k` and orthonormal complements `Q_k` for optional facial
  projection `B_k(x) ↦ Q_k^T B_k(x) Q_k`.
- `../reduction_analysis.json` — consolidated machine-readable ledger (all numbers, hashes,
  sign verification, LP essential rows); `../part1_counts.json`, `../part2_facial.json`.

## 4. Honest limitations

- Facial kernels are numerical (double precision); no exact algebraic proof of common
  kernels is asserted. Counts of zero/duplicate rows are threshold-based structural
  diagnostics from float32/float64 exports (true zero entries were exact 0.0 in exports;
  threshold 1e-8/1e-9 separated numerical noise ~1e-38 from true coefficients ≥1).
- Dropping zero svec rows from `A` is safe only with the corresponding fixed-zero cone
  coordinate retained; duplicate realified rows are redundant scalar rows but PSD semantics
  require the full matrix (use native complex cone to remove them properly).
- No SDP solve or `alpha*(C7⊠2)<=10` claim is made here; no certificate from the withdrawn
  `+R` export is used.

## 5. Reproduction

```bash
cd runs/round2/pod4_vq_certification/agents/qd-p4-w11
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/analysis_part1.py      # orbits, ranks, redundancy, VQ row stats (~17s)
$PY -B -W error scripts/analysis_part2_facial.py  # common kernels, native-cone rows (~26s)
$PY -B -W error scripts/analysis_part3_assemble.py # reduced system + consolidated ledger (~2s)
```
