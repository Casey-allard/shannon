# qd-p2-w03 — independent orbit/representation audit of the 10 V_Q reduced blocks

**Agent:** `qd-p2-w03` (Pod 2, `pod2_vq_model_cert`, Round 2, task-42)
**Assignment:** independent orbit/representation audit of the 10 `V_Q` reduced
blocks: rebuild `H0 = S_{m-1} × D4(Q0)`, `D4(Q0)` bases/multiplicities, action
on the doubled space (H-word and V_Q-word sectors: HH, HA, AA), copy counts
(triv/std), block sizes `[42,20,12,6,24,12,24,12,48,24]`, total dim 1080, and
real svec row counts per block summing to 13,552; compare against Pod1
`vq_blocks_meta.json` + `vq_blocks.npz` shapes (and the canonical Round-2
model) and report any mismatch.
**Status:** **AUDIT PASS — no critical mismatch, no missing irrep, wrong copy,
wrong dimension, or wrong m-factor found.** `critical_mismatch=false`;
`mismatches=[]`, `warnings=[]`.
**Scope:** representation/orbit audit + metadata/shape/hash consistency + one
secondary SCS evaluation check; NOT a certificate, NOT a coefficient-level
re-derivation of every HH/HA/AA entry, and no `<1e-12`/certificate claim.

All writes are confined to this agent directory. Every Python command used
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No imports from Pod1/W06 code were used by the audit script: the group,
characters, projectors, bases, ranks, blocks and svec counts are rebuilt from
first principles with numpy.

---

## 1. Verdict and key numbers

- `Aut(C7⊠C7)` order **392** (all 153,664 composition pairs closed);
  `D4(Q0)` stabilizer order **8**, with `r(x,y)=(1-y mod 7, x)`,
  `s(x,y)=(y,x)`, `r^4=s^2=1`, `srs=r^{-1}`.
- `D4(Q0)` vertex multiplicities (character inner products AND explicit
  projector ranks) `(A1,A2,B1,B2,E) = (10,3,6,6,12)`;
  `10+3+6+6+2*12=49`. Basis intertwining/orthogonality errors `<1e-10`.
- Word space `W = span{1} ∪ {A_{j,x}}`, `dim W = 1+11*49 = 540`.
  `H0 = S_{10} × D4(Q0)`. `C^{10}=triv⊕std` (std dim 9 = m-2). In `W`,
  for each D4 irrep `ρ` with dim `dρ` and vertex multiplicity `cρ`:
  - `triv_S ⊗ ρ` multiplicity `b = 2cρ + [ρ=A1]`,
  - `std_S ⊗ ρ` multiplicity `b = cρ`.
- Doubled space `W ⊕ W` (`H`-word sector ⊕ `V_Q`-word sector, dim 1080):
  - complex reduced block size `2b` (two sectors × b-dimensional multiplic-
    ity space; each block has HH/HA/AA `b×b` subblocks),
  - copies in full K: triv `(1,1,1,1,2)`, std `(9,9,9,9,18)`
    (i.e. `dim(sector)·dρ`),
  - full dimension `Σ copies·2b = 1080`,
  - realified symmetric dim `nreal = 2·(2b)=4b`,
  - real svec rows `nreal(nreal+1)/2`; sum **13,552**.

Rebuilt table (matches Pod1 meta and npz exactly):

| k | block | dρ | cρ | b | complex 2b | copies | rank on W | rank on W⊕W | nreal | svec rows |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `A1_triv` | 1 | 10 | 21 | 42 | 1 | 21 | 42 | 84 | 3570 |
| 1 | `A1_std` | 1 | 10 | 10 | 20 | 9 | 90 | 180 | 40 | 820 |
| 2 | `A2_triv` | 1 | 3 | 6 | 12 | 1 | 6 | 12 | 24 | 300 |
| 3 | `A2_std` | 1 | 3 | 3 | 6 | 9 | 27 | 54 | 12 | 78 |
| 4 | `B1_triv` | 1 | 6 | 12 | 24 | 1 | 12 | 24 | 48 | 1176 |
| 5 | `B1_std` | 1 | 6 | 6 | 12 | 9 | 54 | 108 | 24 | 300 |
| 6 | `B2_triv` | 1 | 6 | 12 | 24 | 1 | 12 | 24 | 48 | 1176 |
| 7 | `B2_std` | 1 | 6 | 6 | 12 | 9 | 54 | 108 | 24 | 300 |
| 8 | `E_triv` | 2 | 12 | 24 | 48 | 2 | 48 | 96 | 96 | 4656 |
| 9 | `E_std` | 2 | 12 | 12 | 24 | 18 | 216 | 432 | 48 | 1176 |

Totals: `Σ rank on W = 540`; `Σ rank on W⊕W = Σ copies·2b = 1080`;
`Σ 2b = 224`; `Σ b = 112`; `Σ nreal = 448`; `Σ rows = 13,552`.

The block sizes `[42,20,12,6,24,12,24,12,48,24]` are the complex reduced
doubled-space sizes `2b`; note they sum to 224, and the full dim 1080 is
`Σ copies·(2b)` (equivalently the doubled representation rank). Pod1 meta's
`nreal` is `4b = 2·(2b)` (realified symmetric dimension) and `rows =
nreal(nreal+1)/2`.

---

## 2. Independent rebuild (`scripts/audit_vq_representation.py`)

1. **Group.** Enumerated all 392 affine maps `Z7²→Z7²` of form
   `(x,y)→(s1 x+c1, s2 y+c2)` or swapped (`s1,s2∈{±1}`, `c1,c2∈Z7`); checked
   closure of all `392²=153,664` compositions. Selected the 8 maps stabilizing
   `Q0={(0,0),(0,1),(1,0),(1,1)}` setwise; identified `r,s`; verified
   `r^4=s^2=1`, `srs=r^{-1}`.
2. **D4 irreps.** Explicit 2×2 `E` matrices `R=[[0,-1],[1,0]]`,
   `S=diag(1,-1)`; character orthogonality over all 8 elements verified;
   `Σ dρ²=8`. Vertex permutation character fixed-point counts give
   multiplicities `(10,3,6,6,12)` by character inner products; explicit
   projectors `Pρ=(dρ/8)Σ_g χρ(g)U_g` have traces/ranks
   `(10,3,6,6,24)` and are idempotent to `<1e-12`.
3. **D4 bases.** 1D bases are `Pρ` eigenvectors; `E` basis built from the
   weight-`00` projector and `V1=U_r V0`; orthonormality and all-8-element
   intertwining errors `<1e-10`.
4. **S_{m-1} and W.** `C^{10}` trivial/std projectors ranks 1/9;
   deterministic orthonormal std basis. Explicit 540×540 projectors on
   `W`: `P_S,t±` ranks 99 and 441
   (`1(unit)+49(msg0)+49(sum others)`, `(m-2)·49`); generators
   `τ=(1 2)`, `r`, `s` on `W` are orthogonal and satisfy all relations and
   `[τ,r]=[τ,s]=0`.
5. **H0 isotypic projectors.** `P_block = P_S,sector · P_D4,ρ` built
   explicitly for all 10 blocks; idempotency `<1e-10`; numerical ranks on `W`
   match `copies·b` and on doubled `W` match `2·copies·b` (table above).
   Sums 540 and 1080. This proves no missing irrep/copy.
6. **Doubled-space HH/HA/AA action.** The doubled representation is
   `ρ_W ⊕ ρ_W`; for each block the multiplicity space is `C^b ⊗ C^2`
   (`C^2` = H-word vs V_Q-word sector), hence a `2b×2b` complex Hermitian
   reduced block with `b×b` HH/HA/AA subblocks and anti-Hermitian conjugate
   `HA†`; realification `[[Re,-Im],[Im,Re]]` gives `4b×4b` real symmetric
   and `(4b)(4b+1)/2` svec rows. `E` blocks use the `V0` (`ρ_E[0,0]`) sector
   basis; the `V1` counterpart is forced identical by Schur, so the reduced
   block is `2b×2b` and is repeated `dim(E)=2` times in the full space.

---

## 3. Comparison against Pod1 exports

Inputs hashed at audit time (all present):
- Round-1 `runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks_meta.json`
  sha256 `af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1`.
- Round-2 `runs/round2/pod1_quantum_upper_vq/model/VQ_blocks_meta.json`
  sha256 **identical** `af48cbb8…6fa1` (`round1_meta == round2_meta` JSON-equal).
- Round-1 `vq_blocks.npz` sha256
  `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` and
  Round-2 `VQ_blocks_rowmajor.npz` sha256 **identical** (`b05bd57f…d315`);
  both equal the hash listed in `VQ_MODEL_INTERFACE.md`/`VQ_MODEL_SHA256.json`.
- Current `VQ_MODEL_SHA256.json` sha256 `ab7f1a54…e7b8a`;
  `VQ_MODEL_INTERFACE.md` was refreshed during the audit
  (current sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`);
  per lead update the authoritative hashes are the current
  `VQ_MODEL_SHA256.json`, whose 18 listed model files **all exist and match
  actual on-disk bytes** (`all match: true`).

Exact meta comparison (`outputs/vq_orbit_audit.json`):
- all 10 names in order `A1_triv,A1_std,A2_triv,A2_std,B1_triv,B1_std,B2_triv,B2_std,E_triv,E_std` match;
- all 10 `b` values match `[21,10,6,3,12,6,12,6,24,12]`;
- all 10 `nreal` values match `[84,40,24,12,48,24,48,24,96,48]`;
- all 10 `rows` values match `[3570,820,300,78,1176,300,1176,300,4656,1176]`;
- `meta.n = 4957`, `meta.total_rows = 13552 = Σ rows`;
- `npz` keys `R0..R9`, dtype `float32`, shapes `(rows,4957)` all match meta.

`VQ_psd_dims.npy` / `VQ_psd_labels.json` cross-check:
- first 10 (prior `old:*`) dims equal `2b = [42,20,12,6,24,12,24,12,48,24]`;
- M2 dims `[50,49]`; next 10 `clique_K:*` and last 10 `VQ:*` dims equal
  `4b = [84,40,24,12,48,24,48,24,96,48]`;
- labels last 10 are exactly `VQ:`+our block names; `psd_labels["dims"]` equals
  the npy; row accounting `old10 3444 + M2 2500 + clique_K 13552 = old_k
  19496`; `+ VQ 13552 = 33048 = psd_rows_total`, matching
  `VQ_MODEL_SHA256.json`. Exported matrix shapes:
  `VQ_full_Apsd_rowmajor (33048,4957)` nnz 3,463,538;
  `VQ_red4208_Apsd_rowmajor (33048,4208)` nnz 6,811,320 — both as listed.

### Secondary check: exported blocks at the Round-1 SCS point

Using `scs_probe_x.npz` (4378 reduced coords) and `reduction_map.npz`
(`T: (4957,4378)`), `x_full = T x_red` has length 4957 and `p=τ(A_i^u)=
0.020405447160986193`. Reconstructing each realified block from
`VQ_blocks_rowmajor.npz` via row-major `√2` svec and diagonalising:

- union min eigenvalue = **−0.042622297525739636**, exactly the interface's
  reported value and full-space `K_V` min eig (abs diff `0.0` at float64);
- per-block min eig: `A1_triv −0.042622297525739636` (6 neg < −1e-6),
  `A1_std +0.007414197250899124`, `A2_triv −0.009240043531082015` (4),
  `A2_std +0.0028069845290186225`, `B1_triv −0.0008944199722810047` (2),
  `B1_std +0.006530236992704828`, `B2_triv −0.000978097511457284` (4),
  `B2_std +0.001895366750040722`, `E_triv −0.001195347286184536` (6),
  `E_std +0.0041638962821141014`.
- This confirms the exported row layout (block order, row-major realified
  svec, `√2` off-diagonal scaling) is consistent with the interface; it is a
  numerical diagnostic only, not a certificate. Negative eigenvalues at an
  infeasible SCS pseudo-moment are expected (the interface reports the same
  diagnostic).

---

## 4. Files and reproduction

- `scripts/audit_vq_representation.py` — full independent audit (numpy only;
  group/D4/projectors/ranks/block table/meta+npz+hash comparisons/SCS union
  eigenvalue check). ~5.7 s.
- `outputs/vq_orbit_audit.json` — complete machine-readable audit result.
- `outputs/logs/audit_stdout.log`, `outputs/logs/audit_vq_representation.log`
  — captured run logs.
- `outputs/MANIFEST.json` — sha256/size of all files in this agent directory.
- `README.md`, `submission.json`.

Reproduce from this directory:
```bash
CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/audit_vq_representation.py
```

## 5. Honesty / limitations

- This audit validates H0/D4 orbit decomposition, multiplicities, copy counts,
  reduced block dimensions, realification/svec row counts, metadata/npz/hash
  consistency, and one SCS union-min-eig consistency check. It does **not**
  independently re-derive all coefficient entries of the HH/HA/AA blocks
  (that is a separate model-provenance task), does not certify PSD/Farkas
  infeasibility, and makes no claim about `alpha*(C7⊠2)` beyond the
  representation audit.
- `best_residual` is not applicable to this orbit audit (`null`); the numeric
  key metrics are `D4 multiplicities (10,3,6,6,12)`, `full doubled dim 1080`,
  `real svec rows 13,552`, `mismatches 0`, and SCS union min eig
  `−0.042622297525739636`.
- No writes outside this agent directory; read-only prior/campaign inputs.
