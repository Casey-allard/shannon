# R2-W09 — Structural / KKT / rank diagnostics of m=11 near-candidates (Round 2)

Agent `lq-p4l-w09`, Lower half Pod 4, task R2-6 / `task-33`.
All writes here only; Round-1 inputs read-only. CPU only; exact environment
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Bottom line: no m=11 code; no candidate reaches residual < 1e-12; no
`povm_code` manifest was created.** Every top near-candidate is far from the
exact rank-feasible manifold: at its numerical rank pattern the per-vertex rank
budget `Σ_i rank β_i^u ≤ r` is massively violated. The GNS r=16 candidate in
the upper-W08 (`Gu`) convention is a *stationary point* of the projected
feasibility gradient (ratio ~5.6e-16); the corrected-conjugation (`Gc`)
candidate is non-stationary (ratio ~0.69) with residual 3.26358e-5. One-step
PGD smoke tests change residuals only in the 6th–8th significant digit.

## 1. Candidates and independent verification

`scripts/reconstruct_gns.py` regenerated the upper-W08 GNS multiplication
operators from `baseline_m11_x_p0.0005.json` and `npa2_sdp.build_full_*`,
normalised `ρ = H0/Tr H0`, `β = G/Tr H0`, and ran `common.verify_ensemble`.
`scripts/diagnostics.py` loaded all candidates and ran the same verifier.

| candidate | r | residual metric (=max ‖β_i^u β_j^v‖_F) | sum residual | min eig β | source |
|---|---:|---:|---:|---:|---|
| W05 r5 cplx | 5 | 4.86170e-05 | 6.7e-16 | 8.87e-20 | round1 W05 `povm_5_cplx_best.npz` |
| W02 r3 uniform | 3 | 7.13995e-04 | 1.7e-16 | 6.29e-04 | round1 W02 PGD uniform |
| W02 r3 free | 3 | 7.75233e-04 | 3.9e-16 | ~ -4e-18 | round1 W02 PGD free |
| W07 r9 s=2 | 9 | 4.94842e-04 | 3.1e-16 | ~ -6e-18 | round1 W07 `best_psd_r9_s2.npz`; β=L Y Y* L* |
| W07 r10 s=2 | 10 | 3.49244e-04 | 2.9e-16 | ~ -1e-17 | round1 W07 |
| W07 r11 s=2 | 11 | 4.05105e-04 | 2.2e-16 | ~ -6e-18 | round1 W07 |
| W07 r12 s=2 | 12 | 2.86159e-04 | 1.9e-16 | ~ -5e-18 | round1 W07 |
| GNS d=4 r16 (`Gu`) | 16 | **2.29078e-05** | 1.7e-16 | +3.530e-06 | our cached `outputs/candidates/GNS_d4_r16_trace1.npz` |
| GNS d=5 r25 | 25 | 1.67321e-05 | 1.1e-16 | -2.763e-06 | not PSD (tiny negative eig) |
| GNS d=6 r36 | 36 | 8.60442e-06 | 8.3e-17 | -1.975e-06 | not PSD (tiny negative eig) |

GNS note: our r16 `Gu` array (upper-W08 formula) has normalised residual
2.2907783e-05, betas sha256
`53a2790e85944dca5bfa8e228072c149c59cab90a9813893b1912cff0068c5a9`.
The lead's corrected-conjugation array
`../lq-pod4-lower/outputs/gns_r16_correct/gns_r16_correct_candidate.npz` was
re-verified here: residual **3.2635801e-05**, and it is non-stationary
(projected gradient ratio 0.69173). Full details:
`outputs/gns_correct_diagnostics.json`.

## 2. Rank / active-set / KKT diagnostics (`outputs/diagnostics.json`)

Definitions: `d_i^u = numerical rank β_i^u` at relative tolerance 1e-9 of the
block's max eigenvalue; `rank_sum(u) = Σ_i d_i^u`. Exact feasibility requires
`Σ_i rank β_i^u ≤ r` at every vertex (orthogonal ranges in C^r), and
`Σ_u rank β_i^u ≥ r` per message. No candidate has any vertex with rank sum
equal to r: all vertices are **overfull** whenever the tiny noise eigenvalues
are counted.

| candidate | rank hist (rel 1e-9) | rank sum per vertex | tight vertices | slack vertices | min eig β | PSD-boundary blocks clipped in tangent projection |
|---|---|---|---:|---:|---:|---:|
| W05 r5 | 4:186, 5:353 | 46–55 (vs r=5) | 0 | 0 | 8.9e-20 | 186 |
| W02 r3 uniform | 3:539 | 33 (vs r=3) | 0 | 0 | 6.3e-4 | 0 |
| W02 r3 free | 2:78, 3:461 | 29–33 (vs r=3) | 0 | 0 | ~ -4e-18 | 78 |
| W07 r9..12 s2 | 2:539 each | **22** (vs r=9,10,11,12) | 0 | 0 | ~0 (zero eigs exact to 1e-18) | 539 each |
| GNS d4 r16 (`Gu`) | 16:539 (full rank) | **176** (vs r=16) | 0 | 0 | +3.53e-6 | 0 |

Interpretation:
- For W05/W02 the residual is small because most of the tiny eigenvalues
  (down to 1e-13–1e-20) carry negligible spectral weight; the large observed
  numerical ranks (4–5 per block at r=5) are optimizer-noise directions that
  an exact solution must set to **zero**. These are active/boundary PSD
  directions, not exploitable freedom.
- **W07 s=2 candidates are structurally overfull:** every one of the 539
  effects has rank exactly 2, giving rank sum 22 at *every* vertex, larger
  than r=9..12. Any lift/add-rank or split-effect move increases this rank
  budget and is therefore blocked; these candidates must instead lose rank or
  rotate/merge their 2D ranges. This holds for all four r=9..12.
- GNS d=4 r16 is full rank (all eigenvalues strictly positive, min 3.53e-6);
  there are no zero-eigenvalue boundary blocks. Its rank sum 176 ≫ 16 means
  the PSD matrix is far from a range-orthogonal decomposition despite small
  products (tiny eigenvalues in near-kernel directions).

### KKT / projected-gradient structure

Objective `F_β = 2 Σ_{i<j} Σ_{(u,v) confusable} ||β_i^u β_j^v||_F²`;
gradient `G_i^u = 2 Σ_{j≠i} Σ_{v~u} ((β_j^v)² β_i^u + β_i^u (β_j^v)²)`.
We project `G` onto (i) the tangent of `Σ_u β_i^u = ρ` (per-message mean
subtraction) and (ii) the PSD tangent cone at every block (clip negative
kernel-kernel block of `G` when `β_i^u` is singular). The sum constraint is
active to ~1e-16 for all candidates.

| candidate | F_β | ‖G‖ | ‖G_proj‖ | ratio ‖G_proj‖/‖G‖ | predicted descent ratio |
|---|---:|---:|---:|---:|---:|
| W05 r5 | 1.0101e-04 | 1.819e-03 | 1.781e-04 | 0.0979 | -0.0106 |
| W02 r3 uniform | 5.3776e-04 | 7.683e-03 | 1.387e-03 | 0.1806 | -0.0104 |
| W02 r3 free | 1.2060e-03 | 1.255e-02 | 8.574e-03 | 0.6831 | -0.1655 |
| W07 r9 | 3.0439e-04 | 3.437e-03 | 2.770e-03 | 0.8059 | -0.2199 |
| W07 r10 | 2.6387e-04 | 3.008e-03 | 2.478e-03 | 0.8238 | -0.2089 |
| W07 r11 | 2.3027e-04 | 2.647e-03 | 2.216e-03 | 0.8372 | -0.1951 |
| W07 r12 | 2.0652e-04 | 2.385e-03 | 2.024e-03 | 0.8487 | -0.1936 |
| GNS d4 r16 (`Gu`) | 2.5456e-05 | 7.558e-04 | **4.24e-19** | **5.61e-16** | +2.6e-16 |
| GNS d5 r25 | 1.3581e-05 | 4.780e-04 | 3.17e-19 | 6.63e-16 | ~0 |
| GNS d6 r36 | 3.5915e-06 | 1.738e-04 | 1.35e-19 | 7.74e-16 | ~0 |
| GNS d4 r16 (`Gc`, lead) | — | 1.793e-04 | — | **0.6917** | negative (non-stationary) |

Key conclusions:
- **GNS `Gu` r=16 is a stationary point of the projected flow:** the
  sum+PSD-tangent projected gradient is 4.2e-19 (ratio 5.6e-16). Therefore
  ordinary projected gradient descent / local active-set moves cannot reduce
  its cross residual at first order; any escape needs a symmetry-breaking
  perturbation or a genuinely different (nonlocal/rank-changing) move. The
  same is true for d=5,6 `Gu` extractions.
- The corrected-conjugation `Gc` candidate is NOT stationary (ratio 0.692):
  a descent direction exists, unlike `Gu`.
- W07 s=2 and W02 free have large feasible projected-gradient directions
  (ratios 0.68–0.85), but their tangent directions act in the huge
  near-kernel subspace; the rank budget shows they cannot become exact by
  adding ranges.

## 3. Targeted moves tested (quick smoke; `outputs/targeted_moves_quick.json`)

`scripts/targeted_moves.py` implements (a) full-beta projected-gradient
descent with PSD/sum alternating projection and line search, (b) GNS
symmetry-breaking perturbations + PGD, (c) rank-truncate + PSD-residual
redistribution for W07. **The full suite was prepared but not run to
completion before the round-2 wrap-up directive.** A one-step PGD smoke test
was executed on three candidates:

| candidate | residual before | residual after 1 PGD step | F_β change | min eig β after |
|---|---:|---:|---:|---:|
| W05 r5 | 4.8616965963e-05 | 4.8616964289e-05 | -4.0e-12 rel | 8.9e-20 → 6.47e-11 |
| W02 r3 uniform | 7.1399469633e-04 | 7.1399440185e-04 | -1.2e-10 rel | 6.29e-04 (unchanged) |
| W07 r12 s2 | 2.8615880399e-04 | 2.8615874023e-04 | -2.1e-10 rel | -5.5e-18 → 1.15e-10 |

The changes are negligible (6th–8th significant digit); PSD projection only
cleans tiny negative/zero eigenvalues. No residual approached 1e-12; nothing
was manifested as a code. `outputs/summary.json` is the concise machine
summary.

## 4. Files / reproduction

```bash
cd runs/round2/pod4_lower_round2/agents/lq-p4l-w09
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/reconstruct_gns.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/diagnostics.py
```
- `scripts/reconstruct_gns.py` (exit 0), `scripts/diagnostics.py` (exit 0),
  `scripts/targeted_moves.py` (prepared; only one-step smoke executed via its
  helper functions, see `outputs/targeted_moves_quick.log`).
- `outputs/gns_reconstruction.json`, `outputs/diagnostics.json`,
  `outputs/gns_correct_diagnostics.json`, `outputs/targeted_moves_quick.json`,
  `outputs/summary.json`; logs alongside.
- `outputs/candidates/GNS_d{4,5,6}_r{16,25,36}_trace1.npz` + manifests
  (normalized `Gu` reconstructions, status `near_candidate_not_code`).
- No `povm_code` manifest: best residual 2.29e-5 (Gu r16), 3.26e-5 (Gc r16),
  both far above 1e-12.
