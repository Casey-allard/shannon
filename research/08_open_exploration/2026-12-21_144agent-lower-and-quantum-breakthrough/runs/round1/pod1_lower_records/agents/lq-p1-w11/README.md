# lq-p1-w11 — d=7 Lovász-field / deep-void analysis of the M=3686 seed

Pod 1 (lower-bound records), 2026-12-21 144-agent campaign.

## Bottom line

- **Best verified M for d=7: 3686** (the read-only seed `seeds/d7_M3686.txt`,
  SHA-256 `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`).
  It is exactly re-verified 0-conflict by two independent methods
  (`verify_direct`, `verify_bitmask`) plus an independent box-occupancy check.
- **No M ≥ 3687 was found.** No new integer record was constructed, so no
  `witness_d7_M*.json` is claimed or saved. The certified-baseline threshold
  for d=7 is 3904 (`3904^(1/7) = 3.258913474021 > 3.2588407547461085`); this
  work does **not** beat the certified baseline (and does not beat any
  threshold above the seed).
- Exact negative/structural evidence is captured below and in the JSON files;
  the LNS probe is heuristic evidence on 500 deep voids, not an exhaustive
  non-existence proof.

## Prior-art / reconstruction note

Searching the repository for `exp143` / `exp144` found **no files or
references except the campaign `COMMON_BRIEF.md`** (which cites them as
possibly absent). Neither experiment exists in this checkout, so both the
weighted Lovász field and the unweighted occupancy were reconstructed from
their definitions and checked against the identities in the repo's
cycle-17/18/19 notes (`Phi_I(x)=1` on `I`; mean `Phi = |I|/theta_7^d`).

## Definitions and reconstruction

Grid: `Z_7^7`, `7^7 = 823543` cells. Two fields are reconstructed by direct
shifted-copy counting over all `3^7 = 2187` offsets (no FFT):

- Unweighted indicator convolution (occupancy)
  `m(x) = (1_I * 1_{{-1,0,1}^7})(x) = |I ∩ (x + {-1,0,1}^7)|`, kept as uint16.
  Insertable points are exactly `m(x)=0`.
- Weighted Lovász field
  `K_1(0)=1`, `K_1(±1)=c1=1/(2 cos(pi/7)) = 0.55495813208737121`,
  `K_1(other)=0`, and
  `Phi_I(x) = (1_I * K_1^{⊗7})(x) = Σ_{y∈I} c1^{HammingWeight_cyclic(x-y)}`.
  Equivalently, with shell counts `C_d(x)` (# points of `I` at cyclic
  Hamming weight `d` inside the `{-1,0,1}` box), `Phi_I(x)=Σ_{d=0}^7 C_d(x) c1^d`.
  This matches the campaign brief's `Phi_I = 1_I * K_1^{⊗d}` with
  `c1 = 1/(2cos(pi/7))`.

`common.py` implements the reconstruction, exact bitmask verifier, and direct
cyclic Chebyshev verifier. `analyze_seed.py` reconstructs the seed fields
(took ~3.1 s) and writes `output.json` / `output.txt`.

## Exact seed verification (two independent methods)

From `analyze_seed.py` / `output.json`:

- `verify_direct` (pairwise cyclic-coordinate test in int64): `conflicts = 0`,
  `M = 3686`.
- `verify_bitmask` (Python big-integer bitset `B=Σ 1<<flat(x)`; for each
  `x∈I` check `popcount(B & boxmask(x)) == 1`): `points_failing = 0`.
- Independent occupancy check: `m(x)=1` for all `M=3686` points of `I`;
  `max|Phi_I(x)-1|` on `I` is `0.0`; `C_0(x)=1, C_{d>0}(x)=0` on all of `I`.
- `Σ_x m(x) = 8,061,282 = 3686 * 3^7`.

## Lovász-field distribution of the seed (d=7, M=3686)

From `output.json` / `output.txt`:

- `mean(Phi) = 0.833154587475554` (exact theory `M/θ_7^7 = 0.833154587475555`).
- `Var(Phi) = 0.031389768466484`, `std = 0.177171579172518`,
  `Σ_x Phi(x)^2 = 597510.370016`.
- `min(Phi) = 0.147488982268`, `max(Phi) = 1.64921174548`.
- Quantiles: q0=`0.147488982`, q0.001=`0.347616173`, q0.01=`0.455467511`,
  q0.05=`0.524317157`, q0.1=`0.562525828`, q0.25=`0.740655785`,
  q0.5=`0.832295685`, q0.75=`0.959852361`, q0.9=`1.06306385`,
  q0.95=`1.11220816`, q0.99=`1.19533028`, q0.999=`1.29961781`,
  q1=`1.64921175`.
- Threshold counts `Phi < th`: 0.2→51, 0.3→462, 0.4→2331, 0.5→27981,
  0.6→113787, **0.7→170790** (20.74% of the grid), 0.8→327797,
  0.9→535962, 1.0→675332, 1.2→815896, 1.5→823470, 2.0→823543.
- **Insertable points (`Phi=0` / `m=0`): 0.** Thus the seed is maximal for
  single-point insertion; `min_{x∉I} m(x) = 1`.
- Occupancy: mean `9.788538061`, max `43`; histogram in `output.txt` line 14
  and `output.json["occupancy"]["hist"]`.
- Deep-void occupancy histogram (`Phi<0.7`, 170790 cells): `m=1:1261,
  2:1785, 3:5635, 4:14490, 5:16171, 6:23145, 7:15490, 8:20162, 9:7815,
  10:21639, 11:9296, 12:16109, 13:5268, 14:8479, 15:1788, 16:1566,
  17:279, 18:294, 19:17, 20:101`.
- Deepest cells: 3 cells with `Phi=0.147488982` (`m=2`, shell profile
  `C_4=1,C_5=1`), e.g. `x=[5,0,6,3,6,6,2]`; full top-40 in
  `output.json["deep_voids_phi_lt_0.7"]["deepest40"]`.
- Orbit structure: the seed's translation stabilizer is trivial (size 1;
  computed from all `y-x_0`, `y∈I`), so there are no nontrivial translation
  orbits. No larger automorphism group or orbit decomposition was computed.
  Coordinate histograms show the seed is highly nonuniform in coordinates 5–6
  (e.g. coord 5 counts `[375,726,375,387,714,375,734]`) and nearly balanced in
  coordinates 0–4.

## Variance-minimization move analysis (exact one-step)

`explore_moves.py` / `moves_output.json`:

- Non-`I` cells with `m=1`: **1261**. They are covered by 1257 distinct points
  `a∈I`; groups `S_a'` sizes: 1253 groups of size 1, **4 groups of size 2**,
  max 2 (2429 points have empty `S_a'`).
- Exhaustive 1-for-2 exchange check: remove one `a∈I`; the only cells that
  become insertable are `S_a = {a} ∪ S_a'`. No pair in any `S_a'` is
  non-conflicting (all 4 size-2 groups conflict; pairs containing `a` always
  conflict since `S_a' ⊂ box(a)`). **0 independent exchange pairs**, so no
  single-point-removal exchange can reach M=3687.
- Exact one-point relocation candidates `a→x` with `x∈S_a'`: **1261**.
  Variance delta formula (verified against full recomputation):
  `ΔΣPhi² = 2[G(x)-G(a)] + 2[W(0)-W(x-a)]`, with `G=K*Phi=W*1_I`,
  `W=K*K`, `W(0)=28.774561098715036`.
  - **1247 candidates have negative `ΔΣPhi²`** (variance-decreasing).
  - Best: `[5,1,4,3,6,6,1] → [5,0,5,3,6,6,2]` (`a_idx=2786`),
    `ΔΣPhi² = -65.38835780544737`, `ΔVar = -7.939883868291926e-05`;
    direct full recompute `F2-F0 = -65.388357805321` (agreement ~1e-10) and
    the relocated set still verifies 0-conflict.
  - Worst (positive) relocation `ΔΣPhi² = +58.397538989512086`.
- Multi-step iterative variance descent with multiple restarts was **not**
  completed before the harness restart; the saved result is the exact
  one-move gradient analysis. No relocation/insertion produced M>3686 during
  the completed work.

## Deep-void LNS probe (negative evidence)

`probe_lns.py` / `probe_lns_output.json`:

- Sampled **500** cells with `Phi<0.7`: the 120 lowest-`Phi` cells plus 380
  random deep voids (`numpy` seed `20261221`).
- For each sampled void `x`, removed all `R = N_I(x)` covering points
  (`k=m(x)`), computed the freed insertable set `A(R)` (cells with occupancy 0
  after removing `R`), and ran a 20-trial greedy MIS heuristic on `A(R)`.
- `k` ranged 1..18; `|A(R)|` (`freed`) ranged 2..100.
- **Zero positive gains**: greedy MIS size equaled `k` for all 500 samples
  (never below `k`, never `k+1`).
- Aggregate by `k` saved in `probe_lns_output.json["aggregate"]`; e.g.
  `k=1: n=7, best_gain=0, max_freed=3`; `k=2: n=20, max_freed=7`;
  `k=3: n=54, max_freed=10`; `k=14: n=22, max_freed=75`;
  `k=16: n=6, max_freed=100`.
- This is heuristic negative evidence on a sample, not a proof that no
  improvement exists.

## Scripts / outputs / files

All under this directory. Pinned invocation used for every run (from this
directory): `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
<script.py>`; no packages installed, no `__pycache__`, no compiled files.

| file | role |
|---|---|
| `common.py` | seed parser, offset/occupancy reconstruction, two independent exact verifiers |
| `analyze_seed.py` | reconstruct `Phi`/`m`/shell counts, verify seed, field/void statistics |
| `output.json` | full machine-readable seed statistics and verification receipt |
| `output.txt` | human-readable captured output of `analyze_seed.py` |
| `seed_fields.npz` | saved `C` (8×823543 uint16), `m`, `Phi` arrays for reuse |
| `explore_moves.py` | exact one-point relocation + exhaustive 1-for-2 exchange analysis |
| `moves_output.json` | captured relocation/exchange results |
| `probe_lns.py` | deep-void LNS probe (500 sampled voids) |
| `probe_lns_output.json` | captured per-void probe records and aggregates |
| `README.md` | this report |
| `submission.json` | campaign submission record |

SHA-256 at finalization:

- seed `seeds/d7_M3686.txt`: `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`
- `output.json`: `655b4a992d806b0230c6095f2a33bb0d0972e435a7c8b263b62282a5ece34aac`
- `output.txt`: `d6c8e81ddc31cf88e6439826ab72f4191c0214075e5844c515618be4f66c80dd`
- `moves_output.json`: `3dc286256aa0f0f60f1df454d7068fff2bab6b536b87ecee7300203859a58b37`
- `probe_lns_output.json`: `825af9fc904a4a49b78511a3d2dc7bf2f5dfee2e60fbd83a8ef5d52411a0c1b0`
- `seed_fields.npz`: `da7bab8e7e9a29c6a340ce63785251c154e0a6c18abb4a5b5f6a53d317620f6c`
- `analyze_seed.py`: `58210bf3463995a5ebb0ce196595fcd451dd0199772a85796b60fd51a2e98128`
- `common.py`: `5b2388d503b4ef4402e17e454c1801a0f05ede850d8f81a840c5a7a3e5b695ae`
- `explore_moves.py`: `780d745986653aadfcfbaa65ba37e25de26639d886a48c169a6ae35baba7d47d`
- `probe_lns.py`: `09ef744b01cdec226e1a9dec96234ed5f01ba38471526e76e7a75eb8af1040dc`

## Falsifier / next steps

- Smallest falsifier of the verified-seed claim: rerun `analyze_seed.py`;
  any reported conflict or bitmask failure would refute it.
- Smallest falsifier of the negative search finding: any explicit 0-conflict
  d=7 set with `M≥3687` (exact coordinates, two-method verification).
- Remaining work (not completed): iterative variance descent with maintained
  `G`/`m` fields and multiple restarts, exact MIS/backtracking LNS on freed
  sets around low-`m` deep voids, and larger neighborhood removals.

## Closed-bucket check

This is constructive lower-bound witness search / exact verification on
`Z_7^7`, not an upper-bound or spectral-certificate proposal. Closest closed
upper-bound engines are Buckets 18 (Bohr/multi-mode bias) and 35 (KM /
autocorrelation floors); no claim from those buckets is revived or dressed.
