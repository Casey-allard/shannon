# qd-p2-w01 — Canonical reconstruction and independent audit of the corrected site-dependent GNS `Gc`

Agent `qd-p2-w01`, Pod 2 (`pod2_quantum_lower`), Round 1.
**Status: numerical near-candidates only — NOT codes, NOT certificates, no residual < 1e-12.**
`alpha*(C7⊠²) ∈ {10,11}` is unchanged; the bracket is not moved.

All writes are confined to this directory. Read-only inputs: the prior
lower/quantum campaign (round-2 W06/W07/W09/lead and round-1 upper-W08) and
`2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py`.

## 1. Exact formula convention (authoritative, verified numerically)

From the degree-3 SCS pseudo-moment `baseline_m11_x_p0.0005.json`
(sha256 `ec2880b2d45f9ed5cb7d542d15b51444fa280b7531c2f0b25b31c08ce8730068`,
p = 0.000500000000000013):

```
par  = old_npa2_sdp.build_parameterization(11)
M2   = old_npa2_sdp.build_full_M2(11, par, X)          # 540 x 540 moment matrix
L0   = old_npa2_sdp.build_full_L(11, par, X, 0, 0)     # 540 x 540 localizing matrix at a0=(0,0)
evM, evecs = np.linalg.eigh(M2)                        # W07 ordering convention
order  = np.argsort(evM)[::-1]
Efull  = evecs[:, order]
pos    = np.sort(np.clip(evM, 0.0, None))[::-1]
lam    = pos[:r]                                       # top-r eigenvalues
E      = Efull[:, :r]                                  # top-r eigenvectors (540 x r)
D      = np.diag(lam)
Gc(i,u) = D^{-1/2} ( E[newidx(i,u)]^T L0 E[newidx(i,u)] ) D^{-1/2}
```

where `newidx(i,u)` is the 540-permutation built exactly as in prior
`PRIOR/agents/lq-p4l-w07/scripts/gns_r16.py::build_newidx` (message swap
`0<->i`, vertex shift by `(ux,uy)`, `newidx[0]=0`). `E` is numerically real, so
`.T` and `.conj().T` agree to `0.0` at `(0,0)` (recorded in the report).

Normalization:

```
Hs = sum_u Gc(i,u);   H0 = (H_0 + H_0^*)/2;   TrH0 = Tr(H0)
rho = H0/TrH0;        beta_i^u = Gc(i,u)/TrH0
```

**Shorthand caveat.** The brief's shorthand
`invsqrt(E^T L0 E) E^T L0 E invsqrt(E^T L0 E)` read literally would give the
identity; the lead clarified and the prior W07 code is authoritative:
the conjugation is by `D = diag(lam_top_r)` (the top-r eigenvalues of the
*moment* matrix `M2 = E^T...`, i.e. `D = E M2 E^*` restricted), not by
`E^T L0 E`. This is the convention reproduced and audited here.

**Collapsed W08 `Gu` artifact (contrast only).**
`Gu(i,u) = D^{-1/2} E[newidx]^T (L0 E)[newidx] D^{-1/2} = D^{-1/2} E^T L0 E D^{-1/2}`
is independent of `(i,u)` (measured variation 1.8e-18 to 2.4e-18). It is a
constant localizing operator, not a site-dependent GNS tuple. It is computed in
this audit only to cross-check prior W06/W09 numbers.

## 2. Canonical `Gc` extraction results (d=4,5,6)

Inputs: `M2` dim 540, `p=5.00000000000013e-4`, `M2_min_eig=-1.661932324998431e-12`,
`M2_max_eig=1.000134752734568`, `L0_min_eig=-1.920352989609279e-09`,
`L0_max_eig=0.0005005078503937526` (the SCS pseudo-moment is not exactly
PSD; its smallest eigenvalues are at the ~1e-9..1e-12 SCS tolerance level).

| d | r | Tr H0 (raw) | cross_product_fro_max | sum_residual | min_eig_rho | min_eig_beta | min_eig all G (raw) | Hermiticity (raw) | residual_metric | PSD? |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 16 | 0.45988176998174396 | **3.263580081073688e-5** | 5.551e-17 | +0.018807804604573583 | +2.580855819235434e-6 | +1.1868885422180154e-6 | 6.288e-18 | 3.263580081073688e-5 | yes (PSD near-ensemble) |
| 5 | 25 | 0.7223304888053368 | **1.6761291522817453e-5** | 4.163e-17 | +0.0119742508520266 | **-2.7632446610551374e-6** | -1.9959758667087272e-6 | 6.288e-18 | 1.6761291522817453e-5 | **no** (not PSD) |
| 6 | 36 | 1.0405154823850713 | **1.1743091597754527e-5** | **5.127040007824046e-10** | +0.008312578349335083 | **-1.9253103385154103e-6** | -2.0033152156215326e-6 | 6.288e-18 | 1.1743091597754527e-5 | **no** (not PSD; sum residual non-machine) |

All normalized arrays are exactly Hermitian after symmetrization
(`hermiticity_rho = hermiticity_beta_max = 0.0`). Site variation of the raw
`Gc` (max abs deviation from `Gc(0,0)`) is 1.080e-3 (d=4), 1.318e-3 (d=5),
2.046e-3 (d=6), confirming genuine site dependence (vs ~2e-18 for `Gu`).
Message-sum equality `max_i |H_i - H0|` is 2.78e-17 (d=4, d=5) and
5.33e-10 (d=6); the d=6 non-machine sum residual is a consequence of cutting
inside a 40-fold degenerate eigenspace (see §3).

**d=4 confirmation against prior reports.** All 9 W07 `G_direct` fields and
all 7 prior-lead normalized fields match to machine precision:
`TrH0=0.45988176998174396`, `min_eig_all_G=1.1868885422180154e-6`,
`H0_min_eig=0.008649366471022088`, `H0_max_eig=0.03277920882205039`,
`max_i_diff_Hi_H0=2.7755575615628914e-17`,
`hermiticity_err=6.288372600415926e-18`,
`cross=3.263580081073688e-5`, `sum=2.3245e-16` (unsym W07 convention) /
`5.551115123125783e-17` (sym canonical), `min_eig_rho=0.018807804604573583`,
`min_eig_beta=2.580855819235434e-6`. The full comparison table is in
`outputs/gns_gc_reconstruction.json` → `reference_comparison`.

**Prior `Gu` cross-check and the d=6 ordering discrepancy.** Our `Gu` matches
W06/W09 at d=4 and d=5 to all digits (d=4 cross 2.2907783079561626e-5,
d=5 cross 1.6732070017302508e-5). At d=6 our `eigh`-ordering `Gu` gives
`TrH0u=1.0124908766808534`, cross `8.602966521846468e-6`, whereas W06/W09
reported `TrH0u=1.012361759606023`, cross `8.60441628997504e-6`. This is **not**
a bug in either computation: W06's script ordered eigenvectors using
`np.linalg.eigvalsh(M2)` while taking eigenvectors from `np.linalg.eigh(M2)`.
The two routines differ by ~8.3e-20 in the 40-fold degenerate cluster, which
reorders the 10-column subset selected at r=36. `scripts/order_gauge_audit.py`
reproduces W06's d=6 value exactly (`TrH0u=1.01236175960602`) when using the
`eigvalsh` ordering, and shows the two orderings select the same subspaces at
r=16,25 but different subspaces at r=36 (top-36 column set symmetric difference
4, projector Frobenius difference 2.0). See `outputs/order_gauge_audit.json`.

## 2b. High-dimensional extension d=7..11 (r=49,64,81,100,121)

The same corrected `Gc` extraction was extended to the original local
dimensions d=7..11 (script `scripts/gns_gc_highdim.py`; full table in
`outputs/gns_gc_highdim_summary.json`). No PSD projection was applied.

| d | r | Tr H0 raw | cross/residual metric | sum residual | min eig rho | min eig beta | min eig all G raw | site var (norm) | uniform_dev max fro (rel) | arrays saved? |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 7 | 49 | 1.4244292448665246 | **7.136095392294708e-6** | 4.261276990991103e-10 | +0.006072162939783351 | **-6.0534183739580535e-6** | -8.622666163278128e-6 | 1.672330e-3 | 3.6860269e-3 (1.2509) | canonical rho/betas saved |
| 8 | 64 | 1.867406662884855 | **4.257095636719488e-6** | 3.2504370028885177e-10 | +0.004631753031051178 | **-4.6265282172585245e-6** | -8.639609618933335e-6 | 1.275628e-3 | 2.8480206e-3 (1.1074) | canonical rho/betas saved |
| 9 | 81 | 2.3719254756943435 | **3.710923440179148e-6** | 8.573651510968006e-10 | +0.0036465591181738654 | **-5.331837889320513e-6** | -1.2646722121951625e-5 | 1.763066e-3 | 3.1792371e-3 (1.3931) | summary only |
| 10 | 100 | 2.9361686730976313 | **2.5040940545729912e-6** | 6.926053897071682e-10 | +0.0029458002703560936 | **-4.312669377589291e-6** | -1.2662724723904754e-5 | 1.424257e-3 | 2.5976949e-3 (1.2663) | summary only |
| 11 | 121 | 3.5610540773943375 | **1.9344070438198685e-6** | 1.4816692595065462e-9 | +0.0024288781588374334 | **-4.051726691435571e-6** | -1.4428417855024194e-5 | 1.179969e-3 | 2.8041244e-3 (1.5049) | summary only |

`uniform_dev max fro` is `max_{i,u} ||beta_i^u - rho/49||_F` (max-abs values
are in the JSON: 1.2579e-3, 9.5948e-4, 1.0159e-3, 8.2067e-4, 6.8088e-4 for
d=7..11). **Trend:** the raw corrected `Gc` cross/residual floor decreases
monotonically with the original local dimension d:
`3.2636e-5 (d4) -> 1.6761e-5 (d5) -> 1.1743e-5 (d6) -> 7.1361e-6 (d7) ->
4.2571e-6 (d8) -> 3.7109e-6 (d9) -> 2.5041e-6 (d10) -> 1.9344e-6 (d11)`.
However, all r>=49 extractions are **non-PSD** (tiny negative min eigenvalues
~-4e-6..-6e-6), their message-sum residual degrades to ~4e-10..1.5e-9 (gauge
cut effects), and the floor is still ~2e-6 — six orders above 1e-12. None is a
code or candidate witness. Canonical rho/betas for r=49 and r=64 are saved in
`outputs/highdim/`; r=81,100,121 are summaries only (script reruns them).

## 3. Degeneracy / gauge audit (important caveat for reusing the seed)

The moment matrix `M2` of the symmetry-reduced SCS pseudo-moment has large
*exactly degenerate* (to ~1e-20) eigenvalue clusters, e.g. sizes
`1, 4, 8, 1, 8, 4, 40, 40, ...`. **Every target rank cuts a cluster:**

| d | r | cut cluster (1-based eigenvalue indices) | cluster size | columns taken |
|---:|---:|---|---:|---:|
| 4 | 16 | 15..22 | 8 | 2 |
| 5 | 25 | 23..26 | 4 | 3 |
| 6 | 36 | 27..66 | 40 | 10 |

Hence the top-r spectral truncation `E` is only defined up to the choice of a
k-plane inside the cut eigenspace. Sampling random gauges
(`scripts/gauge_audit.py`, seeds recorded in `outputs/gauge_audit.json`) gives:

| d | canonical cross | random-gauge cross range | min_eig_rho range | min_eig_beta range |
|---:|---:|---|---|---|
| 4 | 3.263580e-5 | **[3.122293e-5, 3.369285e-5]** | 0.0188078046 (invariant) | [2.611e-6, 2.883e-6] |
| 5 | 1.676129e-5 | **[1.673253e-5, 1.676129e-5]** | 0.0119742509 (invariant) | -2.763e-6 (constant) |
| 6 | 1.174309e-5 | **[1.126020e-5, 1.186495e-5]** | 0.0083125783 (invariant) | [-1.920e-6, -1.919e-6] |

So the exact value `3.263580081073688e-5` is **convention-dependent** (it is
the exact W07/LAPACK `eigh` gauge), not an intrinsic invariant of the
pseudo-moment; the d=4 spread is about ±3.8%. The stored canonical arrays are
therefore explicitly labelled "canonical under the prior W07 `eigh`-ordering
convention".

**Cluster-complete (gauge-invariant) controls** (union of whole eigenspaces;
metrics invariant under basis rotations inside clusters, verified by a random
rotation control in `outputs/gauge_audit.json`; classification and arrays in
`outputs/cluster_controls.json` / `outputs/cluster_complete/`):

| r | cross_product_fro_max | min_eig_rho | min_eig_beta | sum_residual | PSD? |
|---:|---:|---:|---:|---:|---|
| 14 | 2.868297e-5 | +0.02188 | +4.161e-6 | 7.63e-17 | yes |
| 22 | **1.935312e-5** | +0.01323 | +1.678e-6 | 3.82e-17 | yes |
| 26 | 1.575356e-5 | +0.01161 | -2.678e-6 | 4.16e-17 | no |
| 66 | 3.795971e-6 | +0.004490 | -4.486e-6 | 3.15e-10 | no |

These are optional cluster-complete seeds; r=14 and r=22 are PSD
near-ensembles and are gauge-invariant. Detailed classification of the two PSD
controls:

| r | cross | sum | min eig rho | min eig beta | rho eig min/max (spread, cond) | uniform_dev max fro / max abs / op2 | rel fro vs rho/49 | genuinely non-uniform? |
|---:|---:|---:|---:|---:|---|---:|---:|---|
| 14 | 2.868297030230553e-5 | 7.63e-17 | +0.02188241764996325 | +4.161091284303376e-6 | 0.0218824 / 0.0829296 (0.0610472, 3.78978) | 4.7930498e-3 / 1.786973e-3 / 3.456041e-3 | 0.85458 | **yes** |
| 22 | 1.935311957905564e-5 | 3.82e-17 | +0.013230786277687465 | +1.67848448123617e-6 | 0.0132308 / 0.0501418 (0.0369110, 3.78978) | 4.7489969e-3 / 1.252235e-3 / 3.098088e-3 | 1.07164 | **yes** |

`uniform_dev` is measured against the uniform state `rho/49`; both controls are
genuinely non-uniform (`max ||beta-rho/49||_F` is 0.85x and 1.07x the norm of
`rho/49`, far above machine noise). Both are still nonstationary under
projected gradient (fixed-rho ratios 0.66127 and 0.75805; free-rho 0.73569 and
0.79205). Starting from the r=22 PSD control, two free-rho PGD steps improve
the residual to `5.417950712371664e-6` then **`4.789603090876386e-6`**
(min eig beta -1.08e-18 = machine zero, min eig rho 0.0407977, sum 3.47e-17);
the best r=22 PGD arrays are saved at `outputs/pgd_smoke/gns_cc_r22_pgd2.{npz,manifest.json}`.

## 4. Stationarity under projected gradient + one/two PGD steps

Objective `F0 = Σ_{i<j} Σ_{(u,v):M=1} ||β_i^u β_j^v||_F^2`, analytic Hermitian
gradient `G_i^u = β_i^u Q_i^u + Q_i^u β_i^u`, `Q_i^u = Σ_{j≠i} Σ_v M_uv (β_j^v)^2`
(finite-difference relative error 7.76e-8). `scripts/pgd_stationarity.py`.

- **Fixed-rho projected-gradient ratio** (W09 convention, subtracting the
  per-message mean over sites, then PSD-kernel clipping):
  d=4 **0.691726714604692** (reproduces W09's 0.69173 exactly),
  d=5 0.7458296203, d=6 0.7666552686 — all nonstationary.
- **Free-rho full KKT tangent ratio** (also subtracting the shared `ρ` normal
  direction): d=4 0.75084, d=5 0.79543, d=6 0.80937 — all nonstationary.
- **Control `Gu` d=4**: fixed-rho ratio 7.41e-16 (consistent with W09's ~5.6e-16
  under their gradient scaling) but **free-rho ratio 0.91237** — nonstationary
  once `ρ` is allowed to move, as W06 noted.
- Two free-rho PGD steps with line search + alternating projection (`proj_free`)
  improve the residuals substantially (still ~1e-6, six orders above 1e-12):
  - d=4: 3.26358e-5 → 1.0044624101858823e-5 (1 step) → **8.849026727926363e-6** (2 steps), min_eig_beta -2.5e-18 (machine zero), min_eig_rho 0.05141.
  - d=5: 1.676129e-5 → 5.625287565161715e-6 → **4.903493390557248e-6**, min_eig_beta -7.3e-19 (machine zero), min_eig_rho 0.03050.
  - d=6: 1.174309e-5 (sum 5.13e-10) → 3.1406507503862272e-6 → **2.736186835648573e-6** (sum 2.78e-17), min_eig_beta **+1.0069267984091105e-5**, min_eig_rho 0.0122865.

The 2-step PGD outputs are saved as labelled non-certificate seeds under
`outputs/pgd_smoke/`. They are the best residuals produced by this seat
(`best_residual = 2.736186835648573e-6`, d=6 r=36, PSD, Hermitian, trace-1,
sum residual 2.78e-17) but remain **far** from the 1e-12 witness threshold and
are not codes/certificates.

## 5. Independent audit of saved artifacts

`scripts/audit_saved.py` reloads all canonical `(rho, betas)` and raw `Gc` files
from disk, checks array/file sha256 against the manifests and report, recomputes
all residuals with a fresh standalone implementation (no c7sq residual helper),
and compares with `common/c7sq.verify_ensemble` (max abs difference 0.0 for all
d) and with the stored report. Raw consistency checks
(`rho = H0/TrH0`, `betas = Gc/TrH0`) hold to machine precision.

The pinned campaign verifier `checks/verify_lower_and_quantum.py` was run on
explicitly-labelled `povm_control` manifests in `outputs/controls/`
(`claim_type="povm_control"`, NOT codes). All three returned
`status="rejected"`, `accepted=false` as expected: the orthogonality residual is
> 1e-12, and d=6 also fails the 1e-9 completeness tolerance due to its 5.13e-10
sum residual. See `outputs/audit_saved.json` and `outputs/logs/audit_saved.log`.

## 6. Deliverables / files

Scripts (`scripts/`, all runnable with the mandated env):
- `gns_gc_reconstruct.py` — canonical Gc/Gu extraction d=4,5,6, arrays/manifests, prior comparisons.
- `gauge_audit.py` — eigenvalue-cluster / random-gauge audit + cluster-complete controls.
- `order_gauge_audit.py` — `eigvalsh` vs `eigh` ordering gauge (explains W06 d=6 Gu).
- `pgd_stationarity.py` — projected-gradient stationarity diagnostics + 2-step free-rho PGD.
- `audit_saved.py` — standalone re-audit of saved arrays + pinned-verifier controls.

Outputs (`outputs/`):
- `canonical/gns_gc_d{4,5,6}_r{16,25,36}.npz` — canonical `rho`, `betas` (arrays as per `c7sq.save_candidate`).
- `canonical/gns_gc_d{4,5,6}_r{16,25,36}.manifest.json` — array shape/dtype/sha256 manifests.
- `raw/Gc_d{4,5,6}_r{16,25,36}_raw.npz` — raw unnormalized `Gc` (sym & unsym), `H0`, `Hs`, `lam`, `E`, `TrH0`, `Gu_const`.
- `pgd_smoke/gns_gc_d{4,5,6}_pgd2.{npz,manifest.json}` — 2-step PGD seeds.
- `pgd_smoke/gns_cc_r22_pgd2.{npz,manifest.json}` — best 2-step PGD seed from cluster-complete r=22.
- `cluster_complete/gns_cc_r{14,22}.{npz,manifest.json}` — cluster-complete PSD control arrays.
- `highdim/gns_gc_d{7,8}_r{49,64}.{npz,manifest.json}` — canonical rho/betas for r=49,64 (d=7,8).
- `gns_gc_reconstruction.json`, `audit_saved.json`, `gauge_audit.json`, `order_gauge_audit.json`, `pgd_stationarity.json`.
- `gns_gc_highdim_summary.json`, `cluster_controls.json` — d=7..11 extraction table and r=14/22 classification.
- `controls/povm_control_d{4,5,6}_r{16,25,36}.json` + `controls/verifier_report_d{4,5,6}_r{16,25,36}.json` (negative controls).
- `logs/*.log`, `MANIFEST.json` (sha256 of all delivered files).

## 7. Reproduction

```bash
cd runs/round1/pod2_quantum_lower/agents/qd-p2-w01
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gns_gc_reconstruct.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gauge_audit.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/order_gauge_audit.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pgd_stationarity.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_saved.py
```

Runtime observed: reconstruction 30.4 s; gauge audit 99.1 s; order audit ~30 s;
PGD stationarity 255.3 s; saved-array audit ~15 s, CPU only.

## 8. Honest status / falsifier

- **No m=11 code or certificate.** Every residual here is ≥ ~1e-6 (best PGD
  smoke / high-d raw Gc) or ≥ ~1.17e-5 (raw canonical Gc d=6); the smallest
  value anywhere is `1.9344070438198685e-6` (raw Gc, d=11 r=121, non-PSD),
  and the smallest PSD value is `2.736186835648573e-6` (d=6 two-step PGD).
  All are at least six orders of magnitude above the 1e-12 numerical witness
  threshold, and no exact
  cyclotomic `Q(zeta7)` lift was attempted or exists for these near-candidates.
- Only the d=4 canonical `Gc` is PSD; d=5 and d=6 canonical `Gc` have tiny
  negative min eigenvalues (~-2.76e-6, -1.93e-6 from SCS pseudo-moment
  inaccuracy) and are explicitly **not** PSD. The d=6 sum residual 5.13e-10 is
  not machine zero and is traced to cutting the 40-fold degenerate cluster.
- `Gu` is a constant-block artifact, not a site-dependent GNS tuple; do not use
  its residual as a GNS tuple residual.
- The "canonical" Gc number is gauge-convention-dependent (see §3); the stored
  arrays match the prior W07/lead convention exactly.
- The d=7..11 extension improves the raw cross residual floor down to 1.93e-6
  but every r>=49 raw extraction is non-PSD (~-4e-6..-6e-6 min eig beta) with
  sum residual ~4e-10..1.5e-9; it is not a feasible near-ensemble.
- **Falsifier:** an explicit m=11 ensemble with all independent residuals
  < 1e-12 and/or a verified exact algebraic certificate establishing
  `alpha*(C7⊠²) ≥ 11`; or a recomputation of the saved hashes/residuals that
  disagrees with the numbers above. None exists here.
- No protected paths, prior campaign files, common files, or other pods' outputs
  were modified. CPU only; no installs; no subagents spawned.
