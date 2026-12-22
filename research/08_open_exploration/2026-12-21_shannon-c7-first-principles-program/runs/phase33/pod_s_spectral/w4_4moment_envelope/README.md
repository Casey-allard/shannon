# Phase 33 / W4 — 4-moment (and 5-moment) envelope at n9 baseline

**Worker:** `c7-pod-s/c7-s-w4` (task-168, tree-6be26c8968d658d3)
**Write scope:** `runs/phase33/pod_s_spectral/w4_4moment_envelope/` only.

## 0. Bottom line

- Solved the sharp **4-moment lower envelope** at each n9 baseline level:
  `Mmin = min E[e^{−Y}]` over Y∈[0,ln3] matching moments m0..m4, via dual
  quartic polynomial `q(t)≤e^{−Lt}`, `t=Y/L`; `G4=μ+ln Mmin`.
- **`ΣG4=.027110549883`**, vs actual gap `.027113328867` (residual
  `2.778984e−6`), and root assignment G3 `.027085087272`. Hence
  `R_J+ΣG4 = .006287979784 > 0` — **4-moment envelope closes the Phase32 G2
  shortfall and certifies R2>0 at n9 baseline** with margin `.006288`.
- Residual per level: level1(index1) 0; level2 1.384e−6; level3 2.75e−10;
  level5 1.425e−6; deterministic levels0,4,6,7,8 zero. 4 moments pin the
  2-atom level1 but **not** the 3-atom levels2,3,5 (still relaxation by
  ~2.8e−6 total).
- **5-moment envelope:** `ΣG5=.027113359529`, equal to the atom-law actual gap
  `−2.4e−12` (within rounded atom inputs); 5 moments pin the 3-atom laws
  (support≤3: positions/weights determined). `R_J+ΣG5=.006290789429`, matches
  actual R2 `.006290758767` within rounded-atom input error (~3e−8).
  So 5-moment/atomic closure is exact for baseline; 4 moments already suffice
  to certify positivity but leave 2.78e−6 relaxation residual.
- Dual certificates (quartic/quintic coefficients in t=Y/L) and max grid
  violations are in JSON; max quartic dual violation on dense 100001-grid was
  `6.6e−8` (numeric, not a rational/interval certificate); quintic similarly
  `≤5e−8` at worst level (most ≤1e−13). No finite-only Θ(C7) claim.

## 1. Method

Y_i=−ln C_i, C_i atoms from assignment; L=ln3. For each level, raw moments in
t=Y/L, m_k=Σp t^k (k=0..4 or5). Primal: min Σw_j e^{−Lt_j} matching moments.
Dual: max Σ a_k m_k subject polynomial q(t)=Σ_{k≤d} a_k t^k ≤ e^{−Lt} on
[0,1]. Solved adaptively with HiGHS LP on grids containing atom nodes and
added violating points; fine dense violation checked. `G_d=μ+ln(dual_obj)`.
Deterministic levels G=0.

## 2. Numeric results (rounded atom inputs)

| i | μ=E Y | g actual | G4 | g−G4 |
|---:|---:|---:|---:|---:|
| 0 | .430449 | 0 | 0 | 0 |
| 1 | .201016 | .002319415 | .002319415 | 0 |
| 2 | .510116 | .017281505 | .017280120 | 1.384e−6 |
| 3 | .200707 | .000726534 | .000726533 | 2.75e−10 |
| 4 | 0 | 0 | 0 | 0 |
| 5 | .313551 | .006785906 | .006784481 | 1.425e−6 |
| 6–8 | 0 | 0 | 0 | 0 |

Sums: `Σg=.027113359526` (atom-rounded; assignment .027113328867),
`ΣG4=.027110549883` (residual2.778984e−6), `ΣG5=.027113359529`.
`R_J=−.020822570100`; `R_J+ΣG4=.006287979784`; `R_J+ΣG5=.006290789429`;
actual R2 `.006290758767`.

## 3. Relation to barG/G3

Phase32 support-conditioned `barG=.027110716433`, residual2.6124e−6 to actual
(assignment), slightly above global 4-moment G4 because it uses support-class
masses/moments (extra crystal information). G3 raw `.027085087272` short by
`2.824e−5`; G4 recovers almost all of it (99.99%), leaving 2.78e−6.
Including fifth moment/atomic support gives exact (G5≈g); remaining tiny
difference is rounding of input atom C/probs (assignment atoms rounded vs
actual unrounded baseline moments).

## 4. Certificate status / other crystals

- Explicit dual q coefficients for degree4/degree5 all levels in JSON
  (`levels_G4[*].env.dual_coef_t`, etc.); grid feasibility verified
  numerically (max violation ≤6.6e−8 for G4; not rigorous interval, but dual
  objective dominates with residual2.78e−6 > violation scale). A rigorous
  rational/interval enclosure would enclose q≤f; not done here.
- Other crystals not recomputed for G4 (requires per-level m3,m4); baseline is
  the only crystal with positive G2 shortfall, and G4 closes it with positive
  margin. G4 does not by itself give an all-crystal uniform proof; support
  distribution-free bound remains open. No counterexample; no finite-only Θ(C7)
  claim.

## 5. Files

- [scripts/01_G4.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase33/pod_s_spectral/w4_4moment_envelope/scripts/01_G4.py>)
- [outputs/01_G4.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase33/pod_s_spectral/w4_4moment_envelope/outputs/01_G4.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase33/pod_s_spectral/w4_4moment_envelope/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
