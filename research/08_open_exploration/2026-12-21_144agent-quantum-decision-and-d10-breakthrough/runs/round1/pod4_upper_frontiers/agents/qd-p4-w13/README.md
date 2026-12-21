# qd-p4-w13 — Level ≥ 3 (4-point / degree-4 Terwilliger–Lasserre) on `C_7^{\boxtimes 3}`

**Pod:** Pod 4 (upper frontiers), worker `qd-p4-w13`
**Status:** exact **corrected** symmetry/orbit counts (strong product `C7^⊠3`) for `H = Z7^3 ⋊ S3` (order 2058) through k=4, and for `G = D7 wr S3` at k≤2 plus calibrated k=3 independent; **full 4-point SDP not solved**; **no new upper bound claimed**.

> **Correction notice (important).** An earlier draft of `symmetry_counts.py` used Cartesian-product adjacency (6 neighbours). That was wrong for `C_7^{\boxtimes 3}`: the strong product has adjacency `v−u ∈ {−1,0,1}^3 \ {0}` and degree `3^3−1 = 26`. All numbers below are from the **corrected strong-product run** and are the only numbers to use. `symmetry_counts.out` now contains the corrected captured output.

---

## 1. Assignment and benchmark values

Assignment: feasibility/structure of level ≥ 3 (4-point / degree-4 Terwilliger–Lasserre) on `C_7^{\boxtimes 3}`, extending Bucket-27 3-point value `theta_3(C7^3) = 35.127881`.

* `theta(C7) = 7 cos(pi/7)/(1 + cos(pi/7)) = 3.317667207394096`
* `theta(C7)^3 = 36.51728326918374` (assignment's `36.517666` is a typo; exact cube is `36.517283269…`)
* `3.30^3 = 35.937`
* Read-only prior tournament `r2_p3_w05`: `theta_3(C7^3)` without scalar triangle cuts = `35.127307801` (CLARABEL optimal); with scalar cuts = `35.127321012` (`optimal_inaccurate`). Bucket-27 quoted `35.127881` is `+5.73e-4` above the tighter reproduced value and was not re-derived here.
* Bucket 27 asymptotic kill: for every fixed k, `theta_k(C7^d)/theta(C7)^d → 1` (indeed `theta_k(C7^d) ≥ (1 − O(k(3/7)^d)) theta(C7)^d`).

A genuine 4-point value would satisfy `≤ 35.127881` (more PSD constraints than 3-point) and is already below `theta^3`. It cannot move `Theta(C7)` asymptotically (Bucket 27).

---

## 2. Exact corrected orbit counts (`C7^⊠3`, strong product)

`V = Z_7^3`, `N = 343`; adjacency `u~v ⇔ v−u ∈ {−1,0,1}^3 \ {0}`; `|E| = 343·26/2 = 4459`.

Groups:
* `B_3 = {±1}^3 ⋊ S_3`, stabilizer of 0 in the full affine group, `|B_3| = 48`.
* `S_3` coordinate permutations, `|S_3| = 6`.
* `H = Z_7^3 ⋊ S_3` (translations + coordinate permutations; the brief's "D7 wr S3, order 2058").
* `G = Z_7^3 ⋊ B_3 = D_7 wr S_3` (full automorphism group including reflections), `|G| = 16464`.

A k-point Boolean moment `p_S = E[∏_{v∈S} x_v]` (`x_v^2 = x_v`, `x_u x_v = 0` for strong-product edges) depends only on the symmetry orbit of the k-subset `S`. `# independent k-subset orbits` = number of nonzero k-point variables.

### 2.1 H = Z7^3 ⋊ S3 (order 2058) — complete, corrected

| k | all k-subset orbits | independent k-subset orbits |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 43 | 38 |
| 3 | 3508 | 2706 |
| 4 | 279432 | 170842 |

### 2.2 G = D7 wr S3 (order 16464) — corrected / calibrated

| k | all k-subset orbits | independent k-subset orbits |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 19 | 16 |
| 3 | 544 | **406** |
| 4 | pending (not computed) | pending (not computed) |

* `G` k=2: 19 pair orbits total; the edge differences `{−1,0,1}^3\{0}` split under `B_3` into 3 orbits by number of nonzero coordinates → `19 − 3 = 16` independent pair orbits.
* `G` k=3 independent `= 406` is exact and matches the calibrated `m3` variable count of `r2_p3_w05`: `423 = 1 (y0) + 16 (free non-neighbour m2) + 406 (m3)`. `G` k=3 all `= 544` was obtained in the earlier all-count run (all-subset counts do not depend on adjacency).
* `G` k=4 was not completed before the worker freeze.

### 2.3 Identity-element independent counts (corrected strong product)

Exact bitset computation (two counts agree):
* `#independent k-subsets` for k = 1,2,3,4: **`343`, `54194`, `5242755`, `348220117`**.
* `allowed0` (vertices not adjacent to 0 and ≠0) has `343−1−26 = 316` vertices; independent pairs in `allowed0` = `45855`; independent triples in `allowed0` = `4060876`.
* Checks: `k=2: C(343,2) − 4459 = 54194`; `k=3: 343·45855/3 = 5242755`; `k=4: 343·4060876/4 = 348220117` (both divisible exactly).
* `B_3`-orbits on characters of `Z_7^3` = `20` (orbit sizes `1×1, 3×6, 3×8, 3×12, 9×24, 1×48`; little-group orders `48, 8, 6, 4, 2, 1`).
* `B_3` vertex orbits = 20; nonzero pair classes = 19; edge difference classes = 3; independent pair classes = 16 (under G).

---

## 3. Structure of the 4-point / degree-4 moment matrix

Natural degree-4 (Lasserre-2) stable-set relaxation on `C7^3`: pseudo-moments `p_S` for independent `S`, `|S| ≤ 4`, with full degree-2 moment matrix
`M_2 = [p_{S∪T}]_{|S|,|T|≤2} ⪰ 0`
(plus the degree-3 localizing matrices already inside `theta_3`). Every entry is a moment of at most 4 vertices.

Exact dimensions (corrected):
* Degree ≤ 2 monomial space modulo `x_v^2=x_v` and strong-product edge-zero:
  `1` constant + `343` single vertices + nonedge pairs `C(343,2) − 4459 = 54194` = **`54538` rows**.
* Under translations `Z_7^3` the moment matrix block-diagonalizes by momentum `χ ∈ Z_7^3`:
  * `χ = 0`: `1` constant + `1` linear mode + `158` pair-difference modes = **160×160**;
  * each `χ ≠ 0` (342 momenta): `1` linear mode + `158` pair-difference modes = **159×159**.
  * `# pair-difference classes = 54194/343 = 158`; `160 + 342·159 = 54538` (checks).
* Further `B_3` reduction: 20 character orbits with little groups `48,8,6,4,2,1` (multiplicities `1,3,3,3,9,1`); the 159/160-dimensional translation blocks split into little-group isotypic blocks of multiplicities `m_ρ`. This final little-group decomposition of `M_2` was **not** completed.
* Moment-variable orbits for `|S| ≤ 4`:
  * under `H`: `1 + 1 + 38 + 2706 + 170842 = 173588`;
  * under `G`: `1 + 1 + 16 + 406 + (#G k=4 orbits)`; k=4 pending (order `3×10^4` expected from `|G|=16464` and identity count `348220117`).

**Tractability verdict.** Full 4-point system: 54,538-row moment cone, translation blocks up to 160, `173,588` moment-variable orbits under `H` (about `2×10^4` under `G` after also completing k=4 and the little-group decomposition). Single-worker CPU `CLARABEL`/`SCS` assembly and solution was not tractable in this run; **no 4-point numeric bound was obtained**.

---

## 4. Structural obstruction, closed buckets, assumption to break

* **Closed buckets screened:** 25 (degree-2/RLT-2 saturates at 1 for d≥4; needs ≥ degree-3/4 moments), 26 (2-point LP cuts slack at d≥4; true 3-point PSD needed), **27 (fixed-level Terwilliger/Lasserre-k: 3-point gives 35.127 at d=3 but ratio→1)**. The 4-point rung is the next step inside closed Bucket 27, not a new engine.
* **Asymptotic kill (repeated honestly):** for every fixed k, conditioning on `k−1` vertices deletes at most `O(k 3^d)` of `7^d` vertices, so by vertex-transitivity `theta_k(C7^d) ≥ (1 − O(k(3/7)^d)) theta(C7)^d` and `theta_k(C7^d)/theta(C7)^d → 1`. No fixed-level 4-point value, however far below `35.127881` at d=3, can prove `Theta(C7) < theta(C7)`.
* **Assumption a genuinely new mechanism must break:** *"a bounded-order local pseudo-moment / fixed-level Lasserre–Terwilliger PSD relaxation suffices."* A new mechanism must either (a) let moment order grow with `d` (`k(d)=ω(1)`) with an all-`d` proof, or (b) leave the pure PSD moment hierarchy and couple global physical-space positivity/Boolean structure (e.g. an inverse theorem or an all-`d` non-SDP certificate) beyond finitely many localizing moments. Going 3-point → 4-point at fixed d=3 breaks no closed assumption.

---

## 5. Files and reproduction

* `symmetry_counts.py` — main corrected integer Burnside counter (patched to strong-product adjacency; full `main()` is slow at G k=4).
* `run_h_and_g2.py` — the fast runner that produced the captured corrected output (H k=1..4 complete; G k=1; G k=2 interruption documented; G k=3 independent calibration 406).
* `symmetry_counts.out` — captured corrected run output (H complete; G k=1; G k=2 was interrupted after 2 min; all/indep k=2 are known 19/16).
* `symmetry_counts_corrected.out` — same captured output.
* `strong_identity_counts.json` — exact identity counts and their two-way verification.
* `README.md`, `submission.json` — this report and machine-readable record.

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_h_and_g2.py
```

## 6. Limitations (honest)

1. `G = D7 wr S3` k=4 orbit count (independent and all) not computed; `G` k=3 independent `=406` is taken from the exact `r2_p3_w05` calibration (the corrected Burnside run was not completed to k=3).
2. The 4-point SDP was not assembled or solved; no numeric bound below `35.127881` or `36.517283269` is claimed.
3. Only translation-level block reduction of `M_2` is given; the little-group isotypic decomposition was not completed.
4. The 3-point values are quoted from read-only `r2_p3_w05`, not re-solved here; Bucket-27 `35.127881` was not reproduced (`0.000573` difference vs the tighter value).
5. All orbit counts are exact integers; no float counts, no rational/interval/Lean certificates, no new spectral candidate.
