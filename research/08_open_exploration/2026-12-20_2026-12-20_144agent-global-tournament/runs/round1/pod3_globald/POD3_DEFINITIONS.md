# Pod 3 — Global-in-d optimal-face dichotomy: shared definitions

**Lead:** `pod3-globald`. **Tree:** `c5f2cc0dd3e255de`. **Task:** `pod3-globald` / `task-3`.
**Scope:** all files under `runs/round1/pod3_globald/` only. No cross-pod reads in Round 1.

## 1. Staged record codes (actual stored files)

| d | M | file |
|---:|---:|---|
| 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` |
| 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` |
| 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` |
| 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` |
| 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` |

All five were re-verified: unique points, coordinates in `0..6`, **0 adjacent pairs**
(no two distinct points differ by a vector in `{0,±1}^d mod 7`), Parseval
`Σ_χ |x̂(χ)|² = 7^d M`. See `canonical_stats.json` and `lib/seed_io.py`.

## 2. Fourier convention (matches exp111 / MASTER_OBSTRUCTION_MAP)

- `x` = 0/1 indicator of the code on `Z_7^d`; `x̂(χ) = Σ_v x(v) exp(-2πi χ·v/7)` (numpy `fftn`, unnormalised).
- `B_0 = {0,±1,±2}^d`; a frequency coordinate is **outside** `B_0` iff it is `±3 = {3,4}`.
- Bohr weight `b(χ) = #{j : χ_j ∈ {3,4}}`. "`b=1` modes" have exactly one coordinate in `{3,4}`.
- Non-principal normalisation: sums over `χ ≠ 0`.
- `θ = ϑ(C7) = 7 cos(π/7)/(1+cos(π/7)) = 3.3176672073940954`.
- Gate baseline: `(3/7)^d`: d=4 `0.0337359434`, d=5 `0.0144582614`,
  d=6 `0.0061963978`, d=7 `0.0026555990`.

Recomputed canonical values (exact, from full `7^d` arrays):

| code | d | M | M^(1/d) | M/θ^d | max_{χ≠0}\|x̂\|/M | b=1 non-princ. mass | heavy b=1 F7-rank | Σ_{χ≠0}\|x̂\|⁴/M⁴ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 3.2237 | 0.8914 | 0.68460 | 63.42% | 4/4 | 3.412 |
| M367_d5 | 5 | 367 | 3.2579 | 0.9131 | 0.67412 | 53.56% | 5/5 | 5.183 |
| M1109_d6 | 6 | 1109 | 3.2173 | 0.8316 | 0.67919 | 35.34% | 6/6 | 3.287 |
| M3670_d7 | 7 | 3670 | 3.2303 | 0.8295 | 0.74058 | 20.05% | 7/7 | 13.289 |
| M3686_d7 | 7 | 3686 | 3.2323 | 0.8332 | 0.69248 | 24.19% | 7/7 | 7.349 |

These reproduce exp111's reported `b=1` mass drop `63.4% → 24.2%`, heavy-mode
full rank `d/d`, and `max|x̂|/M ≈ 0.65–0.74`.

## 3. Species-1 gate contract

`checks/verify_candidate.py` requires (within 60 s, exit 0, `passed: true`):
- output JSON `{"species":"species1","metric_name":...,"direction":"higher_is_better","values":{"d4":..,"d5":..,"d6":..,"d7":..}}`;
- finite values at d=4,5,6,7; strict `value[d] > (3/7)^d` for d=5,6,7 (d=4 advisory).
Passing is **eligible for adversarial verification, not a proof**. Never quote a
Species-1 value as a Θ(C₇) bound; all results here are finite-level only.

## 4. Margin convention for the designated candidate builders

For each `d`, the reported value is the **minimum over the staged record codes at
that dimension** of the stated global quantity computed from the full `7^d`
array/FFT. Candidate IDs: `P3-BOHR-LINF`, `P3-L4-ENERGY`, `P3-B1-SURPLUS`,
`P3-SPEC-ENTROPY`, `P3-CLIQUE-BALANCE`, `P3-SIXTH-MOMENT`, `P3-BOHR-RANK`,
`P3-SLAB3`, `P3-SIZE-ENTROPY`, `P3-LOCAL-DECAY-KILL`, `P3-PHASE-KILL`,
`P3-B0-LEAK`, `P3-FOURIER-L1L2`, `P3-PAIRMI-KILL`, `P3-HEAVY-MASS`, `P3-IPR`,
`P3-COLLISION`.

## 5. Directory layout

- `workers/p3-wNN/` — root-spawned worker set (POD3_ASSIGNMENTS.md).
- `workers_lead/p3-wNN/` — lead-spawned worker set (redirected here to avoid collisions).
- `candidates/` — candidates from the root-spawned set.
- `candidates_lead/` — candidates from the lead-spawned set.
- `POD_REPORT.json`, `POD_REPORT.md` — pod aggregate (lead-owned).
- `ROSTER.json` — headcount 24 roster.
