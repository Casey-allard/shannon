# P3-BOHR-RANK — full-rank heavy b=1 mode certificate (Species 1)

**Agent:** p3-w10 (Pod 3, `pod3_globald`)  
**Status:** `numerical` (finite-level d=4..7 diagnostic)  
**Candidate:** `P3-BOHR-RANK`, species `species1`, metric `heavy_b1_mode_f7_rank_fraction`, direction `higher_is_better`  
**Frozen gate:** `passed: true` (all checks pass; evaluator runtime ~0.7 s, exit 0)

## Claim

For every `d = 4,5,6,7`, the minimum across the staged record codes at that
dimension of `rank_{F_7}(heavy b=1 Fourier modes) / d` equals **1.0 exactly**:

| d | record codes at d | heavy b=1 counts | F_7 ranks | min rank/d |
|---|---|---|---|---|
| 4 | M=108 | 34 | 4 | **1.0** |
| 5 | M=367 | 52 | 5 | **1.0** |
| 6 | M=1109 | 70 | 6 | **1.0** |
| 7 | M=3670, M=3686 | 72, 70 | 7, 7 | **1.0** |

Thus on all five staged record codes the heavy `b=1` frequency vectors span
all `d` coordinate directions over `F_7` (full rank `d/d`), blocking any
codim-1 Bohr-restriction reduction of these codes. This is a finite-level
numerical diagnostic, **not** a `Theta(C_7)` bound and not an all-d theorem.

## Definition (fixed a priori)

For a code `I ⊂ Z_7^d` with 0/1 indicator `x` and unnormalised DFT
`xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)`:

- `b(chi) = #{ j : chi_j in {3,4} }` is the number of coordinates of `chi`
  outside `B_0 = {0, ±1, ±2}^d` (i.e. equal to `-3` or `+3` mod 7).
- A frequency vector is `b=1` iff `b(chi)=1`.
- A `b=1` frequency vector is **heavy** iff `|xhat(chi)| / M >= 0.25`
  (`M = |I|`; threshold 0.25 fixed a priori).
- The certified margin at dimension `d` is
  `m_d = min over staged record codes at d of rank_{F_7}(heavy b=1 vectors) / d`.
  The rank is exact Gaussian elimination over `F_7` on the integer frequency
  vectors `chi in Z_7^d`.
- The full `7^d` grid is scanned; there is no conditioning on a subset of
  vertices.

**Threshold rigor.** The float64 FFT magnitude decides membership for `b=1`
modes more than `2e-3` from 0.25. Any `b=1` mode within `2e-3` of 0.25 is
decided by an exact cyclotomic-integer comparison: with
`n_k = #{v in I : chi.v ≡ k mod 7}` and `c_m = sum_k n_{k+m} n_k`,
`|xhat(chi)|^2 = sum_m c_m zeta^m` is reduced to `A + B*u1 + C*u1^2` in
`Q(u1)`, `u1 = 2 cos(2*pi/7)` the unique root of `x^3+x^2-2x-1` in `(1,2)`;
the sign of `16|xhat|^2 - M^2` is then evaluated exactly over integers on a
certified rational enclosing interval for `u1`. There are 16 such modes at
`d=6, M=1109` (min heavy ratio `0.2501046`, max non-heavy `0.2496651`) and 4
at `d=7, M=3686` (min heavy `0.2506998`, max non-heavy `0.2325939`); every
exact decision agrees with the float decision. All other `b=1` modes have
float margin `> 2e-3`, orders of magnitude above FFT rounding error.

## Per-code evidence

| code | d | M | independent | adjacent pairs | parseval residual | heavy b=1 | F_7 rank | rank/d | near-threshold exact |
|---|---|---|---|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | true | 0 | 0.0 | 34 | 4 | 1.0 | 0 |
| M367_d5 | 5 | 367 | true | 0 | 0.0 | 52 | 5 | 1.0 | 0 |
| M1109_d6 | 6 | 1109 | true | 0 | 0.0 | 70 | 6 | 1.0 | 16 (all agree) |
| M3670_d7 | 7 | 3670 | true | 0 | 0.0 | 72 | 7 | 1.0 | 0 |
| M3686_d7 | 7 | 3686 | true | 0 | 0.0 | 70 | 7 | 1.0 | 4 (all agree) |

Independence audit: autocorrelation `r = ifftn(|xhat|^2)` rounded exactly and
summed over `{0,±1}^d`; every code has `0` adjacent pairs and worst rounding
fraction `< 1e-6`. Parseval residual `|sum|xhat|^2/(7^d M) - 1| = 0.0`.

Local-conditioning baseline comparison (gate requirement only; not a claim of
asymptotic significance): `(3/7)^d` at `d=4,5,6,7` is
`0.0337359, 0.0144583, 0.0061964, 0.0026556`; the reported `m_d = 1.0` beats
it at `d=5,6,7` with excess `0.98554, 0.99380, 0.99734`.

## Inputs (exact stored coordinates; read-only)

- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt`
- `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`

All coordinates are reduced mod 7; the loader checks `len==M`, uniqueness,
and adjacency; the 3670 JSON header (`d=7, size=3670`) is checked.
The per-code heavy frequency vectors and their `|xhat|/M` values are recorded
in `../../workers_lead/p3-w10/output.json`.

## What is proved vs. numerical

- **Exact arithmetic (computer-assisted):** for the `b=1` modes listed in the
  worker output, the `F_7` rank is exact Gaussian elimination; independence
  and Parseval audits are exact to `< 1e-6` rounding; near-threshold heavy
  membership is exact cyclotomic integer arithmetic.
- **Numerical:** FFT magnitudes used to identify non-near heavy modes; the
  choice of five staged record codes; all reported values are finite-level
  `d=4..7` observations.
- **Not claimed:** no asymptotic `d -> infinity` statement, no `Theta(C_7)`
  upper or lower bound, no statement about all independent sets, and no proof
  that heavy `b=1` modes must have full rank for arbitrary codes.

## Prior art / closed-bucket check

Closest Buckets: **18** (multi-mode Bohr-set dichotomy; exp111 already
reported full-rank `d/d` heavy-mode analysis on record codes), **17**
(single-kernel `L^{2q}` Hölder and codim-1 Bohr bias), **27** (fixed-level
Terwilliger/Lasserre SDP). This candidate is distinct from those closed
constructions in that it packages an exact full-grid `F_7` rank computation of
the heavy `b=1` Fourier modes as a reproducible Species-1 diagnostic; it is
not a fixed-level SDP, not a single-hyperplane Bohr restriction, and not a
degree-2 RLT/Shor moment relaxation. It makes no new spectral bound claim.

Prior-art searches actually run (read-only `memory/ARCHIVE_INDEX.sqlite` FTS):
`heavy AND Bohr AND rank`, `"full-rank" AND "Bohr"`,
`"b=1" AND "Fourier" AND "rank"`, `"heavy modes" AND "rank"`, plus the
campaign map. Hits: `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Bucket 18 and §5
Target (a) (exp111 full-rank observation); no other prior candidate artifact
defines this exact `F_7` rank-fraction metric.

## Reproduce

From the repository root (candidate dir = `runs/round1/pod3_globald/candidates_lead/P3-BOHR-RANK`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/candidates_lead/P3-BOHR-RANK/evaluate.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/lib/gate_harness.py \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/candidates_lead/P3-BOHR-RANK

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w10/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w10/output.json
```

## Falsifier

Recompute the five heavy `b=1` mode sets from the stored seed coordinates; a
single code whose heavy `b=1` vectors have `F_7` rank `< d`, or any `b=1`
mode within `2e-3` of 0.25 whose exact cyclotomic decision differs from the
float decision, would refute the reported `1.0` values. The smallest runnable
check is `workers_lead/p3-w10/script.py` (its `checks` block) or
`checks/verify_candidate.py --manifest .../manifest.json`.

## Files

- `manifest.json` — Species 1 candidate manifest.
- `evaluate.py` — standalone evaluator; prints only the Species 1 JSON object.
- `output.json` — exact captured evaluator stdout.
- `gate_result.json` — frozen verifier result (`passed: true`).
- `README.md` — this file.
- `../../workers_lead/p3-w10/script.py` — detailed per-code evidence generator.
- `../../workers_lead/p3-w10/output.json` — per-code heavy counts, ranks, rank/d,
  heavy vectors, near-threshold exact audit.
- `../../workers_lead/p3-w10/submission.json` — evidence-contract submission.
