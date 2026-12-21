# p3-w02 — Round 2, T-4: canonical Fourier/Bohr diagnostics on the CORRECTED benchmark

**Agent:** p3-w02 · **Pod:** pod3_globald · **Workstream:** t4_globald · **Round:** 2
**Status:** `numerical` (float64 FFT mass fractions/entropy; integer counts, F₇ ranks, adjacency and additive energy exact)
**Candidate:** `is_candidate: false`, `gate_passed: false`.
**Scope:** finite-level diagnostics on five fixed codes only. **Not a Θ(C₇) bound, no corridor movement, no all-d theorem.**

Deliverables in this directory: `script.py`, `output.json` (exact captured stdout), `submission.json`, `README.md`.

Reproduce:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error script.py > output.json
```

`script.py` is standalone: it loads every coordinate file directly (skipping `#`
comment lines), verifies independence itself, and does not import any pod library
or other worker's code.

## Corrected benchmark and inputs

The only benchmark change from Round 1 is **d=6: M=1118 replaces M=1109**. All
five canonical codes were re-loaded and re-verified here.

| code | d | M | path (repo-relative) | note |
|---|---:|---:|---|---|
| M108_d4 | 4 | 108 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt | unchanged |
| M367_d5 | 5 | 367 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt | unchanged |
| **M1118_d6** | 6 | **1118** | runs/round1/pod4_witness/data/d6_stage25_1118.txt | **new d=6 canonical**; 1 leading `#` comment line skipped, 1118 coordinate rows |
| M3670_d7 | 7 | 3670 | research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json | unchanged |
| M3686_d7 | 7 | 3686 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt | unchanged |

**M=1118 txt vs JSON champion identity check (exact):**
`d6_stage25_1118.txt` (sha256 `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a`)
has the **same vertex set and identical row order** as
`research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`
(sha256 `0bbc6ad02148589e198b0d58ecbaa5912d73daea84aa07d16ff46ed20020d8f8`;
1118 vertices, symmetric difference 0). The comment line is
`# extracted from .../d6_chiral_1118_champion.json: size=1118 rate=3.2216149645731527`.

**d=6 set relations (exact):**
- `M1118` champion vs old `M1109`: intersection **12**, union **2215** (1118-only 1106, 1109-only 1097) — the corrected d=6 code is almost completely disjoint from the old one.
- `M1118` champion vs second distinct `M1118` (`d6_stage25_1118_cycle2.txt`): intersection **718**, union **1518** (matches SYNC_01 E3).

A second distinct M=1118 code (`d6_stage25_1118_cycle2.txt`) and the old M=1109
code are computed in `output.json` under `side_records` and
`side_by_side_1109_vs_1118`; they are **not** the canonical codes.

## Convention (identical to Round-1 p3-w02 / exp111)

- `x` is the {0,1} indicator on Z₇^d; `xhat = numpy.fft.fftn(x)` **unnormalised**.
- `B_0 = {0,±1,±2}^d = {0,1,2,5,6}^d`; outside coordinate `±3 = {3,4}`; `b(chi)` = number of coordinates of chi in {3,4}.
- Non-principal fractions exclude `chi=0` and divide by `Σ_{chi≠0}|xhat|²`; total fractions divide by `Σ_chi |xhat|²`.
- Heavy b=1 modes: `b(chi)=1` and `|xhat(chi)|/M ≥ 0.25`.
- `L4 = Σ_chi |xhat(chi)|⁴ / M⁴` (includes the principal mode's contribution 1; non-principal L4 = L4 − 1).
- Spectral entropy (Round-1 `P3-SPEC-ENTROPY` convention): `p(chi) = |xhat|² / Σ_{chi'≠0}|xhat|²` over all `7^d−1` non-principal chi; `H = −Σ p log p` in nats; flatness deficit `D = (log(7^d−1) − H)/d` in nats per coordinate.
- 3-consecutive-coset slab: fix ONE coordinate `j` to a cyclic window `{c,c+1,c+2} mod 7`; maximise over all `j` and `c` (denominator = non-principal mass).
- Hamming-shell shares: mass fraction by `b=0..d`; cumulative `b=1..3` also reported.

## Main results — canonical corrected benchmark

| code | d | M | non-princ. b=1 share | max_{chi≠0} \|xhat\|/M | L4 | heavy b=1 count | F₇ rank | single-coord 3-coset slab max | b=1..3 shell share (non-princ.) | H (nats) | D (nats/coord) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 0.6342400397 | 0.6846130348 | 4.4116637301 | 34 | 4/4 | 0.4617117274 | 0.9277754225 | 5.9057222714 | 0.4693754362 |
| M367_d5 | 5 | 367 | 0.5356495832 | 0.6740633834 | 6.1834310070 | 52 | 5/5 | 0.4400663970 | 0.9160570742 | 7.3712448594 | 0.4716492770 |
| **M1118_d6** | 6 | **1118** | **0.3720679431** | **0.6438110948** | **4.1723604604** | **64** | **6/6** | **0.4629402051** | **0.8896201804** | **10.1854203778** | **0.2483386694** |
| M3670_d7 | 7 | 3670 | 0.2004938774 | 0.7405813207 | 14.2889092344 | 72 | 7/7 | 0.4737943091 | 0.8973352094 | 10.0780195553 | 0.5061928963 |
| M3686_d7 | 7 | 3686 | 0.2418648522 | 0.6924822314 | 8.3490880253 | 70 | 7/7 | 0.4592308868 | 0.8936870788 | 10.8779158101 | 0.3919220027 |

Full-precision values are in `output.json` (`canonical_records[*]`).

### Mass fraction by b = 0..d — non-principal normalisation

| code | b=0 | b=1 | b=2 | b=3 | b=4 | b=5 | b=6 | b=7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 0.069286 | 0.634240 | 0.241336 | 0.052200 | 0.002938 | — | — | — |
| M367_d5 | 0.059929 | 0.535650 | 0.301161 | 0.079246 | 0.014476 | 0.009538 | — | — |
| **M1118_d6** | **0.045896** | **0.372068** | **0.346549** | **0.171003** | **0.050775** | **0.012973** | **0.000736** | — |
| M3670_d7 | 0.017509 | 0.200494 | 0.457231 | 0.239611 | 0.063724 | 0.013972 | 0.007365 | 0.000095 |
| M3686_d7 | 0.020461 | 0.241865 | 0.425117 | 0.226705 | 0.063219 | 0.015296 | 0.006844 | 0.000493 |

### Mass fraction by b = 0..d — total normalisation

| code | b=0 | b=1 | b=2 | b=3 | b=4 | b=5 | b=6 | b=7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 0.111151 | 0.605711 | 0.230480 | 0.049852 | 0.002806 | — | — | — |
| M367_d5 | 0.080457 | 0.523953 | 0.294585 | 0.077516 | 0.014160 | 0.009330 | — | — |
| **M1118_d6** | **0.054962** | **0.368532** | **0.343256** | **0.169378** | **0.050293** | **0.012850** | **0.000729** | — |
| M3670_d7 | 0.021887 | 0.199600 | 0.455193 | 0.238543 | 0.063440 | 0.013910 | 0.007332 | 0.000094 |
| M3686_d7 | 0.024845 | 0.240782 | 0.423215 | 0.225690 | 0.062936 | 0.015228 | 0.006813 | 0.000491 |

Cumulative b=1..3 shares: non-principal 92.778%, 91.606%, **88.962%** (M1118),
89.734%, 89.369%; total 88.604%, 89.605%, **88.117%**, 89.334%, 88.969%.
Principal fractions: 4.4981%, 2.1836%, **0.9503%** (M1118), 0.4456%, 0.4476%.

### Top-6 non-principal modes (freq ; |xhat|/M)

- **M108_d4:** [0,1,6,3] 0.684613; [0,6,1,4] 0.684613; [3,6,0,6] 0.684607; [4,1,0,1] 0.684607; [1,3,6,6] 0.670214; [6,4,1,1] 0.670214 — all b=1.
- **M367_d5:** [0,1,3,6,1] 0.674063; [0,6,4,1,6] 0.674063; [1,3,6,6,0] 0.666271; [6,4,1,1,0] 0.666271; [1,1,0,1,4] 0.664897; [6,6,0,6,3] 0.664897 — all b=1.
- **M1118_d6 (new):** [0,3,6,6,0,6] 0.643811; [0,4,1,1,0,1] 0.643811; [0,0,1,3,6,6] 0.633187; [0,0,6,4,1,1] 0.633187; [0,1,1,0,1,3] 0.627773; [0,6,6,0,6,4] 0.627773 — all b=1; max freq [0,3,6,6,0,6].
- **M3670_d7:** [3,6,0,0,0,0,0] 0.740581; [4,1,0,0,0,0,0] 0.740581; [0,0,1,0,1,3,6] 0.683617; [0,0,6,0,6,4,1] 0.683617; [0,0,1,3,6,6,0] 0.665025; [0,0,6,4,1,1,0] 0.665025 — all b=1.
- **M3686_d7:** [0,0,0,0,0,1,3] 0.692482; [0,0,0,0,0,6,4] 0.692482; [0,0,0,0,0,3,6] 0.675195; [0,0,0,0,0,4,1] 0.675195; [2,5,2,5,2,0,0] 0.532654; [5,2,5,2,5,0,0] 0.532654 (5th/6th are b=0).

`output.json` also carries `top6_all_modes` (principal first), `top6_distinct_nonprincipal_shells`
(±χ ties collapsed), phases, and the heavy-mode frequency lists.

### Spectral entropy (per code)

| code | H (nats) | H (bits) | H/log(7^d−1) | log(7^d−1)−H | D per coord | Σp² | 1/Σp² | exp(H) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 5.9057222714 | 8.5201562338 | 0.758776 | 1.877502 | 0.4693754362 | 0.00756843 | 132.13 | 367.13 |
| M367_d5 | 7.3712448594 | 10.6344584039 | 0.757619 | 2.358246 | 0.4716492770 | 0.00258313 | 387.13 | 1589.61 |
| **M1118_d6** | **10.1854203778** | **14.6944554684** | **0.872379** | **1.490032** | **0.2483386694** | **0.00029200** | **3424.65** | **26513.79** |
| M3670_d7 | 10.0780195553 | 14.5395088345 | 0.739868 | 3.543350 | 0.5061928963 | 0.00026627 | 3755.53 | 23813.78 |
| M3686_d7 | 10.8779158101 | 15.6935151944 | 0.798592 | 2.743454 | 0.3919220027 | 0.00014855 | 6731.81 | 52993.04 |

All `7^d−1` non-principal modes have positive probability in every canonical code
(no exact zero probabilities). The Round-1 `P3-SPEC-ENTROPY` d=4, d=5, d=7 values
and the old d=6 M=1109 value are reproduced to ≤1e-10 in
`round1_reference_entropy_checks`; the d=6 canonical value is now **D=0.2483386694**,
not 0.3249167733.

## Side-by-side: old d=6 M=1109 vs corrected d=6 M=1118

| quantity | old M=1109 | new M=1118 | delta (new − old) |
|---|---:|---:|---:|
| non-principal b=1 share | 0.3533630761 (35.34%) | **0.3720679431 (37.21%)** | **+0.0187048670** |
| max_{chi≠0} \|xhat\|/M | 0.6791843032 | **0.6438110948** | **−0.0353732084** |
| L4 = Σ\|xhat\|⁴/M⁴ | 4.2865403012 | **4.1723604604** | **−0.1141798408** |
| heavy b=1 count | 70 | **64** | **−6** |
| heavy b=1 F₇ rank | 6 (6/6) | **6 (6/6)** | 0 |
| single-coord 3-coset slab max | 0.4740493670 | **0.4629402051** | **−0.0111091620** |
| b=1..3 shell share (non-princ.) | 0.9024685519 | **0.8896201804** | **−0.0128483715** |
| H (nats) | 9.7259517549 | **10.1854203778** | **+0.4594686229** |
| D per coordinate | 0.3249167733 | **0.2483386694** | **−0.0765781038** |
| Σp² (spectral IPR) | 0.0002976131 | **0.0002920002** | −0.0000056129 |
| principal mass fraction | 0.0094263445 | **0.0095028432** | +0.0000764987 |
| additive energy E_add (exact int) | 55,111,833 | **55,406,510** | **+294,677** |

Non-principal b-shell deltas (new − old): b0 +0.0072067, b1 +0.0187049,
b2 −0.0337242, b3 +0.0021710, b4 +0.0078586, b5 +0.0011025, b6 −0.0033194.
Total-normalised deltas are in `output.json.side_by_side_1109_vs_1118`.

Exact rational L4: old 6483852040617/1512607274161; new **3259260247495/781155002888**.
Top-6 modes change completely (old centred on [0,0,0,0,0,3]; new on [0,3,6,6,0,6]).

Second distinct M=1118 (`cycle2`) is numerically close to the champion:
b1 0.3736895815, max 0.6510902706, L4 4.2327215488, heavy 64/rank 6/6,
slab 0.4638472992, b=1..3 share 0.8899792914, H 10.1714917957, D 0.2506600998.
So the d=6 conclusions below are stable across both verified M=1118 sets.

## Which Round-1 canonical conclusions survive the correction

**Unchanged:**
- d=4 (M=108), d=5 (M=367), d=7 (M=3670, M=3686) are bit-identical to the
  Round-1 p3-w02 `output.json` on every compared scalar, b-mass array, heavy
  count and F₇ rank (`round1_conclusions_after_correction.d4_d5_d7_shared_with_round1_unchanged`,
  max abs diff 0.0). All their tables above are unchanged.

**Survive (with the corrected d=6 row):**
- **b=1 non-principal share falls monotonically** d4→d5→d6→d7(M3686):
  63.4240% → 53.5650% → **37.2068%** → 24.1865% (old d6 was 35.3363%). The map
  endpoints **63.4% → 24.2% are unchanged** (M3686 at d=7). Strict monotonicity
  holds for both M=1118 variants.
- **Heavy b=1 modes have exact full F₇-rank d/d for all five canonical codes**:
  4/4, 5/5, **6/6**, 7/7, 7/7. The d=6 count changes 70→64 but full rank survives.
- **Single-coordinate 3-consecutive-coset slab max stays far below 88–93%**
  (44.0–47.4%; d=6 new is 46.294%). The Round-1 E2 erratum reading survives with
  d=6 updated; only the b=1..3 Hamming-shell alternative lands in 88–93%
  (88.962% non-principal / 88.117% total for new d6; all five in range).
- **Spectral-entropy deficit D is positive and exceeds (3/7)^d** at all five
  canonical codes; the qualitative reading survives, but the d=6 number is
  materially lower (D 0.32491677 → **0.24833867**).
- The additivity-energy "13.69x random" phrase is still **not** reproduced
  (d=7 values 14.2889 and 8.3491; new d=6 L4 4.17236).

**Change (d=6 M=1109 → M=1118 only):**
- b=1 share 35.3363% → **37.2068%** (up 1.87 pp; note b=2 mass drops 38.03%→34.65%).
- **max|xhat|/M 0.679184 → 0.643811, which drops BELOW the map's 0.65 lower
  edge.** So the Round-1 observation "d=4,5,6 and M3686 lie in 0.65–0.71" no
  longer holds: only d=4 (0.684613), d=5 (0.674063) and M3686 (0.692482) are in
  0.65–0.71; M1118_d6 is 0.643811 (below) and M3670_d7 is 0.740581 (above).
- L4 4.286540 → **4.172360** (non-principal L4 3.286540 → 3.172360).
- heavy b=1 count **70 → 64** (F₇ rank stays 6/6).
- slab max 47.405% → **46.294%**; b=1..3 shell share 90.247% → **88.962%**.
- spectral entropy H 9.725952 → **10.185420** nats; D 0.324917 → **0.248339**
  nats/coord (the Round-1 `P3-SPEC-ENTROPY` d=6 staged margin is superseded;
  d=4, d=5, d=7 margins are unchanged).
- The old M=1109 code still has its Round-1 statistics (reproduced in
  `side_records`), but it is no longer the canonical d=6 benchmark.

## Exactness checks

- All five canonical codes (and both side codes) pass the exact integer
  independence audit: `adjacent_pairs = 0`, `unique = M`, `Σ_e r(e) = M²`,
  `r(0) = M`; autocorrelation rounding max error ≤ 2.3e-12; Parseval relative
  error ≤ 1.1e-16.
- M=1118 txt/JSON champion identity: same vertex set, identical row order,
  symmetric difference 0.
- F₇ ranks, heavy counts, independence and additive energy are exact integers;
  L4 is the exact rational `7^d E_add / M⁴` (float agreement reported).
- SHA-256 of every input is recorded in `output.json`.

## Prior-art / provenance queries (recorded)

1. `rg -l -g '*.md' 'M=1118|M1118|1118' research/01_spectral_and_upper_atlas <campaign>/SYNC_01.md <campaign>/MASTER_OBSTRUCTION_MAP_APPEND_01.md`
   → SYNC_01.md and MASTER_OBSTRUCTION_MAP_APPEND_01.md (E3 correction), plus
   older frontier docs; Round-1 pod4 witness lab reports M=1118.
2. `rg -l -g '*.md' -i 'spectral entropy|flatness deficit' research/01_spectral_and_upper_atlas research/05_exact_theta_stages research/08_open_exploration <campaign>/runs/round1/pod3_globald`
   → Round-1 `P3-SPEC-ENTROPY/README.md` and pod3 worker reports define the
   entropy convention used here; no earlier M=1118 spectral diagnostics exist.
3. `rg -l -g '*.py' -g '*.md' '1118' <campaign>/runs/round1/pod3_globald <campaign>/runs/round2/t4_globald`
   → before this work only pod4 provenance and this worker's script.

Closest closed buckets: **Bucket 18** (Multi-Mode Bohr-Set Dichotomy), with
Bucket 12 (L4 additive energy) and Bucket 17 (Bohr bias) as context. This
submission is a diagnostic recomputation inside closed buckets, not a candidate,
breaks no closed assumption, passes no gate, and is `is_candidate: false`.

## What is NOT claimed

- No Θ(C₇) upper/lower bound, no all-d theorem, no corridor movement.
- No optimality or universality claim about the five codes; the corrected d=6
  record is a lower-bound benchmark only.
- Numbers are finite-level float64 diagnostics (integers/ranks exact as noted).
