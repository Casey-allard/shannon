# lq-p2-w11 — Continuous-torus non-lattice packing search in d=7

**Agent:** lq-p2-w11 (Pod 2, `pod2_torus_highd`, shared task task-23)
**Status:** `numerical` — **no new certified record**. Best exact verified object is a
**control** torus witness of size M=3686 (the old d=7 discrete record mapped x->x/2),
which passes both exact verifiers but does NOT beat 3686 or the certified baseline.
Best *numerical* near-feasible packings reach M=3969 with only one ± bad difference
vector (min L∞ distance exactly 1/2); they are NOT witnesses.

## Target and structural context

Target: exact rational zero-conflict packing M >= 3904 in (R/(7/2)Z)^7
(`(3904)^(1/7) = 3.258913... > 3.2588407547`; old record 3686; volume bound
3.5^7 = 6433.93; vartheta^7 = 4424.4 so M <= 4424 for any valid packing).

Lead-relayed structural lemma from w13 (not independently re-proved here):
half-grid rounding `R(2x)=floor(2x+1/2) mod 7` maps every valid continuous-torus
packing to a zero-conflict Z_7^d code of the same size, so
`M_torus(d) = alpha(C7^d)` for all d. Consequence: a torus packing of size >=3904
in d=7 would in particular give a discrete d=7 code of size >=3904; conversely the
continuous search cannot exceed the discrete independence number. All our
near-feasible lattice objects below fail exact verification and yield no code.

## Method

1. **Soft-cube relaxation** (`torus_opt.py`, `fast_relax.py`):
   - torus side L=3.5; energy `E = sum_pairs max(0, target - s_ij)^2`,
     `s_ij` = smooth p-norm (`p=20/40/100`) or direct-max of the cyclic
     coordinate gaps; analytic subgradient; neighbor pairs from
     `scipy.spatial.cKDTree(boxsize=3.5).query_pairs(r, p=inf)`.
   - L-BFGS-B (`scipy.optimize.minimize`, ftol=1e-18) and FIRE;
     continuation/annealing over increasing targets
     `0.5 -> ... -> 1.02` with small jitter; cold and warm starts.
   - Calibration in d=2: M=10 reaches min separation 1.02 in 3/4 trials;
     M=11 jams at <=0.9545 (consistent with α(C7⊠C7)=10). In d=3 the
     continuation did NOT reach M=33 (jams at ~0.79-0.875), so the float
     optimizer is not reliable at high density; this is the main numerical
     finding for the direct-relaxation route.
2. **Exact rational lattice search** (`lattice_search.py`, `lattice_local.py`,
   `lattice_fast.py`, `lattice_add.py`):
   - A denominator-q lattice packing of (R/(7/2)Z)^7 corresponds to a finite
     subgroup H <= Z_n^7, n=7q/2, with min cyclic Lee distance >= q.
   - For squarefree/composite n (n=42,35,63,70) H splits into F_p row spaces
     (or an elementary 3Z_9 component) with prescribed dimensions; exact
     bad-element count over all |H| elements; simulated annealing on the
     generator matrices. Each evaluation is exact integer arithmetic.
3. **Exact snapping/verification** (`tools/pod2_exact.py`,
   `checks/verify_lower_and_quantum.py`): the control witness stores exact
   strings `"p/2"`; verified with `Fraction` cyclic L∞ >= 1 by both verifiers.
   The near-miss lattices are recorded as integer grids Z_n^7/q (exact) but
   deliberately are not claimed as witnesses.

## Results (honest)

### Exact verified object (control, not a record)

`witness_d7_M3686_control.json` — read-only seed `seeds/d7_M3686.txt` mapped
`x -> x/2` into the torus. sha256
`c1a44b0b3e0c1c162471e163c921c09279caf873741e1af8503b881bee58a76e`.
Both verifiers accept: `verify_torus` -> `ok:true, L:2, min_sep:"1", n:3686,
d:7`; campaign verifier -> `status: "verified"`,
`pairs_checked: 6791455`, accepted as certificate 1.
`check_bound(3686,7)` -> `beats_certified_baseline: false`,
`root_float: 3.2322720320894334`, `meets_threshold: false`.
This equals, not exceeds, the old integer record.

### Best numerical near-feasible lattice objects (NOT witnesses)

| id | M | grid | bad diff. elements | conflicting unordered pairs | pairs at exact dist 1 | min L∞ |
|---|---:|---|---:|---:|---:|---:|
| c0_M3969_q12 | 3969 | Z_42^7/12, q=12 | 2 (±x) | 3969 | 138915 | 1/2 |
| e63_M3969_q18 | 3969 | Z_63^7/18, q=18 | 2 (±x) | 3969 | 115101 | 1/2 |

Both have **exactly one ± pair of bad difference vectors**, each of order 21;
the bad edges form 21-cycles (odd), so they cannot be removed by deleting a
few points (a vertex cover of each odd cycle is needed). They are near-misses
only; exact `verify_torus` would fail. Annealing minimum bad counts:
c0 (n=42, dims F3^4 x F7^2, M=3969): 2; e63 (n=63, F3^4 x F7^2, M=3969): 2;
d35 (n=35, F5^4 x F7^1, M=4375): 8; d70a (M=4000): 4; d70b (M=3920): 4;
c1 (M=4032): 24; c2 (M=4116): 10. No zero-bad subgroup was found.
The near-miss grids are in `c0_lattice_3969_int.npy` / `e63_lattice_3969_int.npy`
(hashes and exact conflict stats in `near_miss_summary.json`).

### Best numerical float margins

- M=3686 (seed mapped /2): min L∞ = 1 exactly (0 margin; 684636 contact pairs
  at distance exactly 1, float). This is exact with Fractions, not a new record.
- M=3969 near-lattices: min L∞ = 1/2 (3969 conflicting pairs).
- No float configuration with M>3686 and min separation >=1 was found, so no
  rounding/snapping to an exact rational witness was possible. Direct
  relaxation from random starts in d=7 was not completed before wrap-up and is
  not claimed.

## Files

- `torus_opt.py`, `fast_relax.py`: soft-cube energy/gradient, L-BFGS-B/FIRE,
  continuation, hard stats.
- `lattice_search.py`: random squarefree subgroup sampler + CRT bad counter.
- `lattice_local.py`, `lattice_fast.py`, `lattice_add.py`: exact-integer
  annealing over generator matrices; candidate definitions.
- `witness_d7_M3686_control.json`: exact rational control witness (verified, NOT new).
- `verify_control_campaign.json/.txt`: campaign-verifier output on control.
- `near_miss_summary.json`: exact stats + sha256 of near-feasible grids.
- `c0_lattice_3969_{int,float}.npy`, `e63_lattice_3969_{int,float}.npy`.
- `lat_local_c0_*.json`, `latfast_*.json`, `latadd_*.json`: best generator
  matrices per run; `ann_*.log`, `add_*.log`, `latloc_c0_*.log`: captured run logs.
- `calibration_outputs.txt`: captured d=2/d=3 calibration and d=7 seed stats.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd runs/round1/pod2_torus_highd/agents/lq-p2-w11
$PY -B -W error ../../tools/pod2_exact.py witness_d7_M3686_control.json
$PY -B -W error ../../../../checks/verify_lower_and_quantum.py \
    --witness witness_d7_M3686_control.json
$PY -B -W error lattice_fast.py c0 20 40000 0.8 lat_local_c0_1.json
$PY -B -W error lattice_add.py e63 0 60000 0.8
```

Hygiene: all Python run with `-B`, `PYTHONDONTWRITEBYTECODE=1`, single-thread
BLAS; no packages installed, no git operations, no writes outside this agent
directory, no `__pycache__`/`.pyc`/binaries left.
