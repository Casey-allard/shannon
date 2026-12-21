# lq-p2-w02 — continuous-torus lattice packings in d=6 (Pod 2, Round 1)

Agent: `lq-p2-w02` (parent `lq-pod2`), task `task-23`, tree `tree-cf3b9aaf4be9b9c1`.
Workspace-only writes under this directory. Environment lock respected
(`CUDA_VISIBLE_DEVICES=""`, Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`,
`PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`).

## Assignment and exact formulation

Search continuous-torus **lattice** packings in `d=6` with `M in [1198, 1838]`
(volume bound `(7/2)^6 = 1838.265625`; certified-baseline threshold `M >= 1198`).

For `B` integer 6x6 with `det(B)=M>0`, `C=adj(B)`, the points are
`x(z) = (7/2)*(C z mod M)/M` over cosets `z in Z^6 / B Z^6`.
Equivalently `R = C Z^6 mod M = ker(B mod M) <= (Z/M)^6`, `|R|=M`, and the exact
zero-conflict condition is

```
for all nonzero r in R:  7 * max_i min(r_i, M-r_i) >= 2 M,
i.e. rmin(B) := min_{0 != r in R} max_i min(r_i, M-r_i) >= 2M/7.
```

All stored candidates are evaluated with **exact integer arithmetic**
(`torus_lattice.py`: row HNF reduction, exact adjugate/kernel enumeration;
`kernel_fast` is cross-checked against direct recursion `kernel_elements`).
`summarize.py` re-checks every stored matrix and computes exact `rmin`.

## What was done (all searches heuristic/bounded; no exhaustive d=6 claim)

1. **Exact d=2 exhaustive HNF scan** (`explore_d2.py`, `M=1..13`): lattice packing
   valid only for `M in {2,3,4,5,6,7,9,10}`; **max d=2 lattice M = 10**
   (e.g. generator `(1,3) mod 10`, `rmin=3 >= 20/7`; `M=11,12,13` all fail,
   best rmin 3). Hence `d2^3 <= 1000 < 1198` and products need a larger block.
2. **d=3 random HNF probe** (`scan_d3_random.py`, 20000 samples/M): valid at
   `M=30,31` (best rmin 9), none at `M=32..37` in the partial run (stopped after
   `M=37`); consistent with pod-mate w05's exhaustive d=3 max M=31
   (`31*31 = 961 < 1198`).
3. **d=4 random HNF scan `M=112..150`** (`scan_d4_random.py`, 1500 samples/M):
   no valid packing; max best rmin = 35 across the range (`need = 2M/7` up to
   42.86). `scan_d4_random_112_150.json`.
4. **d=4 balanced-HNF HNF-SA at M=120** (`hnf_sa.py`, 8 chains x 40000 iters):
   best exact rmin = **30** (need `>= 34.286`), 2 bad non-zero vectors remain;
   no valid packing. (`hnf_sa_d4_M120.json`; this d=4 block would be needed for
   the `d=2 x d=4 = 10 * 120 = 1200` product route, so that route is not
   certified.)
5. **d=6 cyclic (rank-1 superlattice) simulated annealing** (`cyclic_search.py`,
   30000 iterations/M): best exact rmin per M:
   `M=1198 -> 172` (need 342.29), `1200 -> 162` (342.86), `1250 -> 190` (357.14),
   `1300 -> 300` (371.43), `1400 -> 175` (400), `1500 -> 228` (428.57);
   all fail. (`cyclic_d6_probe.json`.)
6. **d=6 F_11-scaled subspace construction for M=1331=11^3** (`search_f11.py`):
   write `R = 121 * H` with `H = [I_3 | A] <= F_11^6` (3-dim subspace); validity
   is equivalent to every nonzero codeword having max cyclic norm `>= 4`
   (`2*11/7 = 3.1429`). 8 SA chains x 60000 iterations over `A in Mat_3(F_11)`:
   **no valid A found**; best chain had 20 bad codewords (`rmin=2`); other
   chains 26-68 bad. (`search_f11_seed100.json`; the earlier
   `search_f11_seed0.json` run is superseded because its move allowed rank
   collapse and is not used as evidence.)
7. **Mapped d=6 seed sanity check** (`summarize.py`): map the 1118 discrete
   `Z_7^6` seed points `x` to torus points `x/2` (`= (7/2)*(x/7)`); exact
   `pod2_exact.verify_torus` returns `ok=True`, `n=1118`, `min_sep="1"`, `L=2`
   (`11` is odd so `L=2` represents the half-integers exactly); `check_bound`
   reports `beats_certified_baseline=False`, `root_float=3.2216149645731527`,
   `threshold_d=1198`, `meets_threshold=False`.

## Exact recomputation (captured stdout: `outputs/summarize_stdout.txt`)

```
== d=6 cyclic SA probe ==
1198 rmin_exact 172 need >= 342.286 valid False
1200 rmin_exact 162 need >= 342.857 valid False
1250 rmin_exact 190 need >= 357.143 valid False
1300 rmin_exact 300 need >= 371.429 valid False
1400 rmin_exact 175 need >= 400.0 valid False
1500 rmin_exact 228 need >= 428.571 valid False
== d=6 F_11 scaled search M=1331 == best bad 20 found False
== d=4 HNF SA M=120 ==
seed 5 rmin_exact 30 need >= 34.286 valid False
seed 1 rmin_exact 30 need >= 34.286 valid False
seed 4 rmin_exact 30 need >= 34.286 valid False
seed 3 rmin_exact 20 need >= 34.286 valid False
seed 7 rmin_exact 24 need >= 34.286 valid False
seed 0 rmin_exact 30 need >= 34.286 valid False
seed 2 rmin_exact 30 need >= 34.286 valid False
seed 6 rmin_exact 30 need >= 34.286 valid False
== d=4 random HNF 112..150 == max best_rmin 35 any valid False
== mapped d6 seed == {'n': 1118, 'verify_torus_ok': True, 'verify_torus_min_sep': '1', 'verify_torus_reason': 'ok', 'L': 2, 'check_bound_1118_6': {'M': 1118, 'd': 6, 'beats_certified_baseline': False, 'root_float': 3.2216149645731527, 'threshold_d': 1198, 'meets_threshold': False}}
```

The exact full JSON (including every stored H/A matrix and all per-M tables)
is `outputs/results_summary.json`.

## Honest status

- **Best exact verified lattice M in d=6 found: none >= 1198.** The largest
  exact `rmin` values found are in the table above; none satisfies
  `7*rmin >= 2M`. No exact verified torus witness is emitted
  (`submission.json: witness = null`). This is a **numerical/heuristic negative
  search result**, not an exhaustive proof of non-existence.
- **Exact facts verified here:** d=2 lattice max M=10 (exhaustive HNF);
  exact integer `rmin` of every stored candidate; exact `Fraction` verification
  of the mapped d=6 seed (1118 points, min sep 1, does not beat baseline).
- Local lead message (w13, lead-checked, not re-proved here) reports the
  half-grid rounding lemma `R(2x) = floor(2x+1/2) mod 7` mapping every valid
  continuous-torus packing in `(R/(7/2)Z)^d` to a zero-conflict `Z_7^d` code of
  the same `M`, and `M_torus(d) = alpha(C7^{boxtimes d})`; for d=6 the discrete
  record is 1118 < 1198, which is consistent with this search finding no
  lattice (or any) torus packing with M >= 1198.

## Reproduce

From this directory:

```bash
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error explore_d2.py
$PY -B -W error cyclic_search.py --d 6 --M 1198 1200 1250 1300 1400 1500 --iters 30000 --seed 1 --out cyclic_d6_probe.json
$PY -B -W error scan_balanced.py 6 1200,1250,1400,1500,1600,1800 400 8
$PY -B -W error scan_d4_random.py 112 150 1500
$PY -B -W error search_f11.py 100 8 60000
$PY -B -W error hnf_sa.py --d 4 --M 120 --nproc 8 --iters 40000 --seed 0 --Bmax 12
$PY -B -W error summarize.py
```

## Files

- `torus_lattice.py` — exact HNF / adjugate / kernel / rmin utilities.
- `explore_d2.py` — exact d=2 exhaustive HNF scan.
- `scan_d3_random.py`, `scan_balanced.py`, `scan_d4_random.py` — random HNF probes.
- `cyclic_search.py` — cyclic generator SA; `cyclic_d6_probe.json`.
- `search_f11.py` — F_11-scaled M=1331 search; `search_f11_seed100.json`.
- `hnf_sa.py` — HNF SA; `hnf_sa_d4_M120.json`.
- `summarize.py` — exact recomputation & mapped seed check; outputs in `outputs/`.
- `submission.json` — final machine-readable submission.
