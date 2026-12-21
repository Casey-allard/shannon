# p3-w09 — P3-SIXTH-MOMENT (Species 1, numerical)

**Worker:** p3-w09 (Pod 3, `pod3_globald`)  
**Candidate path:** `runs/round1/pod3_globald/candidates_lead/P3-SIXTH-MOMENT/`  
**Worker path:** `runs/round1/pod3_globald/workers_lead/p3-w09/`  
**Status:** `numerical` — finite-level diagnostic, **not** a proof and **not** a Θ(C₇) bound.

## What was computed

For an independent set `I ⊆ Z_7^d` with indicator `x` and unnormalised DFT

```
xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7),     chi in Z_7^d,
```

define the **non-principal sixth Fourier moment**

```
S6(I) = sum_{chi != 0} |xhat(chi)|^6 / |I|^6 .
```

It is dimensionless, nonnegative, and scale-free (normalised by `M^6`). The principal
mode `chi = 0` (with `|xhat(0)| = M`) is excluded. Higher `S6` means a more concentrated,
less flat spectrum — a global L6 / reverse-hypercontractivity-type spectral concentration
diagnostic over all `7^d` Fourier coordinates.

The **certified margin** at dimension `d` is the minimum of `S6` over the staged record
codes at that dimension. Values (float64 `numpy.fft.fftn`, all modes):

| Record | d | M | n = 7^d | exact independence (`adjacent_pairs`) | S6 (non-principal) |
|---|---:|---:|---:|---|---:|
| M108_d4 | 4 | 108 | 2,401 | yes (0) | 1.1199146214055384 |
| M367_d5 | 5 | 367 | 16,807 | yes (0) | 1.478517948332436 |
| M1109_d6 | 6 | 1,109 | 117,649 | yes (0) | 0.48543409892922684 |
| M3670_d7 | 7 | 3,670 | 823,543 | yes (0) | 2.934606081200039 |
| M3686_d7 | 7 | 3,686 | 823,543 | yes (0) | 1.2264699763712044 |

Per-dimension minimum (`d7` = min over M3670 and M3686, attained at M3686):

| d | margin m_d = min S6 | baseline (3/7)^d | ratio m_d / (3/7)^d | above baseline? |
|---:|---:|---:|---:|---|
| 4 | 1.1199146214055384 | 0.033735943356934604 | 33.1964816 | yes (advisory) |
| 5 | 1.478517948332436 | 0.014458261438686257 | 102.2611159 | **yes (gate)** |
| 6 | 0.48543409892922684 | 0.0061963977594369675 | 78.3413392 | **yes (gate)** |
| 7 | 1.2264699763712044 | 0.0026555990397587 | 461.8430561 | **yes (gate)** |

Independent cross-check: the non-principal fourth moment
`S4 = sum_{chi!=0}|xhat(chi)|^4/M^4` computed in `script.py` equals
`l4_energy_over_M4 - 1` from the pod's `canonical_stats.json` (the principal mode
contributes `M^4/M^4 = 1`), e.g. d=4: 3.4116637300754 vs 4.4116637300754 - 1.
Parseval `sum |xhat|^2 / (7^d M) = 1` to float64 rounding for every record.

## Gate result

`lib/gate_harness.py candidates_lead/P3-SIXTH-MOMENT` returned:

- `gate_passed: true`, `gate_exit_code: 0`, `failed_checks: []`
- evaluator exit 0, harness time 0.4609 s; verifier runtime 0.83786 s (timeout 60 s)
- `species1.beats_local_decay.d5/d6/d7` all true; d4 advisory above baseline
- Species 1 metadata checks all pass (candidate id, claim, definitions, source, novelty).

Passing the gate means **eligible for adversarial verification**, not proof.

## What is proved vs. what is only numerical

- **Exact (computer-assisted integer check):** each of the five stored seeds is a
  duplicate-free independent set of `C7^{⊠d}`; the worker script counts adjacent pairs
  over all `3^d - 1` nonzero shifts in `{0,+1,-1}^d` in exact integer arithmetic and gets
  `adjacent_pairs = 0` for all five. Seed sizes and the M=3670 JSON header match.
- **Numerical (float64 FFT):** all `S6` values, the per-d minima, and the ratios.
  A float64 rounding tolerance of ~1e-12 is expected; no interval/rigorous error bound
  is claimed here.
- **Not proved / not claimed:** no all-d theorem, no monotonicity in d (note d=6 dips to
  0.4854), no obstruction to flat-spectrum codes beyond these five records, and no
  Θ(C₇) bound. The comparison with (3/7)^d is only the gate's local-conditioning
  baseline; beating it at finite d is necessary, not sufficient, for an all-d mechanism.

## Killed / negative observations

Nothing was killed. Negative caution: the values are non-monotone in d (d5 > d4 > d6,
d7 rebounds), so no "S6 grows with d" or asymptotic scaling claim should be read into
the table; the gate only requires strict finite-d dominance of `(3/7)^d`.

## Prior-art search (queries recorded)

Closest closed buckets: **12** (U²/L⁴ additive energy), **21** (weighted g-Parseval L2
water-filling), **17** (single-kernel L^{2q} Hölder / codim-1 Bohr). This candidate is a
finite-level diagnostic on stored codes, not a relaxation or multiplicative bound:
- Bucket 12 truncates at the fourth moment; its Cauchy–Schwarz bound is vacuous at `(3/7)^d`.
- Bucket 17 is blind to flat `B_{≥1}` spectra; Bucket 21 is a bound-only weighted L2 relaxation.
- The unweighted L6 moment weights heavy Bohr modes by `|xhat|^4` relative to L4 energy.

FTS queries run read-only against `memory/ARCHIVE_INDEX.sqlite` (recorded with hit counts
and top hits in `prior_art_searches.json`; `scripts/archive_search.py` hardcodes
`/home/callard/shannon` and failed before querying on this macOS host):
`sixth Fourier moment` (2), `L6 norm Fourier independent set` (0),
`reverse hypercontractivity` (62), `additive energy independent set Fourier` (78),
`Bohr heavy modes spectrum` (8), `"sixth moment"` (7), `"sixth power"` (1),
`"L6" AND "Fourier"` (3), `"reverse hypercontractivity" AND "Fourier"` (13).
Closest hit: `research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md`
F17-C2 "Non-junta sixth-moment bound" — a different normalized p=6 density moment
(`m_6/(15 m_2^3)`) conjecture about 1-point field laws, not this Fourier indicator
moment. Stage 26 `verify_product_moments.py` computes a Gaussian sixth-moment comparator
for linear codes, also distinct.

## Inputs, parameters, re-run

Inputs (relative to repo root, resolved by walking up to `lakefile.toml`):
`research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`,
`.../seed_d5_367.txt`, `.../seed_d6_1109.txt`, `.../seed_d7_3686.txt`, and
`research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`.
Parameters: coordinates mod 7; `numpy.fft.fftn` unnormalised DFT; float64; principal
mode zeroed before moment sum; `M` from record table checked against file.

```
# candidate (prints only the Species-1 JSON object)
cd runs/round1/pod3_globald/candidates_lead/P3-SIXTH-MOMENT
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py

# worker evidence (exact independence audit + S4/S6 diagnostics)
cd runs/round1/pod3_globald/workers_lead/p3-w09
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

# shared gate (from pod3_globald)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-SIXTH-MOMENT
```

## Smallest falsifier

Recompute `S6` from the five stored seeds; any deviation beyond 1e-9 float64 rounding,
any stored code with `adjacent_pairs != 0`, or any d=5,6,7 minimum not strictly above
`(3/7)^d` refutes the recorded values/gate. The d=7 minimum is attained by M=3686
(1.2264699763712044), not M=3670 (2.934606081200039).
