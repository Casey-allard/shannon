# lq-p2-w09 — Continuous-torus non-lattice packing search in d=5 (soft-cube relaxation + exact rational snapping)

**Agent:** `lq-p2-w09`  **Pod:** `pod2_torus_highd`  **Tree:** `tree-cf3b9aaf4be9b9c1`  **Task:** `task-23` / `lq-pod2`
**Status:** `computer-assisted (exact arithmetic)` for the exact verified witness; the M>=368 search is a **numerical negative result** (no feasible M>=368 found).

## Headline result

| item | value |
|---|---|
| **Best exact verified M** | **367** in d=5 (mapped seed `x -> x/2`, baseline; NOT a record) |
| exact cyclic L_inf minimum | `1` (exact `Fraction`), `L = 2` common-denominator scaling |
| root | `367^(1/5) = 3.257865966783516 < baseline 3.2588407547461085` (beats: `false`) |
| witness file | `witnesses/torus_d5_M367_seed.json` |
| witness sha256 | `bf039094651e28adc0a100d326990cc6d4ef78413eaa22db26dc1fd958cd5bb1` |
| **M>=368 feasible?** | **No** — no exact or numerical feasible M>=368 configuration found |
| best numerical minsep at M=368 | **0.747080** original units (scaled `0.213452`), margin `-0.252920` (needs >= 1) |
| best relaxed M=368 | minsep `0.72320` original (scaled `0.206629`), margin `-0.27680` |

### Exact verification (captured)
Both the lead-owned tool and the campaign-root verifier accept the M=367 witness:

```bash
# from campaign root:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod2_torus_highd/tools/pod2_exact.py \
  runs/round1/pod2_torus_highd/agents/lq-p2-w09/witnesses/torus_d5_M367_seed.json \
  > .../verify_pod2_exact_output.json
# exit 0: "ok": true, "min_sep": "1", "L": 2, "n": 367,
#         check_bound: beats_certified_baseline=false, root_float=3.257865966783516

CUDA_VISIBLE_DEVICES="" ... /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness \
  runs/round1/pod2_torus_highd/agents/lq-p2-w09/witnesses/torus_d5_M367_seed.json \
  > .../verify_campaign_output.json
# exit 0: accepted=true, status="verified", pairs_checked=67161, 1 passed / 0 failed,
#         exact_bound_certificate: beats_certified_baseline=false,
#         minimal_integer_M_to_beat_baseline=368
```

Captured outputs: `verify_pod2_exact_output.json`, `verify_campaign_output.json` (stderr files empty).

## Structural context (important)

The continuous-torus packing number has **no advantage** over the discrete one:
any valid packing in `(R/(7/2)Z)^d` maps injectively to a zero-conflict `Z_7^d` code of the
same cardinality by half-grid rounding, `floor(2x) mod 7` (checked in this session; the same
floor-snap argument is prior art in `p4_w19`; the rounded variant `floor(2x+1/2) mod 7` was
supplied independently by `w13`/lead). Hence `M_torus(d) = alpha(C7^{boxtimes d})`, and a
certified M>=368 torus witness would automatically be a genuine new discrete d=5 record via
rounding. Conversely no continuous M>=368 exists unless a Z7^5 independent set of size >=368
exists. Our search therefore acted as a continuous heuristic for that discrete record.

Why the mapped 367 seed cannot simply be inflated/inserted into:
* pair-distance histogram (original units): `d=1.0`: 12546 pairs (18.68%), `d=1.5`: 54615 pairs (81.32%) — no other distances;
* first-order jam LP (`analyze_seed.py`): with global translation removed, max uniform margin `t = 0` (`v = 0`) over all 12546 tight pairs => infinitesimally jammed (matches prior `p4_w19` exact directed contact-cycle local jamming certificates);
* covering radius of the mapped seed: sampled `0.74708` original units (scaled `0.213452`) from 100k uniform samples, refined local ascent `0.73943`; well below the insertion requirement `1`, so a 368th point cannot be added without global rearrangement;
* radius inflation of M=367 from the seed stalls immediately (`exp_inflate.py`: minsep drops to `0.97559` orig at first `r+0.002` step with `E=1.8e-2`; best 0.97559).

## What was searched (all numerical, none feasible at M>=368)

1. **Mapped seed baseline** (exact): 367 points `x/2`, verified minsep 1, `run_seed.py`, `logs_seed.txt`.
2. **Radius inflation of M=367** (`exp_inflate.py`): L-BFGS-B on soft-cube penalty `E = sum_{i<j} max(0, r - d_soft)^2` (softmax over coordinates, tau in {None, 0.01}), r = 2/7 + 0.002. Stalled; best minsep `0.27874` scaled (0.97559 orig) with residual energy. `log_exp_inflate.txt`, checkpoints `ckpt_inflate_*.npy`.
3. **Random-start M=368** (`exp_random.py --M 368 --seed 0 --schedule std --tag pilot`): tau schedule 0.03 -> 0.01 -> 0.004 -> 0.0015, r = 2/7. Stage0 minsep `0.206629` scaled = `0.72320` orig (E=6.84e-1); stage1 `0.205709`; run was stopped after ~4 min under heavy machine load (load avg ~150-250). `log_exp_random_368_pilot.txt`, `out_pilot_368.txt`. This is the best **relaxed** M=368 margin found.
4. **M=368 seed+hole candidate** (`covering.py`): mapped 367 seed + best sampled hole point gives minsep `0.747080` orig = best numerical minsep at M=368 overall (not relaxed further). `log_covering.txt`, `cover_top_candidates.npy`, `cover_best_point.npy`.
5. **Optimizer diagnostics** (`diag_opt.py`, `diag_maximin.py`): 3^5 grid (243) + 5 random points, M=248: cutoff-penalty L-BFGS converged to a poor local min (minsep 0.25 scaled = 0.875 orig, E=2.55e-2, ~14 s); M=273 from grid+30 got 0.23809 scaled (0.8333 orig). Maximin (softmin) objective gradient finite-difference checked to 2.7e-10; on M=248 reached only minsep 0.1248 scaled (0.4369 orig) in the tested beta schedule. `log_diag_opt.txt`, `log_diag_maximin.txt`.
6. **Rational torus-lattice search** (`lattice_search.py`): integer 5x5 matrices A, lattice `A^{-1}Z^5`, M = |det A| in [340,402]; random `[-4,4]`/`3I+noise` samples (~1000 tries) gave no valid lattice (best sampled min cyclic L_inf ratio `m/D = 0.22556`, orig minsep `0.78947 < 1`). `lattice_search_log.txt`, `out_lattice_11.txt`, `lattice_search_result_s*.json`. (Lattices are a subset of continuous packings, hence also bounded by `alpha(C7^5)`.)

## Numerical machinery (floats only for discovery; exact verification separate)

* `torus_pack.py`: scaled unit-torus coordinates `y = x/L in [0,1)^d`, `L=3.5`; cyclic `L_inf`; `pair_energy_grad` (cutoff quadratic penalty with softmax-over-coordinates temperature tau or hard max) and `maximin_energy_grad` (soft-min of pairwise distances). Finite-difference gradient errors: `<= 1.8e-10` (cutoff, tau in {0.02,None}) and `<= 2.7e-10` (maximin).
* `fast_relax.py`: L-BFGS-B with restarts on scaled objective (`scale = M^2/16`), Adam variant, radius inflation loop.
* `run_seed.py` also checks the gradient and the exact witness (best exact verified M=367).
* Exact rational snapping: for any float configuration with true minsep `>= 1+eps`, rounding each coordinate `x` in original units to `p/q` with `1/q < eps` (e.g. `q=1000`, `eps=0.003`) preserves cyclic `L_inf >= 1` (rounding changes each coordinate by `<= 1/(2q)`, hence each pairwise cyclic distance by `<= 1/q`); then certify with `pod2_exact.verify_torus` on `Fraction` strings. **No float configuration reached `minsep >= 1` at M>=368, so no snapping step was applicable / no exact M>=368 witness exists from this search.**

## Files

| file | purpose |
|---|---|
| `submission.json` | machine-readable submission (status, witness sha, evidence pointers) |
| `README.md` | this report |
| `witnesses/torus_d5_M367_seed.json` | exact rational continuous-torus witness, M=367, sha256 `bf0390...cd5bb1` |
| `verify_pod2_exact_output.json`, `verify_campaign_output.json` | captured exact verifier outputs (both exit 0) |
| `torus_pack.py`, `fast_relax.py` | numerical core + relaxation routines |
| `run_seed.py`, `exp_inflate.py`, `exp_random.py`, `covering.py`, `analyze_seed.py`, `lattice_search.py`, `diag_opt.py`, `diag_maximin.py` | experiment scripts |
| `logs_seed.txt`, `log_exp_inflate.txt`, `log_exp_random_368_pilot.txt`, `log_covering.txt`, `log_analyze_seed.txt`, `log_jam_fixed.txt`, `log_diag_opt.txt`, `log_diag_maximin.txt`, `out_lattice_11.txt`, `lattice_search_log.txt`, `out_pilot_368.txt` | captured outputs |
| `ckpt_inflate_*.npy`, `cover_top_candidates.npy`, `cover_best_point.npy`, `lattice_search_result_s3.json` | small checkpoints / raw candidate data |

No `__pycache__`, no `.pyc`, no binaries, no large temps. All runs used
`CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, and
`PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`.

## Honest conclusion

* Best **exact verified** M: **367** (baseline mapped seed, minsep exactly 1, verified by both `pod2_exact.verify_torus` and `checks/verify_lower_and_quantum.py`). It does **not** beat the certified baseline.
* No feasible M>=368 packing was found. Best numerical min cyclic L_inf at M=368: `0.747080` (seed + best hole point; margin `-0.252920`), best relaxed random-start M=368: `0.72320` (margin `-0.27680`).
* Continuous torus offers no cardinality advantage over `Z_7^d` (half-grid rounding); any M>=368 torus witness would imply a d=5 discrete record of the same size.
