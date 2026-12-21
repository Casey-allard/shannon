# lq-p1-w23 — exp143/exp144 provenance audit + Lovász-field variance machinery (d=5, d=6)

**Agent:** `lq-p1-w23` (direct worker, Pod 1 `pod1_lower_records`, not a lead)
**Status:** `numerical` / exact negative evidence — **no lower-bound record improvement found**.
**Best verified M (this agent):** d=5 **M=367** (seed, exact 0-conflict, rate 3.2578659668);
d=6 **M=1118** (seed, exact 0-conflict, rate 3.2216149646). Both are the starting seeds and were
re-verified by two independent exact methods; neither beats the certified baseline
(3.2588407547461085). Thresholds to beat: **d5 ≥ 368**, **d6 ≥ 1198** (d6 ≥ 1119 would only be an
intermediate integer record, still below the certified baseline).

No `witness_*.json` is emitted, because no 0-conflict set larger than the seeds was found.
Exploratory same-size configurations are saved as `config_*.json` and are **NOT** record witnesses.

---

## 1. Provenance audit: exp143 / exp144 and prior Lovász-field material

Captured by `provenance_search.py` → `provenance_output.json`, `provenance_output.txt`.

- **exp143 and exp144 do NOT exist in this checkout.** No file anywhere matches `*exp14*`;
  the only textual occurrences of `exp143`/`exp144` in the scanned tree are the four references
  inside the current prompt itself, `COMMON_BRIEF.md` line 103 (which merely says the prompt
  cites exp143–exp144). The prior experiment ledger stops at **exp133**:
  `MASTER_OBSTRUCTION_MAP_2026-12-20.md` covers `exp79`–`exp133`; the largest exp number in the
  filesystem scan is 133 outside the prompt (144 counting the prompt's own `exp143`/`exp144`), and
  no exp numbers 134–142 or ≥145 occur.
- **SQLite archive index** (`memory/ARCHIVE_INDEX.sqlite`, 7,318 files / 140,719 chunks):
  opened read-only (`mode=ro`). Max exp number in indexed chunks = **133**; FTS queries for
  `exp143`, `exp144`, `exp142`, `exp145`, `exp141` return **0 hits**; `LIKE '%exp143%'/'%exp144%'`
  on chunks returns **0 rows**. (The index snapshot predates the current campaign.)
- **Tooling note:** `scripts/archive_search.py` hardcodes `REPO_ROOT=/home/callard/shannon` and
  attempts to `mkdir` that path for its lock; it crashes in this macOS checkout and would write
  outside the allowed directory. The same FTS5 database was therefore queried directly in
  read-only URI mode from my own script. No packages installed, no git.
- **Prior Lovász-field / variance material that DOES exist (read-only provenance, not copied):**
  - `research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE1_BLACKBOARD.md`
    (§Blueprint U-B2b): defines the Lovász potential field
    `Φ_I(x) = Σ_{y∈I} u_1^{wt(x−y)}` with `u_1 = 1/(2cos(π/7))`, its three Galois conjugates
    (σ2 = +2.246980, σ3 = −0.801938), the identity `Σ_x 1_I(x) Φ_I(x) = |I|`, and records U-B2b as
    retired/permanently killed.
  - `research/05_exact_theta_stages/stage26_theta_c7/synth/audit_cycle1_blackboard_gates.py`
    (exact `Φ_I^{(σ_i)}(x) = Σ_{y∈I} σ_i^{wt(x−y)} 1[x−y∈{−1,0,1}^d]`) and
    `.../dual/probe_u_b2_and_b1b.py`.
  - `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/fourier/probe_field.py`:
    explicit kernel `Phi_1(0)=1, Phi_1(±1)=c1`, evaluated as
    `ifftn(fftn(1_I) · khat^{⊗d})`; also `gen1_proposal.md`, `gen1/oracle/probe_fourier_field.py`,
    `gen13/`, `gen16/` Fourier-field verifiers; `c7_frontier_v2/seminar2/wave_harmonics_pos1.md`
    (local-field gap theorem UB-A); `c7_new_math/cycle19/sift/verify_cycle19_sift.py`.
  - Old 2026-12-20 tournament Round-2 brief (`runs/round2_agy/ROUND2_AGY_BRIEF.md` line 18):
    New Exclusion 3 — *"Single-vertex P_3^{⊠d} local Lovász-field Φ_I(x) has no variance floor:
    min|Φ−1| ≤ 3.24e−7 by d=10"*; roster entry `r2_p4_w26` in `roster_round2_agy.json`
    ("Verify P_3^d local Lovasz-field Phi_I(x) variance collapse"). That exclusion is closed for
    upper-bound proposals (`COMMON_BRIEF.md` rule 1) and is **not** revived here: this work is a
    constructive lower-bound independent-set search in Z_7^d, with no upper-bound spectral claim.
- **Conclusion:** the prompt's exp143/exp144 citation is dangling in this checkout. The observable
  was reconstructed from first principles / the prior definitions above.

## 2. Reconstructed Lovász field (inspectable, direct + FFT + exact)

Definition implemented (`lovasz_field.py`):

```
c1 = 1/(2 cos(pi/7)) = 0.5549581320873712...   (root of t^3 - 2 t^2 - t + 1)
K_1(0)=1, K_1(±1)=c1, K_1(z)=0 otherwise on Z_7    (support {-1,0,1})
Φ_I(x) = (1_I * K_1^{⊗d})(x) = Σ_{y∈I, x−y∈{-1,0,1}^d} c1^{wt_H(x−y)}
N_I(x) = (1_I * 1_{{-1,0,1}}^{⊗d})(x) = #{y∈I : x−y∈{-1,0,1}^d}   (bare occupancy)
```

Note on the prompt wording: the kernel is supported on `{-1,0,1}` and weighted by `c1^{wt}`;
with a literal 0/1 indicator `c1` would not enter `Φ`. This matches the archived
`probe_field.py` and the Stage-26 definition. Both the weighted field `Φ_I` and the unweighted
bare occupancy `N_I` are computed and reported. Key exact facts used:
`∀y∈I: Φ_I(y)=1` and `N_I(y)=1`; `N_I(x)=0 ⇔ Φ_I(x)=0 ⇔ x` is directly insertable;
mean `E_x[Φ_I] = M(1+2c1)^d/7^d = M/θ(C7)^d`.

Evaluation and cross-checks implemented:
- **Direct** convolution via the `3^d` offsets (shell counts `c_k(x)`, `k=0..d`).
- **Fourier/FFT** `ifftn(fftn(1_I) · khat^{⊗d})` (independent code path).
- **Exact algebraic arithmetic**: using `c1^3 = 2c1^2 + c1 − 1`, every `Φ_I(x)` is an integer
  triple `(a,b,c)` meaning `a + b·c1 + c·c1^2`; exact zero iff triple `(0,0,0)`. The threshold
  `Φ<0.7` is decided exactly by rational-interval arithmetic on `c1` (`compare_triple_to_rational`).
- Cross-check residuals on seeds: FFT vs direct max abs diff `1.33e-15` (both d5, d6); exact triple
  evaluation vs direct float max abs diff `4.44e-15` (d5), `1.60e-14` (d6). Incremental fields in
  `search_engine.py` agree with a fresh direct evaluation to `2.2e-16`/`4.4e-16`.

### Exact void statistics of the seeds (`seed_stats_output.json`)

| quantity | d=5, M=367 | d=6, M=1118 |
|---|---:|---:|
| exact 0-conflict (both verifier methods) | yes | yes |
| mean Φ = M/θ^d | 0.9130655636 | 0.8383876703 |
| Var(Φ) | 0.0095479393 | 0.0180609204 |
| **global min Φ** | **0.2235533972** | **0.0948507739** |
| global max Φ | 1.2657659628 | 1.3184041711 |
| sites with **Φ = 0** (directly insertable) | **0** | **0** |
| sites with **Φ < 0.7** (exact classification) | **512** | **18,249** |
| sites with Φ = 1 (exactly the points of I) | 367 | 1118 |
| Sites with bare occupancy N_I = 0 | 0 | 0 |
| Sites with N_I ≤ 1 (points + exclusive alternatives) | 374 (367+7) | 1337 (1118+219) |
| FFT vs direct max abs diff | 1.33e-15 | 1.33e-15 |

Clarification of an earlier verbal shorthand: **"min = 1" holds only at points `y∈I` (Φ_I(y)=1),
not globally.** The global minima are 0.223553 (d5) and 0.094851 (d6), and there are 512 / 18,249
deep-void sites with `Φ<0.7`; however there is **no** site with `Φ=0`, so no direct void insertion
is possible into either seed. Bare-occupancy histograms: d5 `{1:374,2:231,3:1504,4:3122,5:3681,6:3887,7:2787,8:948,9:205,10:68}`;
d6 `{1:1337,2:1524,3:4713,4:9873,5:15307,6:19023,7:20202,8:16927,9:12462,10:7982,11:4568,12:2161,13:961,14:399,15:127,16:55,17:23,18:5}`.

## 3. Void-insertion and augmenting-set attacks

`augment_probe.py` → `augment_probe_output.json` (bounded exact search on seeds; `search_engine.py`):

- Direct void insertion: 0 insertable sites (Φ=0) in both seeds → no direct insertion.
- Exclusive relocation candidates (sites x∉I with N_I(x)=1, conflicting with exactly one y∈I):
  d5 has 7 alternative sites (7 points, max 1 alternative per point); d6 has 219 alternatives
  (214 points, max 2 per point).
- **r=1 (1-for-2) and r=2 (2-for-3) augmenting sets: none found.**
  - d5: 7 singletons, 231 c=2 candidates, 227 pair keys, 0 pools with ≥3 candidates;
  - d6: 219 singletons, 1,524 c=2 candidates, 1,371 pair keys, 1,158 pools tried for a compatible
    triple, 0 found.
- No r=3 candidate keys were enumerated (probe capped at r≤2).

## 4. Variance-minimization / void-seeking relocation coordinate descent

`variance_search.py` → `variance_search_output.json` (trajectories), plus same-size exploratory
configurations `config_d*_M*_*.json`. Move set: relocate `y∈I` to a site `x∉I` conflicting with
exactly one point of I (preserves M and independence); objective variants `var` (minimise Var(Φ))
and `void` (maximise #{Φ<0.7}); deterministic best-improvement coordinate descent, bounded to 80
accepted moves / 35 s per run (d6 var stopped by the time budget at 52 moves; all others converged
to a local optimum where no improving relocation exists).

| seed | objective | accepted moves | Var before → after | min Φ before → after | #(Φ<0.7) before → after | exclusive alts | Φ=0 sites | aug (r≤2) found |
|---|---|---:|---|---|---|---:|---:|---:|
| d5 M=367 | var | 2 | 0.00954794 → 0.00911720 | 0.22355 → 0.17092 | 512 → 475 | 7 → 6 | 0 | 0 |
| d5 M=367 | void | 5 | 0.00954794 → 0.0101333 | 0.22355 → 0.094851 | 512 → 579 | 7 → 12 | 0 | 0 |
| d6 M=1118 | var | 52 (time-budget) | 0.0180609 → 0.0153944 | 0.094851 → 0.18970 | 18249 → 15654 | 219 → 230 | 0 | 0 |
| d6 M=1118 | void | 77 | 0.0180609 → 0.0212453 | 0.094851 → 0.17092 | 18249 → 21637 | 219 → 240 | 0 | 0 |

All four final configurations are exactly 0-conflict same-size sets (verified by both methods in
`verify_configs_output.json`) and are **NOT** records (M unchanged). Incremental field consistency
≤4.4e-16. Re-running the r≤2 augmenting probe on each final configuration also found 0 augmenting
sets, and every final configuration still has 0 sites with Φ=0.

**Negative evidence summary.** On both seeds: no insertable void exists; no 1-for-2 or 2-for-3
augmenting set exists; variance-minimization and void-seeking relocation descent (from the seeds,
bounded) never created an insertable site or augmenting set, and M never increased. The search is
heuristic/local and bounded, so this is exact negative evidence for the tested neighborhoods, not
a proof that α(C7^{⊠5})≤367 or α(C7^{⊠6})≤1118. Best verified M therefore remains 367 (d5) and
1118 (d6).

## 5. Exact verifier and hashes

`verify_discrete.py` implements two independent exact checks and ran on both seeds
(`verify_seeds_output.json`):
- Method 1 — **big-integer bitmask**: I encoded as a `7^d`-bit Python int (base-7 flat order);
  cyclic coordinate shifts by ±1 build every shifted copy I+z for z∈{−1,0,1}^d (242 shifts d5,
  728 d6); independent iff `B & shift_z(B) == 0` for all z≠0. Both pass (0 nonzero intersections).
- Method 2 — **direct cyclic Chebyshev pairwise**: for every pair, min cyclic coordinate distance;
  all pairs have some coordinate ≥2. Pairs checked 67,161 (d5), 624,403 (d6); 0 conflicts.
- SHA-256: d5 seed `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`
  (matches README prefix `d10f43a2b03eb020`); d6 seed
  `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` (matches README prefix `44dc88356a469f9d`).
- Exact Fraction comparison `M > Fraction("3.2588407547461085")**d`: **False** for 367^5 and
  1118^6; minimal integer M to beat baseline: 368 (d5), 1198 (d6).

## 6. Files (all inside this agent directory)

Scripts: `provenance_search.py`, `lovasz_field.py` (module), `seed_stats.py`, `search_engine.py`
(module), `augment_probe.py`, `variance_search.py`, `verify_discrete.py`.
Outputs/evidence: `provenance_output.json`, `provenance_output.txt`, `provenance_run.log`,
`seed_stats_output.json`, `seed_stats_run.log`, `augment_probe_output.json`,
`augment_probe_run.log`, `variance_search_output.json`, `variance_search_run.log`,
`verify_seeds_output.json`, `verify_configs_output.json`,
`config_d5_M367_var.json`, `config_d5_M367_void.json`, `config_d6_M1118_var.json`,
`config_d6_M1118_void.json`, `submission.json`, `README.md`.
No witness_*.json (no verified improvement). All Python invocations used
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; TMPDIR=/tmp; no `__pycache__`/`.pyc`.

## 7. Falsifier

- Run `verify_discrete.py` on any claimed new witness JSON/TXT: it must pass both exact methods and
  satisfy `Fraction(M) > Fraction("3.2588407547461085")**d` (for a certified-beating claim).
- The provenance conclusion is falsified if any file outside this directory contains an experiment
  `exp143`/`exp144` (search `provenance_search.py`: 0 hits beyond the prompt itself), or if the
  index snapshot is refreshed to reveal them.
- The negative search evidence is falsified by exhibiting an insertable site (Φ=0)/augmenting set
  in the seeds, or a relocation path to a larger 0-conflict set. The reported seed statistics are
  exactly reproducible from `seed_stats.py`.

## 8. Closed-bucket check

Closest buckets: 18 (multi-mode Bohr / Fourier-flattening SA on record codes), 35 (Kelley–Meka /
autocorrelation energy diagnostics). Not closed: this is a constructive discrete lower-bound
record search on Z_7^d using the physical-space Lovász field, not an upper-bound spectral point;
it does not revive the closed single-vertex P_3^{⊠d} local-field variance floor (prior occurrences
are cited only as read-only provenance), and makes no claim to move the upper bound.
