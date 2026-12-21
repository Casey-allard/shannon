# qd-p3-w14 — d=7 non-K5 twisted-phase (k0 != 0) BP/WP decimation & twisted gluing

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Pod:** `pod3_lower_bound`, Part B seat 3/12 (`seat = "nonK5"`)
- **Agent / timeline parent:** `qd-p3-w14` under `qd-pod3`
- **Write scope:** this directory only. No git, no installs, no new agents, no
  protected/other-pod writes. All Python runs used `CUDA_VISIBLE_DEVICES=""` and
  pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (`-B`,
  `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=$PWD/scratch`). No `__pycache__`/binaries
  remain. `scratch/` is empty.

## Honest status: **negative / no new record**

**No baseline-beating witness (M >= 3904) and no d=7 record above M=3686 was
produced by this seat.** Best verified d=7 witness held here is the read-only
prior seed **M=3686** (root `3.2322720320894334`), 218 short of the d=7
baseline threshold 3904. It is **not** a new record; it was re-materialized in
this directory as `witness_best_d7_M3686.json` and accepted by the pinned
verifier (0 conflicts, `beats_certified_baseline=false`).

Exact baseline arithmetic: `3686 * 10^(16*7) < 32588407547461085^7`;
`3686^(1/7) = 3.2322720320894334 < B = 3.2588407547461085`;
`3904^(1/7) = 3.258913474021 > B`. Integer threshold d7 = 3904, shortfall 218.

### Constraint convention (important, stated explicitly)

The exact constraint checked by `checks/verify_lower_and_quantum.py` (and by
`z7engine.py`, independently) is the strong-product independence condition:
two distinct points `x,y in Z_7^7` conflict iff their cyclic coordinatewise
differences are all <= 1 (`x - y in {-1,0,1}^7 mod 7`). Equivalently every
translate of the `2^7`-vertex clique `{b,b+1}^7` carries at most one selected
vertex. "At most one point in every closed `3^7` box `N[z]`" is **not** the
same constraint (a `3^7` box has L-infinity diameter 2 and is not a clique);
it would exclude the verified M=3686 seed. The BP/WP machinery below therefore
uses pairwise hard-core exclusion (exact 3-tap lattice convolution over the
conflict shell), matching the verifier and the campaign target 3904.

## Inputs (copied read-only into `inputs/`, hashes in `inputs/input_hashes.json`)

| input | d | M | sha256 |
|---|---:|---:|---|
| prior `seeds/d7_M3686.txt` | 7 | 3686 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |
| prior `seeds/d4_M108.txt` | 4 | 108 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| prior `seeds/d5_M367.txt` | 5 | 367 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| sibling `qd-p3-w19/input_d3_M33.json` | 3 | 33 | `80106c1907a4addb437a0161cb64f4dc44ebf5a97c35b9e12269011565dac428` |
| sibling `qd-p3-w22/witness_d2_M10.json` | 2 | 10 | `811ac0511073bba423e7898aa9a58748f785162952e47d62ebdc6efc644c50f5` |

Prior state read (read-only): campaign `COMMON_BRIEF.md`, `TARGETS.md`,
`PRIOR_STATE.md`, `CERTIFICATE_FORMAT.md`; prior campaign
`2026-12-21_144agent-lower-and-quantum-breakthrough` pod3 round1/round2 reports
and d7 seeds; prior tournament `p4-w05`/`p4-w10` d7 notes; prior
`2026-12-19_f-entropy-dual-and-bragg7-5d/README.md`. No outputs of the new
pods 1,2,4,5,6 were read.

## Exact commands

Run from this directory (`<w14>`):

```text
# 1. twisted-phase k0!=0 global BP / complex-Bloch / WP decimation suite (~6 min)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD/scratch \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_bp_twisted.py
# -> outputs/bp_results.json, outputs/bp_run.log, outputs/bp_best_points.npy

# 2. Gao gadget profile probe d=1..5 + d=7 binary-product size table
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD/scratch \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_probe.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD/scratch \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_combine.py
# -> outputs/gao_probe_results.json, outputs/gao_pair_combos.json, logs

# 3. twisted heterogeneous gluing (d4xd3, d5xd2) + domain walls on seed (~4 min)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD/scratch \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_heterogeneous.py
# -> outputs/heterogeneous_results.json, outputs/heterogeneous_run.log

# 4. materialize best witness + exact integer baseline arithmetic
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD/scratch \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error materialize_best.py
# -> witness_best_d7_M3686.json, outputs/best_witness_meta.json

# 5. pinned verifier (run from campaign root)
cd <campaign root>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w14/witness_best_d7_M3686.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w14/outputs/verifier_report_best.json
# exit 0; accepted=true; status=verified; all checks ok; 0 conflicts; beats_baseline=false

# 6. seeded full-space d7 LNS / releases (run_seed_lns.py) was launched but
#    terminated at the Round-1 wrap-up directive before completing its 900-step
#    schedule; captured partial log is outputs/seed_lns_run.log.
```

## Results

### 1. Twisted-phase `k0 != 0` global BP / WP decimation on Z_7^7

`bp7.py` implements the mean-field hard-core BP on the full 7-dimensional
toroidal grid (`shape (7,)*7`, 823,543 vertices): directional log-fields
`h_v = log z + eps*tilt_v - sum_{u in N(v)} sigma(h_u)`, sums over the
`3^7-1` conflict shell evaluated exactly by separable 3-tap cyclic box
convolutions, with `sigma(h)=1/(1+e^-h)`. Three twist schemes:

- **real tilted BP**: `tilt_v = sum_{j: k0_j != 0} cos(2*pi*k0_j*v_j/7 + phi_j)`;
- **complex Bloch BP**: complex fields initialized with
  `h_v(0) = log z + eps*exp(i*(2*pi/7) k0.v)` (+ small complex noise);
- **Warning Propagation**: `w_v(t+1)=1[allowed and sum_{u in N(v)} w_u(t)==0]`
  seeded by the twisted-phase pattern.

Decimation fixes the most confident allowed vertices, forbids their closed
neighbourhood `N[v]=v+{-1,0,1}^7`, re-runs message passing on the residual
allowed set (for `real`/`complex`/`wp`), and finishes greedily. k0=0 uniform is
the Bragg-locked control. Every emitted set was exact-checked by
`z7engine.Packing.conflicts()` (independent bucket + cyclic-Chebyshev test):
all 13 configurations emitted 0-conflict sets.

| config (from `outputs/bp_results.json`) | scheme | k0 | M | conflicts |
|---|---|---|---:|---:|
| bragg_k0_0_control | real | (0,0,0,0,0,0,0) | 2192 | 0 |
| real_k0_0000013_e1 | real | (0,0,0,0,0,1,3) | 2193 | 0 |
| real_k0_0000010_e1 | real | (0,0,0,0,0,1,0) | 2198 | 0 |
| real_k0_1111111_e1 | real | (1,1,1,1,1,1,1) | 2187 | 0 |
| real_k0_0000021_e1 | real | (0,0,0,0,0,2,1) | 2192 | 0 |
| real_k0_1234561_e15 | real | (1,2,3,4,5,6,1) | 2188 | 0 |
| wp_k0_0000013 | WP | (0,0,0,0,0,1,3) | 2278 | 0 |
| wp_k0_1111111 | WP | (1,1,1,1,1,1,1) | 2259 | 0 |
| **complex_k0_0000013** | **complex** | **(0,0,0,0,0,1,3)** | **2438** | **0** |
| static_k0_0000013 | static real | (0,0,0,0,0,1,3) | 2187 | 0 |
| static_k0_1111111 | static real | (1,1,1,1,1,1,1) | 2187 | 0 |
| static_k0_1234561 | static real | (1,2,3,4,5,6,1) | 2187 | 0 |
| static_bragg_k0_0 | static real | (0,0,0,0,0,0,0) | 2201 | 0 |

Best twisted-phase BP/WP decimation: **M=2438** (complex k0=(0,0,0,0,0,1,3)).
This is far below the prior record 3686 and below the baseline target 3904.
Honest conclusion: on this dense (`degree 2186`) toroidal graph the mean-field
BP/WP decimation basin found here is much weaker than the structured record
code; nonzero phase tilt did not create a competitive basin. It did, however,
slightly beat the from-scratch random greedy control (2027-2032) and the
static-guidance decimation (2187-2201), with the complex Bloch scheme strongest.

### 2. Twisted heterogeneous constructions

`run_heterogeneous.py` (all exact-checked by the incremental engine):

- **d4 M108 gadget stacked with d3 M33 twisted block**, translation phases
  `phi(a) in Z7^3` per d4-word, 5 phase assignments (constant 0, constant
  (1,2,3), linear phase wall, 2 random): every one gives base 3564 = 108*33,
  0 free vertices before hole fill, 0 added, 0 conflicts. Product = 3564 <
  3686. (Since distinct points of an independent d4 code are never adjacent,
  all fiber phases are admissible; they did not open any hole here.)
- **d5 M367 stacked with d2 M10 twisted block**, 15 phase assignments
  (constant, linear wall, 12 random) `phi(a) in Z7^2`: every one gives
  base 3670 = 367*10, 0 free vertices, 0 conflicts. Best 3670 < 3686.
- **Piecewise-lattice domain walls on the M3686 seed**: 147 trials
  (7 coordinates x 7 slab starts {a,a+1} x 3 translation shifts sampled from
  `{-1,0,1}^7` or Z7^7; shift slab, greedy repair/refill): max trial size
  3649; no trial improved the seed. Best remains **3686** (seed).

### 3. Gao binary-product profile probe (d=7 non-product gluing)

`gao_probe.py` extracts private pairs, valid partial transversal orientations
and profiles `(a,t,s,o,h,v)` for factors d1..d5 (d4 exhaustive over all
orientations/shifts; d5 sampled 700 states x 350 shifts, plus the exact
d5 profile `(367,4,367,349,9,9)` found by prior `lq-p3-w07`). With
`a12=(a1-t1)(a2-t2)+t1*s2+s1*t2` (`gao_combine.py`):

- best d7 Gao binary-product size over available factor pairs:
  **3674** (d2 x d5 with t=(1..3,4), s=(10..8,367)) and d5 x d2 **3674**
  (t=(4,1..3), s=(367,10..8)); d3 x d4 is smaller (max 3565 with t=(1,1),
  s=(33,108); the full table is in `outputs/gao_pair_combos.json`).
- d1 x d6 optimistic bound (using d1 exact profiles and d6 `a=1120`,
  t2=219 private pairs, s2<=1120): **3579**.
- Therefore no d7 Gao binary product from these factors reaches even the prior
  record 3686 (max 3674), let alone 3904. No materialization was needed.

Profiles (best `s` per selected pair count `t`):
d1: t1:3 t2:2; d2: t1:10 t2:9 t3:8 t4:6; d3: t1:33 t2:32 t3:31 t4:29;
d4: t1:108 t2:108 t3:107 t4:106 t5:104 t6:102;
d5 (sampled + w07 exact): t1:367 t2:366 t3:365 t4:367(w07) t5:362 t6:360 t7:358.

### 4. Full-space d7 LNS / releases (partial, wrapped up)

- Seed re-verified exactly by `z7engine`: M=3686, 0 conflict pairs, sha256
  `a03c2231...` (`outputs/seed_lns_run.log`).
- From-scratch random greedy controls (4 seeds): M = 2027, 2020, 2032, 2028
  (all 0 conflicts).
- The 900-step seeded LNS ruin-and-recreate + 49 layer releases + cell releases
  run was terminated at the Round-1 wrap-up directive; **no improvement was
  logged before termination** (the script writes `outputs/lns_best_points.npy`
  only on an improvement, and that file does not exist). `run_seed_lns.py` is
  runnable as-is if continued in Round 2. Partial log:
  `outputs/seed_lns_run.log`.

## Best witness & pinned verification

`witness_best_d7_M3686.json`: `kind=discrete_z7`, d=7, claimed_M=3686,
3686 explicit integer points in [0,6]^7, `witness_id`
`qd-p3-w14-d7-M3686-prior_seed_d7_M3686`, sha256
`a6994043b28d51470f67d22e9b8cdad14487a412578a9509cdd071d5e77ca90a`.

Pinned verifier result (`outputs/verifier_report_best.json`): `accepted=true`,
`status=verified`, `summary={checked:1, passed:1, failed:0,
accepted_as_certificate:1}`, both independent conflict methods pass
(`bigint_grid_shifted_union`, `direct_bucketed_cyclic_chebyshev`),
`beats_certified_baseline=false`, `minimal_integer_M_to_beat_baseline=3904`,
exit code 0, stderr empty.

Note: this witness is the prior M=3686 seed re-materialized for this seat's
report; it is **not** a new record and does **not** beat the certified baseline.

## Artifacts and hashes

| file | sha256 |
|---|---|
| `z7engine.py` | `db8690b57d3a8ed0edf32379e203f8360f3368f55ad31532f8c1c7d2616255fe` |
| `bp7.py` | `b2efe9a69a4f5c0f4dd20631975eb584acd7596725596710092cdfefe2937b69` |
| `run_bp_twisted.py` | `fbec22b58f058efb93d90ab68255d9105dffe10c810b6dde4e2bce3850b25352` |
| `run_seed_lns.py` | `b753616ccd5962d6b174d514acff74557b1afca9514f5e8e72c1f83e24e7b0b0` |
| `gao_probe.py` | `dc4a91f99ce509516623e96044b965f6244fdd1cb90177f625a0d76fced3d57f` |
| `gao_combine.py` | `7e9fbeedf8aaed767ef3e789f9b7f51c3333d4ac91685ee7005efaba711b990d` |
| `run_heterogeneous.py` | `d0910b785558468b0188b163df802a68245d4a5b78b123adf495a80b91648538` |
| `materialize_best.py` | `34f8c962102d085c13045858a8d19c95a2c219690f5d90bb356bf12a5e9d33df` |
| `witness_best_d7_M3686.json` | `a6994043b28d51470f67d22e9b8cdad14487a412578a9509cdd071d5e77ca90a` |
| `outputs/bp_results.json` | `cd74efc21f59571ef7d6657570a92ee1c15200f63641aa0db714ebf5b3d558d4` |
| `outputs/gao_probe_results.json` | `c378b93f804947591e030b08043dc636c7634b430b392372a8101740ebe36821` |
| `outputs/gao_pair_combos.json` | `cc9b204ff6005e749168669d20ae0b4fa0b69761fade51f8fc95357fe932f914` |
| `outputs/heterogeneous_results.json` | `b71dfb0ef5ea8706150a4ef1ea693a18f9d17b782ea43bcff04b35d224a6d0a3` |
| `outputs/seed_lns_run.log` | `895a566b7cf65fec4988a962fcbf7de99429030962f0dfb5a6b698c73e97183c` |
| `outputs/best_witness_meta.json` | `cdae62d90cba73cf2328c8dc94f924004c1aee74cad04e407c8fe4fe74e8ee4b` |
| `outputs/verifier_report_best.json` | `927866592dfbf5718a8ea48544d4b9fe7bc73f89aa255bd13a39efaf08ed715c` |

Also present: `outputs/bp_run.log`, `outputs/gao_probe.log`,
`outputs/gao_combine.log`, `outputs/heterogeneous_run.log`,
`outputs/materialize_best.log`, `outputs/verifier_stdout.txt`,
`outputs/verifier_stderr.txt`, `outputs/bp_best_points.npy`,
`outputs/heterogeneous_run.log`; `inputs/` with `input_hashes.json`.

## Kill-list / guardrail compliance

- No polishing of d=5 M367 / d=6 M1120 in the K5 Bragg frame.
- No pure/defected circulant or skew-circulant Bragg lattices in d=6..9.
- No unreduced CLARABEL lift, no git, no installs, no new agents, no writes
  outside this directory, pinned Python and `CUDA_VISIBLE_DEVICES=""` used
  throughout; no `__pycache__`/binaries left.
- What this seat genuinely broke vs prior state: nonzero wavevector `k0!=0`
  real/complex/WP global message passing with phase tilt from iteration 0
  (prior sites only had k0=0 or lattice/Toeplitz/phason families); the outcome
  is an honest negative (max 2438) and a quantitative Gao/gluing kill for d7.
