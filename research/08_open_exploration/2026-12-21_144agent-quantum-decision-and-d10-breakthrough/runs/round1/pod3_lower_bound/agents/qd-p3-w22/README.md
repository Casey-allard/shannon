# qd-p3-w22 — Part B non-K5 seat 11/12: d=8/d=9 twisted-lifted products from the d=4 M108 code

Tree `tree-a7e8c2de89848c9d`; task `qd-pod3`; shared task `task-37`.
Write scope: this directory only. Pinned env: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No git, no installs, no new agents. No protected path touched; no `__pycache__`/binaries.

## Headline result (honest negative: no baseline-beating witness, no new integer record)

All constructed witnesses are far below the certified baseline
`B = 32588407547461085/10^16 = 3.2588407547461085`. Exact thresholds: d8 >=12721
and d9 >=41455 are needed to beat B.

Own new materialized + pinned-verified witnesses:

| target | construction | d | M | root | beats B | witness (sha256) |
|---|---|---:|---:|---|---|---|
| d8 | Gao binary product d4 x d4 (t1=t2=2, full s=108 auxiliaries) | 8 | **11668** | 3.223847965319395 | false | `witness_d8_M11668_gao_d4xd4.json` (`84921fa74b5a85b09247ba748cf7f50fdd6dacb16b51dda62898d8f978b47e51`) |
| d9 | Gao binary product d4 x d5 (t1=2, t2=4, full s1=108, s2=367 auxiliaries) | 9 | **39644** | 3.242713708202176 | false | `witness_d9_M39644_gao_d4xd5.json` (`657c005b0f567a5351698a3246470269cd7970cb5e930a83b63c98bc348ddc32`) |

Pure products for comparison: d8 `108^2=11664`; d9 `108*367=39636`. Gao gain:
**+4** at d8 (11668) and **+8** at d9 (39644). Prior d8 seed `M=12143`
(root 3.2399682) remains the best verified d8 object and is above our d8
construction; prior campaign already has d9 >39636 (39652), so our d9 is not a
new record. Best own root is d9 M=39644 (root 3.2427137), still 0.0161 below B.

Both new witnesses were accepted by the pinned campaign verifier v1.1.0:
`ok=true`, `status="verified"`, `accepted=true`,
`beats_certified_baseline=false` (reports `verifier_report_d8_M11668.json`,
`verifier_report_d9_M39644.json`; both methods agree).

## (d) Small dimensions — exact values

`small_dim_mis.py` (HiGHS MILP via `scipy.optimize.milp`, pairwise conflict
constraints x_u+x_v<=1, zero-gap solve status 0) gives:

- **d=1: exact M=3** (7 vertices, 7 edges; witness `witness_d1_M3.json`, pinned verified).
- **d=2: exact M(2)=10** (49 vertices, 196 edges; witness `witness_d2_M10.json`, pinned verified; root 3.16227766).
- **d=3: M=33 reference check only** — copied prior read-only witness
  `reference_d3_M33_prior_p5w16.json` (from prior campaign lq-p5-w16), verified
  independent (direct pairwise + exact box sums on 7^3=343 cells) and maximal
  (0 outside zero-blocker vertices). Global d=3 optimality is NOT proved here:
  our plain edge-MILP timed out at 600 s (primal/dual gap left), so we only
  record M(3) >= 33; pinned verifier accepted the reference code.

## (a) d=4 M=108 seed: recovery and structure

Seed `d4_M108_seed.txt` recovered read-only from prior campaign
`.../2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt`
(sha256 `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`,
108 points, independent by two exact methods, maximal).

`d4_analysis.py` -> `d4_structure.json` (all exact integer arithmetic):

- Blocker-count histogram outside seed: `{1:6, 2:290, 3:684, 4:752, 5:398, 6:141, 7:19, 8:2, 9:1}`; 0 addable (maximal).
- **Six private pairs** `(r,q)` with `N(q) cap I={r}`:
  `((0,0,6,0),(0,0,0,0))`, `((1,2,0,0),(1,2,6,0))`, `((2,0,4,6),(3,0,4,6))`,
  `((5,6,3,6),(4,6,3,6))`, `((6,4,2,0),(6,4,3,0))`, `((6,4,5,0),(6,4,4,0))`.
- **Translation stabilizer trivial** (order 1) -> 2401 distinct translates;
  overlap histogram and cross-conflict histogram recorded (min cross-conflict
  over non-identity translates = 169 > 0).
- **Full affine automorphism stabilizer trivial** (order 1; linear stabilizer 1) ->
  921984 distinct images under Aut(C7^4)=D14 wr S4 (order 14^4*24).
- Pairwise separation coordinate count histogram `{1:1320, 2:2060, 3:1697, 4:701}`
  (all pairs separated in >=1 coordinate); projection sizes: all 1D projections 7,
  all 2D projections 49, 3D projections 94..104, 4D 108; fiber stats for all
  coordinate subsets recorded.
- Gao translation scan: 440 valid partial selections/orientations of the six
  private pairs, t distribution `{1:12, 2:56, 3:128, 4:148, 5:80, 6:16}`.
  Best profile per t `(a,t,s,o,h,v)` with `X=I+t` translates:
  t=1 `[108,1,108,106,1,1]`; t=2 `[108,2,108,102,4,2]`;
  t=3 `[108,3,107,100,5,2]`; t=4 `[108,4,106,96,8,2]`;
  t=5 `[108,5,104,94,8,2]`; t=6 `[108,6,102,102,0,0]`.
  Full `s=108` (X disjoint from Z=N(PH) cap N(PV)) occurs only for t=1 (12 states)
  and t=2 (8 states).

Exact auxiliary-set mining (`gao_x_search.py` and `gao_affine_mine.py`):

- `gao_x_search.py` tested all 372 valid states with t>=3 against all 921984
  affine images X=g(I)+t (384 linear parts x 2401 translates): **no state has
  a full-size s=108 auxiliary** (`full_s108_states_by_t={}`), consistent with
  `gao_affine_mine.py`.
- `gao_affine_mine.py` computed exact minimum intersection
  `e=min_{g,t}|(g(I)+t) cap Z|` for all 440 valid states by batched exact-integer
  FFT cross-correlation, direct-rechecked: `e_min(t)={1:0,2:0,3:1,4:2,5:4,6:5}`.
  So over ALL affine auxiliary images, best `s` by t is
  `{1:108,2:108,3:107,4:106,5:104,6:103}` (t=6 improves over translates: 103 vs 102).
  Best full profiles by t (affine): t=1 `[108,1,108,106,1,1]`, t=2 `[108,2,108,102,4,2]`,
  t=3 `[108,3,107,100,5,2]`, t=4 `[108,4,106,96,8,2]`, t=5 `[108,5,104,101,2,1]`,
  t=6 `[108,6,103,97,5,1]`.
- Non-affine arbitrary independent auxiliary sets were not exhaustively searched.

Exact d5 gadget scan (`d5_gadget_search.py`, FFT cross-correlations on all 16807
translates, winners direct-rechecked): 1322 valid partial orientations of the
seven private pairs; t distribution `{1:14,2:80,3:240,4:404,5:376,6:176,7:32}`;
full `s=367` translation states by t `{1:14,2:42,3:32,4:8,5:0,6:0,7:0}`; best
profiles by t: t=1 `[367,1,367,364,2,1]`, t=2 `[367,2,367,360,4,3]`,
t=3 `[367,3,367,356,6,5]`, t=4 `[367,4,367,349,10,8]`, t=5 `[367,5,365,349,8,8]`,
t=6 `[367,6,363,345,10,8]`, t=7 `[367,7,361,341,11,9]`;
max s+t = 371 at t=4. (d5 non-translate/affine auxiliary images not exhausted.)

## (b)/(c) d=8 and d=9 twisted/lifted product results

Exact max Gao binary-product size over all scanned profiles:
`M=(a1-t1)(a2-t2)+t1*s2+s1*t2`.

- **d=8 d4 x d4**: best **11668** at t1=t2=2, full s=108; +4 over pure 11664.
  Materialized witness `witness_d8_M11668_gao_d4xd4.json`, 7 blocks
  `B1xB2`, `R1xX2_0`, `PH1xX2_H`, `PV1xX2_V`, `X1_0xR2`, `X1_HxP2_V`, `X1_VxP2_H`;
  all factor-independence and all 21 block-pair separation conditions passed
  (`gao_d8_generator.json`). Full d8 seed M=12143 remains best d8.
- **d=9 d4 x d5**: best **39644** at left d4 t=2/s=108 and right d5 t=4/s=367;
  +8 over pure 39636 (also 39644 reversed d5 x d4; d5 x d5 reproduces 134705 at
  d=10). Materialized witness `witness_d9_M39644_gao_d4xd5.json`; block checks
  all passed (`gao_d9_generator.json`). Below prior d9 39652 and far below
  threshold 41455.
- **Twisted products** (`twisted_layered_check.py` -> `twisted_layered_results.json`):
  for any phase map `phi: Z7^4->Z7^4`, `C_phi={(x,y+phi(x)): x,y in I4}` is an
  injective shear of `I4 x I4`; if x!=x' first-block coordinates separate, if
  x=x' second-block difference is y-y' which separates by I4 independence.
  Hence |C_phi|=11664 for all phi (explicit zero/identity/diag/affine checks:
  injective, independent, gain 0 over pure product).
- **Layered unions of translates of products**: two complete d4 translates are
  never cross-independent (min 169 cross-conflicting ordered pairs over all 2400
  non-identity shifts; zero shifts with 0 conflicts); prior w20 exact König scan
  gave alpha(I4 union (I4+t))=108 for all 2401 translations. The Gao block design
  is the successful layered union of partial translates (+4 d8, +8 d9).
  General layered unions of >2 partial translates / non-affine auxiliaries were
  not exhaustively searched; no gain beyond Gao was found.

## Pinned verification

```
cd <campaign root>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness <abs path>/witness_d8_M11668_gao_d4xd4.json \
  --json-out <abs path>/verifier_report_d8_M11668.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness <abs path>/witness_d9_M39644_gao_d4xd5.json \
  --json-out <abs path>/verifier_report_d9_M39644.json
```

Results: both `ok=true`, `status="verified"`, `accepted=true`,
`beats_certified_baseline=false`. d1/d2/d3 reports also `verified`/accepted
(d3 is a prior reference code; d1/d2 are own exact MILP optima).

## Exact commands (all from this directory, pinned Python, CUDA hidden)

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_dim_mis.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d4_analysis.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d5_gadget_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_x_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_affine_mine.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error materialize_d9_fast.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error twisted_layered_check.py
```

`build_gao_products.py` also exists (d8 witness + generator were produced by it;
its full d9 loop was stopped on the final-call directive and replaced by the
equivalent fast `materialize_d9_fast.py`). Captured stdout/stderr files are in
this directory. `gao_x_search.py` ran ~983 s; `gao_affine_mine.py` ~203 s;
`d5_gadget_search.py` ~232 s; others seconds.

## Files

Seeds: `d4_M108_seed.txt`, `d5_M367_seed.txt`, `d8_M12143_seed.txt` (reference only).
Scripts: `z7lib.py`, `small_dim_mis.py`, `d4_analysis.py`, `d5_gadget_search.py`,
`gao_x_search.py`, `gao_affine_mine.py`, `build_gao_products.py`,
`materialize_d9_fast.py`, `twisted_layered_check.py`.
Outputs/JSON: `small_dim_mis_results.json`, `d4_structure.json`,
`d5_gadget_search_results.json`, `gao_x_search_results.json`,
`gao_affine_mine_results.json`, `gao_d8_generator.json`, `gao_d9_generator.json`,
`gao_products_results.json`, `twisted_layered_results.json`.
Witnesses: `witness_d8_M11668_gao_d4xd4.json`, `witness_d9_M39644_gao_d4xd5.json`,
`witness_d1_M3.json`, `witness_d2_M10.json`, `reference_d3_M33_prior_p5w16.json`.
Verifier reports: `verifier_report_d8_M11668.json`, `verifier_report_d9_M39644.json`,
`verifier_report_d1_M3.json`, `verifier_report_d2_M10.json`,
`verifier_report_d3_M33_reference.json`. Logs: `*.stdout.txt`, `verifier_all.log`,
`verifier_*.stderr.txt`. Plus `submission.json`.

Honest status: no baseline-beating witness, no corridor movement; exact
constructive record d8 11668 and d9 39644 from d4 M108 / d5 M367 Gao products;
exact M(1)=3, M(2)=10; d3 M=33 reference verified independent/maximal.
