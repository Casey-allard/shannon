# qd-p3-w18 — d=11 twisted-phase k0≠0 global Belief/Warning Propagation decimation

- **Agent:** `qd-p3-w18` (direct worker, Pod 3 `pod3_lower_bound`, Part B seat 7/12 non-K5 high-d)
- **Timeline:** tree `tree-a7e8c2de89848c9d`; delegated by `qd-pod3`; root `lead`.
- **Status:** `computer-assisted (exact arithmetic)` — honest negative on the
  baseline target, with an exact c=1 shell optimality theorem and exact
  BP/WP decimation outputs. **No baseline-beating witness; no corridor move.**
- **Best exact d=11 code:** **M = 411,040**, equal to the best pure strong
  product `367 * 1120` (parts d5+d6), root `3.2385685851771346 < B`.
  d=11 threshold to beat baseline is **440,246** (short by **29,206**).
- **Witness:** `witnesses/qd-p3-w18-discrete-d11-M411040-v1.json`
  (SHA-256 `c62f860f7bea45b54fd2d3248cd3492cc2b1ca34514285c52d17871a8c0352a1`,
  9,865,419 bytes) — materialized explicit `discrete_z7` JSON. Own exact
  structural checks pass (block lemma + dense factor checks + uniqueness).
  Pinned `checks/verify_lower_and_quantum.py` was launched in background at
  10:22 EST; its d=11 exact dual-method check was still running at hand-off
  (report path `outputs/shared_verifier_report.json`; log path
  `outputs/shared_verifier_stdout.log`). No verifier failure is claimed or hidden.
- **Write scope:** this directory only. No git, no installs, no agents spawned,
  no `__pycache__`/binaries left. All runs: `CUDA_VISIBLE_DEVICES=""`,
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 1. Result in one paragraph

I implemented (i) a reduced **twisted-phase (momentum k0) global BP** solver on
the exact clique factor graph of `C7^⊠11` in a phase-covariant family, with
k0=0 as the Bragg reference and k0≠0 directional complex phases, and (ii) a
**global Belief/Warning Propagation decimation** engine on the exact d=11
factor graph restricted to the c=1 shell of the best pure-product seed
`S0 = S6 × S5` (411,040 points), seeded both from the product and from scratch
(zero unary field).  The full 7^11 factor graph (1.977×10^9 variables, each in
2^11 = 2048 maximal-clique factors) is not storable, so "global" here means
messages are passed over the entire factor graph of the exact d=11 c=1 shell
(or its exact product decomposition), not a local-patch heuristic.  Every BP
and WP run, for k0=0 and four k0≠0 twisted momenta (eps=0.1), recovers an
**exactly independent** set of **7840** vertices on the 19,012-vertex
non-isolated product `G_X[14] ⊠ G_Y`; an exact HiGHS MILP proves
`α(G_X[14] ⊠ G_Y) = 7840` (status Optimal, 1.07 s).  Together with the 360
exact isolated fibres (`360 × α(G_Y) = 360 × 1120`) this gives the exact
theorem **α(c=1 shell) = 411,040**: the entire phase-tilted c=1 BP/WP
decimation neighbourhood around the pure product cannot exceed the pure
product.  A separate c=2 same-blocker-pair census is also exactly negative
(max independent set inside any repeated-blocker group ≤ 1).  The reduced
twisted-cavity BP fixed-point scan shows the k0=0 Bragg fixed point is linearly
unstable in the full 49-state phase family (spectral radius 12.7–21.3) and a
complex symmetry-broken k0≠0 fixed point exists (k0=e1, λ=10^6) but its mean
density 6.09×10^-6 is ~34× below the known code density 2.079×10^-4 and far
below the target density 2.227×10^-4, so the loop-dominated Bethe/BP
predictions cannot certify a high-density code; decimation is required and was
performed on the tractable exact shell.  No baseline-beating (or
product-exceeding) witness was found; best exact M = 411,040.

## 2. Exact constraint semantics used (honest correction)

The conflict graph is `C7^⊠d` on `Z7^d`: two points conflict iff their
coordinate-wise cyclic difference lies in `{-1,0,1}^d \ {0}`.  Its maximal
cliques are translates of `{0,1}^d` (choose one edge of C7 per coordinate);
independence is **exactly** equivalent to "at most one selected vertex in each
of the `7^d` cliques `c + {0,1}^d`" (`|clique| = 2^d`).  This is the
at-most-one constraint system I use for the global BP/WP factor graph (edge
factors are their pairwise reduction; edges already enforce independence
exactly).  A literal "at most one selected in every closed 3^d-box
`x + {-1,0,1}^d`" would be the strictly stronger *2-packing* condition
(min L∞ distance ≥ 3), bounded by `(7/3)^11 ≈ 11,162` points, far below the
target 440,246; it is not the independent-set CSP of `C7^⊠d`.

## 3. Deliverables / evidence

| path | what |
|---|---|
| `witnesses/qd-p3-w18-discrete-d11-M411040-v1.json` | explicit d=11 witness M=411,040, SHA-256 `c62f860f...`, lexicographically sorted `S6 × S5` |
| `outputs/shared_verifier_report.json` + stdout/stderr | pinned `checks/verify_lower_and_quantum.py` report on the witness |
| `outputs/witness_build_info.json` | witness hash, exact baseline comparison, factor checks |
| `outputs/shell_milp.json` | exact α(G_X)=367, α(G_Y)=1120, graph sizes |
| `outputs/shell_product_milp.json` | exact α(G_X[14] ⊠ G_Y)=7840 (HiGHS optimal), full-shell α=411,040 |
| `outputs/shell_product_analysis.log` | captured stdout of the shell product MILP |
| `outputs/bp_twisted_decimation_results.json` + stdout log | all BP/WP decimation runs (k0=0 and k0≠0, eps 0/0.1, BP and WP), sizes, exact independence, from-scratch runs |
| `outputs/twisted_phase_bp_results.json` + stdout log | 49-state twisted-cavity fixed points, densities, Jacobian stability radii for d=5,6,10,11 and 5 k0 families |
| `outputs/c2_analysis.json` + `c2_analysis.log` | c=2 blocker-pair census for d5/d6 seeds |
| `outputs/c5.npy`, `outputs/c6.npy` | exact closed-neighbour blocker-count grids for seeds d5/d6 |
| `scripts/core.py` | exact baseline integer arithmetic, seeds, witness I/O, product/block-lemma checks; deterministic self-check |
| `scripts/twisted_phase_bp.py` | 49-state reduced twisted-phase global BP fixed-point + stability solver |
| `scripts/bp_twisted_decimation.py` | global BP + Warning Propagation decimation with re-runs and phase-tilted fields on the exact shell factor graph |
| `scripts/bp_twisted_decimation.py` helpers in `scripts/materialize_witness.py` | materializes the best witness and checks the factors |

`scripts/twisted_cavity.py` is an earlier (superseded) 2^d-state complex
iteration that was numerically unstable; it is kept for provenance and was not
used for any claim.  Its failed scan is `outputs/twisted_cavity_scan.log`.

## 4. Exact commands and captured results

All from this agent directory unless noted; `PY=/opt/homebrew/opt/python@3.15/bin/python3`,
`export CUDA_VISIBLE_DEVICES=""`.

```bash
# 1) exact baseline / pure-product table and self-check
$PY -B -W error scripts/core.py
# -> d=11 best pure product M=411040 parts=(6,5) root=3.2385685851771346
#    beatsB=False threshold=440246 ; core self-check OK

# 2) blocker-count grids and c=2 census (seeds loaded read-only)
#    captured in outputs/c2_analysis.log and outputs/shell_analysis.log

# 3) exact shell MILP and product subproblem
#    (commands used inline numpy/scipy; captured logs:)
#    outputs/shell_analysis.log -> GX: n=374 edges=9 alpha=367 optimal;
#                                  GY: n=1358 edges=344 alpha=1120 optimal
#    outputs/shell_product_analysis.log ->
#      shell-small strong product N=19012 edges=23230
#      MILP status 0 Optimal fun -7840.0 time 1.07 s
#      selected 7840 baseline product 7*1120=7840 gain=0

# 4) reduced twisted-phase global BP
$PY -B -W error scripts/twisted_phase_bp.py 2>&1 | tee outputs/twisted_phase_bp_stdout.log
# -> k0=0: d=11 lam=1/10/100/10000 p=3.02e-6..5.08e-6, spectral radius 12.66..21.28 (unstable)
# -> k0!=0: symmetric constant fixed point for most (Bethe density ~3e-6..5e-6);
#    k0=e1, lam=1e6: symmetry-broken complex phase solution, mean Re density 6.0887e-6,
#    |Im U|_2 = 14.6, spectral radius 24.9; still ~34x below code density.

# 5) global BP/WP decimation on the exact shell factor graph
$PY -B -W error scripts/bp_twisted_decimation.py 2>&1 | tee outputs/bp_twisted_decimation_stdout.log
# -> graph N=19012 edges=23230
#    bp k0_bragg eps=0.0:  |S|=7840 indep=True rounds=2
#    bp k0_e1/all1/geom/rand1 eps=0.1: |S|=7840 indep=True rounds=2
#    wp k0_bragg/e1/all1/geom/rand1:   |S|=7840 indep=True rounds=7-8
#    from_scratch BP: 7840 exact independent; random greedy: 7840 exact independent
#    summary: best_bp_wp_shell_small=7840, shell_small_exact_alpha=7840,
#             full_shell_alpha=411040, beats_pure_product_shell=false

# 6) materialize best witness
$PY -B -W error scripts/materialize_witness.py
# -> witnesses/qd-p3-w18-discrete-d11-M411040-v1.json
#    sha256 c62f860f7bea45b54fd2d3248cd3492cc2b1ca34514285c52d17871a8c0352a1
#    d=11 M=411040 root=3.2385685851771346 beats_certified_baseline=false
#    threshold_d11=440246 shortfall=29206

# 7) pinned independent verifier (campaign root)
cd <campaign root>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness \
  runs/round1/pod3_lower_bound/agents/qd-p3-w18/witnesses/qd-p3-w18-discrete-d11-M411040-v1.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w18/outputs/shared_verifier_report.json
```

## 5. Twisted-phase BP formulation (49-state reduction)

Exact CSP: variables `x_v ∈ {0,1}` for `v ∈ Z7^d`; factors `c ∈ Z7^d` with scope
`c + {0,1}^d` (size `Q = 2^d`), weight 1 iff at most one variable in scope is 1.
Hard-core activity `λ`.  A message family closed under BP is
`r_{x→c} = f[s, a]` with `s = k0·x mod 7`, `a = k0·(x−c) mod 7`,
`n[a] = #{δ ∈ {0,1}^d : k0·δ ≡ a}`, and

```
D[s,a]  = 1 + Σ_{a''} n[a''] f[s + a'' − a, a''] − f[s,a]
f_new[s,a] = λ · D[s,a] / Π_{a'} D[s,a']^{n[a']}
```

(`k0=0` collapses to the real scalar Bragg equation `r = λ/(1+(Q−1)r)^{Q−1}`;
`k0≠0` uses `ω^{k0·x}` character phases; `Im log f` are the directional message
phases).  The fixed point is solved in 49 log-variables by `scipy.optimize.root`
(real-packed Newton) from the constant solution and perturbed complex seeds;
the 49×49 Jacobian gives the spectral radius.  At d=11, Q=2048, the k0=0
density is 3.02×10^-6 (λ=1) to 5.08×10^-6 (λ=10^4) and the fixed point is
linearly unstable in the full 49-state family (radius 12.66→21.28).  All
µ≠0 momenta except `e1` at λ=10^6 converge to the symmetric constant solution
(density ≤6.12×10^-6); the `e1, λ=10^6` branch is complex, symmetry-broken
(`||Im U||=14.6`), mean Re-density 6.0887×10^-6, radius 24.9.  Because the
factor graph has 2048-variable cliques and many short loops, these Bethe
densities are ~34× below the actual product code density and are not code
constructions; the exact decimation on the shell is the trustworthy output.

## 6. BP/WP decimation engine and exact shell result

The c=1 shell of `S0 = S6 × S5`: points `(x,y) ∈ Z7^5 × Z7^6` whose closed box
contains exactly one point of `S0`; count `|Shell| = 374 × 1358 = 507,892`,
of which 411,040 are `S0` itself.  The conflict graph on Shell is the strong
product `G_X ⊠ G_Y`, where `G_X` is the 374-vertex graph on
`{x : c5(x)=1}` (9 edges, α=367, 360 isolated vertices) and `G_Y` the
1358-vertex graph on `{y : c6(y)=1}` (344 edges, α=1120).  Hence
`α(Shell) = 360·1120 + α(G_X[14] ⊠ G_Y)`.  HiGHS MILP proves the 19,012-vertex,
23,230-edge strong product has optimum 7840; total 403,200 + 7,840 = 411,040.

Decimation engine (`scripts/bp_twisted_decimation.py`): damped edge-factor BP
for at-most-one factors on the induced graph (message
`a_{v→u} = log λ + unary_v − Σ_{w∈N(v)\setminus u} softplus(a_{w→v})`,
belief `b_v = log λ + unary_v − Σ_{w∈N(v)} softplus(a_{w→v})`), plus Boolean
Warning Propagation `w_{v→u}=1 ⇔ no w∈N(v)\{u} with w_{w→v}=1`.  Decimation
fixes a non-conflicting batch of highest-score active vertices, deletes their
closed neighbourhoods, and **re-runs BP from scratch** on the remaining
induced factor graph (2 rounds for BP with batch fraction 0.35; 7–8 rounds for
WP).  The phase tilt is the directional field
`unary_v = eps · cos(2π (k0·x_v mod 7)/7)` (k0=0 is the Bragg reference; four
nonzero k0 tested: `e1`, `all1`, `(1,2,3,4,5,6,1,2,3,4,5)`, and a random
vector).  Every run returned exactly independent sets of size 7840; all are
optimal on the shell subproblem.  From-scratch (zero unary) BP decimation and
random-order greedy both also give 7840 on the same graph.

## 7. Exact c=2 census (context, not used to claim global optimality)

Outside d5 seed: c=1:7, c=2:231; d6: c=1:238, c=2:1513.  In d6, positions
with c=2 have 1364 distinct blocker pairs; group sizes 1 (1219 pairs), 2 (141),
3 (4).  In every group the vertices are pairwise conflicting (max independent
set inside a group = 1, computed exactly).  d5: 227 blocker pairs; 223 groups
of size 1, 4 of size 2; max independent set inside a group = 1.  Hence no
single-blocker-pair swap can gain > 0 (a gain would need ≥3 mutually
nonconflicting candidates sharing a pair); cross-pair exchanges and c≥3 were
not exhaustively ruled out.

## 8. Honest limitations / blockers

- **Target not reached:** M=411,040 < 440,246; no baseline-beating witness and
  no product-exceeding d=11 witness from the twisted-phase BP/WP pipeline.
- The full `Z7^11` factor graph (1.977×10^9 vertices, cliques of size 2048) is
  not storable; the global BP was run in the exact 49-state k0-covariant
  reduction, and BP/WP decimation was run on the exact c=1 shell factor graph
  (19,012 vertices after exact isolated-fibre decomposition; full shell
  507,892).  No claim is made about c≥2/global Z7^11 optimality.
- BP/WP decimation is a heuristic construction method; only its outputs
  (exact zero-conflict witness and exact MILP optima) are claimed.
- All findings are honestly below the certified baseline `B`; no protected or
  other-pod paths were read or modified.  Sibling directories of our own pod
  were not used for claims.
