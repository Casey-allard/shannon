# Pod E — Phase 24 brief (goal round 23): prove B1≥0 on P2 or find counterexample

**Program:** Shannon C7 first-principles program · **Phase:** 24 (goal round 23)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-141` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase24/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Attempt an **exact proof `B1≥0` on the n=2 u1 face P2 (affine dim24)**, or find
a **certified counterexample**. Here
`B1:=Σ_i(1−E C_i)−target = 2−E C_1−E C_2−2Λln(1/s)` at n2,
`target=E[a]ln(1/s)=2Λln(1/s)`; valid hierarchy `B1≤B2≤R_J≤R2≤R_phi`.
Methods: vertex/concavity structure, SOS/Handelman, interval B&B, low-dim
optimization. Deliver PHASE24_RESULTS/blocker/ledger. No unconditional Theta
claim; EOH out of scope.

## Known facts (Phase 23/22)

- `C_i=Σq_i²`; `E C_i` mean conditional collision; `z_i=1−E C_i`;
  `B1=Σz_i−target`; `B2=B1+½Σz_i²`; `R_J≥B2`.
- P2: `W^{⊗2}p=θ^{-2}1`, affine dim24, 49 variables; p2 exact algebraic vertex
  support21; p1² vertex support25; uniform nonvertex support49.
- **B1 positive on all 253 P2 samples (Phase23): min `.17877708` (vertex
  LPvertex83), min mix `.35418079`, p2 `.18109220`, p1² `.30480444`,
  uniform `.65447267`, S20 s=.6 `.163242`.** B1 fails at n3 H (`−.037884`)
  and H×H (`−.075768`) but those are not in P2; a P2-only proof cannot be a
  global H argument.
- Phase23 P2 values: p2 `R_J=.2346965315`, `B2=.2261146694`, EC
  `[.7397222878,.8506666526]`, target `.2285188583`; p1² `R_J=.4099998068`,
  `B2=.3890568830`; uniform n2 `R_J=1.4071988216`, `B2=1.0602493856`.
- P2 search Phase23: w1 1200 random LP vertices min R_J/B2 p2, support
  histogram21:2,22:2,23:52,24:167,25:977; w4 150 LP vertices p2 min, B1
  positive all250 samples; w3 100 LP vertices min `.278396/.253438`, 199
  segments concave-like 199/199 unproved; w2 340 points p2 min, slopes at p2
  positive. No below-p2/negative. All nonexhaustive.
- **Phase23 synthesis note:** a support-23 LP vertex has larger R_J/B2 but
  `R_full=.2264314>0`, `Q_C0*=.1599967<p2 .1616845`; p2 not sampled Q min.
  B1 is a separate valid lower-bound target; B1≥0 on P2 would imply B2>0 and
  R_J>0 on P2.
- B1 rational in p (EC_i rational, m constant θ^{-2}) minus `2Λln(1/s)` linear
  in rational Λ=E[a]/2. Explicit formulas can be cleared denominators; P2 is
  24-dim simplex slice. No proof/certificate yet; no counterexample.

## Phase-24 tasks

1. **w1:** exact/high-precision B1 evaluator on P2; recompute B1 at Phase23 LP
   vertices (1200 from w1 p2_exact_search, 150/100 from others read-only) and
   samples; find min B1/min vertex; test new random LP vertices and mixtures,
   deformed directions from p2/other vertices, SLSQP/Powell/multistart B1
   optimization; seek B1<0 or below-current-min; report coverage/minima.
2. **w2:** targeted search for B1<0 on P2: LP vertices with varying random
   objectives/support sizes, faces/edges between vertices, random convex
   mixtures, boundary rays, parameterization p=uniform+B y (dim24); optimize B1
   directly; report min B1, any negative, vertex B1 ranking.
3. **w3:** analytic/vertex/concavity/SOS: derive explicit rational formula for
   B1 in p/u1; test concavity/linearity structure on P2, whether min at
   vertices; characterize P2 vertex set/support; try prove B1≥0 via
   concavity+vertex enumeration or SOS/Handelman after clearing denominators;
   identify exact obstruction/missing theorem.
4. **w4:** polynomial/SOS/interval certificate on P2 specifically for B1:
   explicit denominator, rational arithmetic or certified interval B&B/SOS;
   if no cert report rigorous lower bound/dual/separation; search counterexample
   independently.
5. **w5:** PTC audit: independent B1 evaluator on P2, verify known values/min
   `.17877708`, vertex lists, B1≤B2≤R_J, audit w1–w4 optimization/certificate/
   counterexample claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE24_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
