# Pod E — Phase 32 brief (goal round 31): support-sharpened mean+variance Jensen envelope at n9/all crystals

**Program:** Shannon C7 first-principles program · **Phase:** 32 (goal round 31)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-164` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase32/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

At n9 best-R2 crystal (and all other crystals), exploit **conditional q_i
support≤3 ⇒ C_i=Σq_i²∈[1/3,1], Y_i=−ln C_i∈[0,ln3]**. Recompute the sharp
mean+variance envelope **G(μ,v)** with **L=ln3** (root quick
`ΣG=.01987846 < −R_J=.02082257`, short `.000944`), test all crystals, and seek
**support-aware refinement or proof** that closes the gap. Deliver
PHASE32_RESULTS/blocker/ledger. No unconditional Theta claim; EOH out of scope.

## Definitions / Phase31 synthesis

`Y_i=−ln C_i`, `C_i=E[e^{−Y_i}]`, `g_i=E[Y_i]+ln E[e^{−Y_i}]≥0`;
`R2=R_J+Σ_i g_i`. Sharp marginal mean+variance lower envelope
`G(μ,v)=min_{Y∈[0,L], E Y=μ, Var Y=v} (E[Y]+ln E[e^{−Y}])`.
Phase31 synthesis formula:
`G(μ,v)=ln[(d² e^{v/d}+ v e^{−d})/(d²+v)]`, `d=L−μ`
(VERIFY formula/derivation; maybe two/three-point extremal; use independent
moment solver as audit). Earlier L=ln7: ΣG `.0156185375` vs actual gap
`.0271133289`, R_J+ΣG `−.0052040326<0`.

Root quick with L=ln3 gives `ΣG=.01987846`, still short of `−R_J=.02082257`
by `.000944`. Need reproduce exact digits per level/crystal.

**Support-aware refinement candidates** (test rigorously):
- Per-level conditional support size `s_i≤3`: C_i∈[1/s_i,1], so
  `Y_i∈[0,ln s_i]`; use level-specific L_i=ln s_i (deterministic s=1→Y=0;
  s=2→Y∈[0,ln2]; s=3→L=ln3). Maybe max support is <3 on some levels and
  tighter L_i closes gap. Compute max support per coordinate/prefix at n9
  baseline; check G with L_i.
- Support counts/tails: levels where C_i=1 deterministic (Y=0) contribute 0;
  maybe some levels support≤2. Use actual atom/structure (support size s_i
  distribution, probability of deterministic prefixes) in a sharper
  envelope, e.g. mixture of s≤2/s=3 atoms, third moment, or atomic-support LP.
- Is G jointly concave/nonconvex? Determine validity as marginal bound;
  test all crystals/extremal points; seek a proved lower bound ≥ actual gap
  or at least ΣG≥−R_J (certifies R2≥0) for all crystals.

## Crystals to test (available prior outputs read-only; recompute/verify)

- **n9 best-R2 shear** rows `(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`,
  `(0,0,0,0,0,0,1,2,3)`: R_J `−.0208225701`, R2 `+.006290758767`, gap
  `.0271133289`, Rphi `.516431574789`, per-level EC
  `[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1]`.
- n6 lead K `R_J .105648766899,R2 .190253473026`; n6 K*
  `R_J −.020398119960,R2 .030747107975`; n9 lead `R_J−.0208225701` above;
  n9 direct sums `K6+line` etc; n12 PodS best R2 `.043910864451` (R_J
  `.005354764`), n12 K*⊕K*; n15 best direct etc; H n3 gap0.
- "All crystals" = known n6/n9/n12/n15 hitting-plane minimizers/known points
  from previous phases and n9/n12 shears; at minimum compute exact Y_i
  mean/variance/G for n9 baseline, n6 K*, n6 lead K, n12/n15 direct sums,
  H n3, and any other saved crystal; report all sumG vs −R_J and shortfall.

## Phase-32 tasks

1. **w1:** extract exact per-coordinate C_i/Y_i distributions, μ_i,v_i,
   support sizes (max per level, deterministic levels) at n9 best-R2 shear;
   recompute ΣG with L=ln3 using Phase31 formula and independent moment
   check; verify root .01987846/.02082257/.000944 and identify shortfall
   levels; test per-level L_i=ln s_i refinement.
2. **w2:** derive/solve sharp moment problem G(μ,v;L) independently
   (two/three-point extremal, dual certificate); confirm formula; compute
   support-aware/atomic envelope candidates (s_i≤2/3, deterministic mass,
   third moment/skew) and test whether any closes n9 gap or proves R2≥0;
   report exact values/validity.
3. **w3:** analytic proof attempt: prove lower bound Σg_i≥.02082257 at n9
   and all crystals via support/range/atomic structure; derive valid
   support-sharpened G or counterexample; identify exact obstruction if
   short; no overclaim.
4. **w4:** test all crystals and random variations: compute μ,v,g,G,support
   counts; compare ΣG vs −R_J; search worst shortfall/counterexample to any
   proposed support-aware bound; optimize perturbations/higher-moment
   envelope; report table.
5. **w5:** PTC audit: independent recomputation of μ,v,G at n9 baseline,
   per-level values, root quantities, support sizes; audit w1–w4 claims;
   deterministic PASS/FAIL.

## Deliverables

Root: `PHASE32_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
