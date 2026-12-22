# Pod E — Phase 33 brief (goal round 32): can barG or 3-moment G3 be made distribution-free/all-n? worst-case obstruction

**Program:** Shannon C7 first-principles program · **Phase:** 33 (goal round 32)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-167` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase33/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Determine whether the **support-conditioned barG** or **3-moment G3**
envelope can be made **distribution-free/all-n**: take worst case over
admissible **support≤3 distributions / moment classes**, seek a universal
inequality; if not, **quantify the obstruction**. Deliver PHASE33_RESULTS/
blocker/ledger. No unconditional Theta claim; EOH out of scope.

## Background (Phase32 synthesis / results)

- Sequential q_i support≤3 ⇒ C_i=Σq_j²∈[1/3,1], Y_i=−ln C_i∈[0,ln3];
  g_i=E Y_i+ln E[e^{−Y_i}], R2=R_J+Σg_i.
- L=ln3 base sharp mean+variance G2: n9 Σ=.019878462866 < −R_J=.020822570100,
  short .000944107234.
- **barG** (valid crystal-specific): partition prefixes by support size
  s=1,2,3; within s, Y∈[0,ln s], conditional μ_s,v_s,
  G_s=G(μ_s,v_s;ln s)≤g_s; barG=μ+lnΣ_s mass_s exp(G_s−μ_s)≤g. n9
  ΣbarG=.027110716433, residual2.6124e−6, R_J+ΣbarG=.006288146333>0.
  class masses/moments are crystal-specific.
- **G3 envelope at n9 baseline (Phase32 synthesis):** using first three
  moments and extended Chebyshev/Hermite two-point formula for Y∈[0,ln3],
  conservative valid lower bound `R2 ≥ R_J+ΣG3_adj=.006262482274>0`
  (c3=.000695831364); captures99.55% of observed R2 .006290758767; raw
  unadjusted G3 slightly exceeded actual gaps, corrected downward. Local
  float64 n9 baseline only.
- All13 crystals barG positive min n9 .006288146; G3/Rphi etc from prior.

## Questions / tasks

1. **w1 — worst-case barG:** characterize admissible support≤3 Y
   distributions (C=Σ q_j², q∈Δ_s, s≤3). Given global μ,v (and possibly
   m3) at each n9 level, adversary may choose support-class masses and
   conditional moments. Compute distribution-free worst-case lower bound
   `min barG` over partitions consistent with global moments/support≤3;
   compare to required −R_J and to base G2. Is barG uniformly bounded below
   by a positive function of (μ,v) or can it collapse to 0/negative?
   Quantify obstruction levels/masses; possibly construct explicit
   admissible worst-case distribution.
2. **w2 — robust G3:** derive sharp distribution-free lower bound on
   `g=μ+ln E[e^{-Y}]` given (μ,v,m3) for Y∈[0,ln3] (and support≤3 if
   stronger). Verify Chebyshev/Hermite dual and raw-vs-conservative
   adjustment; evaluate G3/G3_adj at n9/all crystals; test whether
   ΣG3_adj≥−R_J and a universal positive margin/moment-only inequality.
   Seek worst-case over all distributions with same moments; report exact
   float/LP values and any failure.
3. **w3 — analytic theory:** can barG or G3 be made distribution-free/all-n?
   Prove a universal inequality or obstruction/counterexample; analyze
   dependence on crystal-specific support-class masses, moment realizability
   (Hankel PSD), worst-case classes; no overclaim.
4. **w4 — numerical adversarial test:** optimize/minimize barG and G3 over
   admissible moment classes/mixtures; verify n9 G3_adj .006262482274;
   compare to actual R2; test all crystals where data available; quantify
   shortfall/obstruction and whether any universal c>0 survives.
5. **w5 — PTC audit:** independent recomputation of n9 base/barG/G3_adj,
   moment/Hankel checks, adversarial minima, w1–w4 claims; deterministically
   PASS/FAIL.

## Deliverables

Root: `PHASE33_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
