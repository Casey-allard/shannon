# c7-pod-e — Phase 32 lead (L=ln3 sharp G short .000944 at n9; valid support-conditioned barG closes n9/.006288 margin and all13 tested crystals)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-164` · **Phase:** 32 (goal round 31)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-164; created phase-32 dir + `PHASE32_BRIEF.md`; reactivated
   same five workers for support-sharpened mean+variance envelope.
2. Reproduced root L=ln3 sharp G: n9 ΣG `.019878462865947`, R_J+ΣG
   `−.000944107234<0`, short `.000944107234` (actual gap `.027113328867`);
   per-level max support all active3 so L_i=ln3 identical; naive class sum
   `.0000172` weak.
3. w3 derived valid support-conditioned barG:
   `barG=μ+lnΣ_s mass_s exp(G(μ_s,v_s;ln s)−μ_s)≤g`. n9 ΣbarG
   `.027110716433` (residual `2.6124e−6`), R_J+ΣbarG `.006288146333>0`
   certifies R2≥`.006288146333`>0. w4 all13 crystals positive min n9
   `.006288146333`, any_Gcond_gt_g false, no negatives.
4. w2 naive stratified `G_stratified=.036474842212>gap` invalid flagged
   (safe_bounds.stratified True wrong); w2 corrected via script05 valid Gcond
   matching; docs present. w5 PTC PASS2/2 docs present independently n9/all13;
   all w1–w5 docs present.
5. Synthesized `PHASE32_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase32_summary.json`.

## Outcome

- **Root marginal G insufficient at n9; valid support-conditioned barG closes
  n9 and certifies R2 positive at all13 tested crystals (float64).**
- Not a uniform all-n proof: class masses/moments crystal-specific; no
  distribution-free support bound/uniform c/interval cert. Missing universal
  Σg≥c n/R2≥c n/Rphi≥c n; no invalid support-E L; no unconditional Theta
  bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase32_summary.json`.
Root: `PHASE32_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE32_BRIEF.md`.
