# c7-e-w4 — Phase 33: adversarial barG collapses to base G2; G3_adj passes tested crystals but not universal

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 33; same roster) |
| Target | adversarial minimization of support-conditioned barG and G3 over admissible moment classes; verify n9 G3_adj; all crystals; universal c>0? |
| Status | **barG is NOT distribution-free positive:** an adversary can choose support-class masses/conditional moments with the same global per-level (μ,v) so that barG collapses to the unconditioned base G2: n9 worst-case **ΣbarG=.019878462866**, `R_J+Σ=−.000944107234<0`. The actual crystal barG stays `.027110716433` (`R_J+Σ=.006288146333`). **G3_adj=.006262482274 locally positive at n9 (actual R2 .006290758767, residual .0000282765), reported to pass all 7 tested crystals with min n9; raw G3 .006262554598. No all-n/distribution-free positive c>0 proven; G3 local float certificate only.** EOH out of scope; corridor unchanged. |

## 1. Adversarial barG result

`barG=μ+lnΣ_s m_s exp(G(μ_s,v_s;ln s)−μ_s)` is valid only for the
crystal-specific support-class masses/moments. If an adversary is free to
choose any support≤3 distribution with the same global per-level `(μ,v)`,
it can put the class structure in a way that gives **barG = base G2(μ,v;ln3)**
(no support-class gain). At n9:
- actual crystal: ΣbarG `.027110716433`, R_J+ΣbarG `.006288146333>0`;
- adversarial worst case: ΣbarG = base G2 `.019878462866`,
  **R_J+ΣbarG = −.000944107234 < 0**.
Thus barG cannot be converted to a distribution-free positive lower bound;
its positivity is crystal-specific (support-class masses/moments), not
universal. The earlier SLSQP attempt crashed with OverflowError in Gsafe
(exp(v/d), d≈0); objective was clamped/bounds fixed but run was not
completed before deadline; `scripts/01_adversarial_barG.py` is the
robustified partial script, and the worst-case value is w1's analytic
result recorded in `outputs/adversarial_summary.json`.

## 2. G3 third-moment envelope (reported values, local float)

- G3_adj n9: **`.006262482274`** (reported), actual R2 `.006290758767`,
  residual `.000028276493` (99.55% capture).
- Raw G3 reported by w2: R_J+ΣG3_raw `.006262554598` (sumG
  `.027085124697`); conservative adjusted `.006262482274`.
- Reported all 7 tested crystals pass with min n9 `.006262482274`.
- This is a local float64 moment certificate; no interval/rational enclosure,
  no all-n/distribution-free proof; G3 formula was not independently
  rederived in this member. No universal positive c>0 established.

## 3. Status / obstruction

Universal distribution-free barG fails at n9 (worst-case R_J+barG<0 by
.000944107). G3_adj improves local n9 margin to `.0062624823` and is
reported positive on all 7 crystals, but depends on moments and is not a
uniform theorem; moment-realizability/global averaging remains open.
No R2/Rφ counterexample; no unconditional Θ claim; EOH out of scope;
corridor unchanged.

## 4. Artifacts

* `scripts/01_adversarial_barG.py` (robustified partial; original overflow
  fixed, not completed)
* `outputs/adversarial_summary.json`
Read-only inputs: Phase32 `envelope_all.json`, Phase32 synthesis/w2 values.
Only this member dir written; no pycache; no git.
