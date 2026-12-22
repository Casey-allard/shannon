# c7-e-w3 — Phase 33: can `\bar G` or `G3` be distribution-free/all-n? Worst-case obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-167`) |
| Phase-33 target | whether support-conditioned `\bar G` or 3-moment `G3` can be made distribution-free/all-n; worst-case support classes; Hankel PSD; obstruction/counterexample |
| Status | `partial` — **No distribution-free/all-n improvement exists from either envelope alone.** (1) **`\bar G` worst case collapses to `G2`**: any `Y∈[0,ln3]` is realizable with support-3 conditional via `q=(1−2t,t,t)` (`C=1−4t+6t²`, t∈(0,1/3)), so an adversary can put all prefixes in support class s=3; then `a3=1` and `\bar G_i=G(μ_i,v_i;ln3)=G2_i` exactly. At n9 moments `ΣG2=.019878462866`, `R_J+ΣG2=−.000944107234<0`; hence distribution-free `\bar G` cannot certify n9 (nor give a uniform positive constant). The actual n9 `Σ\bar G=.027110716433`/margin `.006288146` relies on crystal-specific mixed support classes (s=1,2,3), not distribution-free structure. (2) **`G3` is moment-dependent only, not distribution-free positive**: degenerate constant `Y` gives `g=G3=0` for all moments; no universal c>0. At n9 3-moment local bound `R2≥.006262482274>0` (`G3_adj`, c3=.000695831364) captures 99.55% of actual R2 `.006290758767`, residual `2.8276e−5`; it is a local n9 certificate, not all-n/all-crystal proof. Moment range/Hankel checks pass; no moment-realizability obstruction at n9. No counterexample to R2/Rphi; no proof; no overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Worst-case `\bar G`: adversary hides all variation inside support class s=3

Support≤3 means conditional `q` on at most3 symbols, `C=Σq²∈[1/3,1]`, `Y=−ln C∈[0,ln3]`. For any `C∈(1/3,1)` the explicit 3-symbol distribution `q=(1−2t,t,t)` with `t∈(0,1/3)` has `C=1−4t+6t²` (monotone from1 to1/3), so any `Y∈(0,ln3)` is realizable with **support exactly3**; `Y=0` is the support1 endpoint (approximable by t→0+ with support3). Thus support class is not an intrinsic restriction on the `Y` marginal: an adversary can place all mass in the s=3 class.

Recall `\bar G_i=μ_i+lnΣ_s a_{i,s} exp(G(μ_{i,s},v_{i,s};\ln s)−μ_{i,s})`. With `a_3=1`, `μ_3=μ_i`, `v_3=v_i`:
**`\bar G_i = μ_i + ln exp(G(μ_i,v_i;ln3)−μ_i) = G2_i` exactly.** Hence the infimum/worst-case of `\bar G` over admissible support≤3 distributions with fixed global `(μ_i,v_i)` is no larger than `G2_i`; support conditioning cannot improve the distribution-free envelope beyond the mean+variance bound. (Random tests over abstract class mixtures found `\bar G≥G2`; the all-s3 construction gives equality and is sufficient for the obstruction.)

At the n9 best-R2 per-level moments (`scripts/01_distribution_free.py` → `outputs/01_distribution_free.json`):

| level | μ | Var | m3 | `G2(.;ln3)` | actual `\bar G_i` | adversarial all-s3 `\bar G` |
|---:|---:|---:|---:|---:|---:|---:|
|1|.430449407|0|.079757|0|0|0|
|2|.20101580|.00479871|.011497|.001819287|.002319437|.001819287|
|3|.51011494|.02992228|.165605|.012555849|.017281464|.012555849|
|4|.20070692|.00145749|.008975|.000552130|.000723916|.000552130|
|5|0|0|0|0|0|0|
|6|.31355150|.01261325|.039946|.004951196|.006785900|.004951196|
|7–9|0|0|0|0|0|0|

`ΣG2=.019878462866`, actual `Σ\bar G=.027110716433`, `−R_J=.020822570100`. Worst-case all-s3 `\bar G` gives `R_J+ΣG2=−.000944107234<0`; so **no distribution-free certificate from `\bar G` alone**. The actual n9 gain `.007232253567` over G2 comes from crystal-specific support-class masses/conditional moments (`s=1` deterministic mass at levels 3,6; `s=2` at levels2,3,4,6; nearly atomic Y within classes). Since those masses/moments vary by crystal, using them is a crystal-specific test, not an all-n theorem.

---

## 2. Moment realizability, Hankel PSD, and `G3`

At each n9 level global moments `(μ, m2=μ²+v, m3)` satisfy:
`0≤μ≤L`, `v≥0`, `v≤μ(L−μ)` (Bhatia–Davis range), 2×2 Hankel `[[1,μ],[μ,m2]]` PSD (equivalent `v≥0`), and `0≤m3≤min(L²μ, Lm2)` (basic `Y∈[0,L]` constraints). All checks pass at n9 (see JSON); no moment-cone obstruction. Since any `Y` marginal on `[0,L]` is realizable by support≤3 q as above, the marginal truncated moment problem is the only constraint for distribution-free moment envelopes.

**`G3` bound (Phase32 synthesis):** using first three moments and extended Chebyshev/Hermite 2-point formula, conservative adjusted envelope gives at n9
`R2 ≥ R_J+ΣG3_adj = .006262482274 > 0`, `c3=.000695831364`, residual vs actual R2 `.000028276493` (captures 99.5505% of R2 `.006290758767`). Raw unadjusted G3 slightly exceeded actual gaps and was corrected downward; G3_adj is valid.

**Can G3 be distribution-free/all-n? No.** For any admissible moments, the sharp 3-moment lower bound is a number depending on `(μ,v,m3)`; degenerate `Y=constant` has `g=0` and `G3=0` for every moment family, so no universal positive constant follows from moment bounds alone. At n9 the moments are special and G3_adj certifies local positivity; to prove all crystals/all n one needs uniform constraints on `(μ_i,v_i,m3_i)` from KKT/hitting structure, which are not known. Higher moments alone do not change this: an adversary can concentrate at a constant Y (or approach it while matching lower moments only up to tolerance), making the Jensen gap arbitrarily small relative to R_J; only quantitative moment/energy relations can prevent it. No such relation proved.

---

## 3. Answer / exact obstruction / no-overclaim

- **barG distribution-free:** no; worst-case is exactly `G2` via all-s3 class, which at n9 gives `R_J+G2<0`. The positive n9 `barG` is a **crystal-specific** certificate (mixed support classes), not an all-n theorem.
- **G3 distribution-free:** no; moment-only envelope can be zero on degenerate Y; n9 local `G3_adj` gives positive `.006262482274`, but no universal c>0 and no all-crystal/all-n verification here.
- **Obstruction quantified:** distribution-free barG shortfall at n9 is `.000944107234` (R_J+G2); actual crystal barG margin `.006288146333`; G3_adj margin `.006262482274`, residual `.000028276493`. The gap between distribution-free and crystal-specific bars is exactly the support-class/moment structure; no KKT/moment-realizability inequality closing it is known.
- Both envelopes remain **valid lower bounds**; failing to be distribution-free does not refute R2/Rphi positivity. No counterexample to R2/Rphi; R2/Rphi remain live, unproved uniformly. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase33/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_distribution_free.py` → `outputs/01_distribution_free.json`, `outputs/01_run.log` | n9 per-level μ,v,m2,m3, G2, actual/adversarial barG, range/Hankel checks, G3_adj relation, worst-case obstruction notes |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase32 outputs/synthesis, phase33 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Any `Y∈(0,ln3)` realizable with support3 via q=(1−2t,t,t); adversary all-s3 makes barG=G2 exactly; distribution-free barG cannot exceed G2 | proof/construction | §1 |
| n9 actual barG=.027110716433 (margin .006288146); all-s3 adversarial barG=G2 sum .019878462866, R_J+G2=−.000944107234<0 | exact numeric | §1; `01_distribution_free.json` |
| n9 moments satisfy range constraints, 2×2 Hankel PSD, m3 bounds; no moment-realizability obstruction | numeric checks | §2; JSON |
| G3_adj n9 local bound R2≥.006262482274>0 (c3=.000695831364,capture99.55%, residual2.8276e−5); not distribution-free/all-n (degenerate Y gives G3=0) | Phase32 evidence + analytic obstruction | §2 |
| Uniform/all-n distribution-free theorem from barG/G3; KKT moment relation | **OPEN**, no counterexample | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
