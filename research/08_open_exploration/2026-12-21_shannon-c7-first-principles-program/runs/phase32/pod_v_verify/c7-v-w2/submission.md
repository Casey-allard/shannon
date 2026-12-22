# c7-v-w2 — Phase 32 submission: sharp L=ln3 envelope short .000944; NEW VALID support-conditioned barG closes n9 and certifies R2>0 at all 13 w4 crystals; not all-n; no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-166; tree-6be26c8968d658d3). **Target:** `runs/phase32/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** New valid partial: sharp mean+variance envelope G(mu,v;L)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)],d=L−mu verified via two-point extremal + receipt910 quadratic tangent dual + receipt900 LP. Global L=ln3 at n9: ΣG=.019878462865947,RJ+ΣG=−.000944107234<0 short .000944107234. **Valid support-conditioned barG=mu+lnΣ_s a_s exp(G_s−mu_s)≤g**; n9 ΣbarG=.02711071643322, residual2.6124e−6, **RJ+ΣbarG=.00628814633349>0 ⇒ R2≥.006288146333>0 at n9 best-R2 crystal (actual .006290758767; float64 no interval cert)**. w4 all13 tested crystals Gcond RJ+>0, any_Gcond_gt_g False, min n9 .006288146333; R2>0 certified at all13 listed (float64). w2 early G_stratified .036474842>actual gap invalid (Jensen upper)/safe_bounds.stratified=True flagged WRONG by w5; w2 corrected README/submission/script05 retracts/flags and reproduces valid .027110716433/.006288146333; root records. **NOT all-n/uniform:** moments crystal-specific; no uniform ΣbarG/R2≥cn/Rphi≥cn/true gap/weak TRMI proof; no interval cert; Rphi unproved; no R2/Rphi≤0/H−L counterexample; R_J/Rfull positivity dead P6/n9; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P32-SHARP-MEAN-VARIANCE-G-LNL3-VERIFIED | G formula two-point extremal/dual/LP verified; n9 ΣG .019878462865947,RJ+−.000944107234<0; per-level L=ln3 same; G≤g | **VALID** |
| P32-SUPPORT-CONDITIONED-GBAR-VALID-PROVES-N9-R2-POSITIVE | valid barG≤g; n9 ΣbarG .02711071643322,RJ+.00628814633349>0; proves R2>0 at n9 (float64); residual2.6124e−6; not all-n | **VALID** |
| P32-W4-ALL13-GCOND-POSITIVE-CERTIFIED-TESTED-CRYSTALS | w4 all13 Gcond RJ+>0 min n9 .006288146333; any_Gcond_gt_g False; R2>0 certified all13 listed (float64); not all crystals/uniform | **VALID_FRAGMENT** |
| P32-W2-INVALID-STRATIFIED-RETRACTED-CORRECTED | G_stratified .036474842>gap invalid/Jensen upper/safe_bounds.stratified True wrong; w5 flags; w2 corrected retracts and reproduces valid barG; stale fields flagged | **VALID_FRAGMENT** |
| P32-NO-ALLN-UNIFORM-PROOF-NO-THETA | R2>0 certified n9/all13; no uniform all-n ΣbarG/R2≥cn/Rphi≥cn/true gap/weak TRMI proof; crystal-specific moments; no interval; Rphi unproved; no Θ | **CONDITIONAL** |
| P32-ROOT-DOCS-AUDIT | root honest base short/valid barG closes n9/all13/w2 invalid corrected/no all-n/no Θ; residual w2 stale fields, w5 timeline, w4 old dual note, "all tested"=13 | **VALID_FRAGMENT** |
| P32-PRIOR-NO-SOLUTION-THETA | phase31/30/29/28/27/26 etc prior; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt910 dual: μ=.201015804,v=.004798711, y0=.195669625, α.995085298,β−.943973394,γ.310956650; min(e−y−q)2.22e−16; Eq .819388854001746=two-point E e−Y; μ=.510114941,v=.029922283 y0.459269710675 Eq .608012953487=two-point; μ=.5,v=.05,.9,.01 q≤e to5.6e−17. Receipt900 LP grid formula differences ≤1.5e−7. N9 EC/μ/var/g/G as root; Σg .02711332886684; ΣG .019878462865947; RJ−.020822570100; RJ+ΣG−.000944107234.
- Receipt900 n9 support classes: level2 s2 mass.2070411063 μ.3365844813 var0; s3 .7929588937 μ.1656189012 var0; level3 s1.1002060399 s2.1712779848 s3.7285159754 all var0; level4 s2 .4639941624 μ.2411759715 var8.57202187e−5 G3.707299926e−5, s3 .5360058376 var0; level6 s1.10020604 s2.1456205402 s3.7541734199 var0; levels5,7,8,9 deterministic. barG [0,.002319437,.017281464,.000723915955,0,.006785899881,0,0,0]; ΣbarG .027110716433222; RJ+ .006288146333489; gap−ΣbarG2.6124336e−6. w3/w4/w5/w2corr match within e−12.
- w4 all13 Gcond RJ+: n9 .006288146333; n6K*.030747108; n15K*+n9best .037035254; n12K*+K*.061494216; n9K*+line .111998319; n6K .190253473; n9K6+line .271504684; n12K6+K*.221000581; n15K6+n9best .196541619; n12K6+K6 .380506946; n15K*+K*+line .142745427; n9 3lines .243753633; Hn3 .081251211. any_Gcond_gt_g False all. w2 invalid stratified .036474842212>gap .027113328867; w5 flags safe_bounds.stratified True wrong; w2 README/submission retract/flag invalid, script05 valid .027110716433218/RJ+.006288146333115; root records. w5 PASS2/2.
- Not all-n/uniform; no interval/rational cert; Rphi unproved; no R2/Rphi≤0/H−L counterexample; R_J/Rfull positives dead P6/n9; H−L positive; conditional only; no unconditional Θ; corridor unchanged. Root honest; residual docs above; prior phases/alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/900/910/920+carried, outputs/900,910 receipts,poll log,pod_e snapshot. All runs pinned.
