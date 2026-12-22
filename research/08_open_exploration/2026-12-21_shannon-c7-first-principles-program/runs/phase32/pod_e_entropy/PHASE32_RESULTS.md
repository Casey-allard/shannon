# PHASE 32 RESULTS — Pod E: sharp L=ln3 mean+variance envelope short .000944 at n9; support-conditioned envelope closes n9 and certifies all tested crystals

**Program:** Shannon C7 first-principles program · **Phase:** 32 (goal round 31)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-164`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **Root reproduced: with L=ln3, sharp marginal mean+variance envelope is
   still short at n9 best-R2 shear.** `ΣG=.019878462865945`, actual gap
   `.027113328867`, `−R_J=.020822570100`; **`R_J+ΣG=−.000944107234<0`**,
   shortfall `.000944107234`. Formula
   `G(μ,v;L)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, d=L−μ, verified sharp by
   w2/w3 (LP audit error ≤5.7e−8) and two-point residual ≤2.7e−16.
2. **n9 baseline per-level data (w1/w3/w4):** EC
   `[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]`;
   μ=E Y `[.430449407,.201015804,.510114941,.200706920,0,.313551502,0,0,0]`;
   VarY `[0,.004798711,.029922283,.001457489,0,.012613254,0,0,0]`;
   g `[0,.002319437,.017281464,.000726528,0,.006785900,0,0,0]`;
   G_L3 `[0,.001819287,.012555849,.000552130,0,.004951196,0,0,0]`.
   Levels5,7,8,9 deterministic; all variable levels max support3, so
   per-level L_i=ln(max s_i)=ln3 gives **no improvement** (identical ΣG).
   Naive class sum `Σ_s w_s G_s=.0000172` is too weak (w1).
3. **NEW VALID support-conditioned envelope CLOSES n9 (w3/w4).** Partition
   each coordinate's prefixes by support size s∈{1,2,3}; within class s,
   `Y=−ln C∈[0,ln s]`, conditional mean μ_s, variance v_s,
   `G_s=G(μ_s,v_s;ln s)≤g_s=μ_s+ln E_s[e^{−Y}]`. Then
   **`barG_i=μ_i+ln Σ_s mass_{i,s} exp(G_{i,s}−μ_{i,s})`**
   `≤ μ_i+ln Σ_s mass_{i,s} E_{i,s}[e^{−Y}]=g_i`. This is a valid lower bound
   (uses exp of conditional mean minus G; retains between-class mean
   variation, unlike naive Σw_sG_s).
   At n9: **`ΣbarG=.027110716433`** (only `2.6124e−6` below actual gap
   `.027113328867`), **`R_J+ΣbarG=+.006288146333>0`** ⇒ certifies
   **R2≥.006288146333>0** at n9 best-R2 crystal (float64; no interval cert).
   Residual is only level4 support2 internal variance
   (`Y≈.228692/.248042`); conditional variances otherwise ≈0/zero.
4. **w4 support-conditioned all-crystal test:** `R_J+ΣbarG >0` for ALL 13
   tested crystals, `any_Gcond_gt_g=False` everywhere, negative list empty:
   n9best `+.006288146333` (min); n6 K* `+.030747108`; n15 K*+n9best
   `+.037035254`; n12 K*+K* `+.061494216`; n9 K*+line `+.111998319`; n6 K
   `+.190253473`; n9 K6+line `+.271504684`; n12 K6+K* `+.221000581`; n12
   K6+K6 `+.380506946`; n15 K6+n9best `+.196541619`; n15 K*+K*+line
   `+.142745427`; n9 3lines `+.243753633`; H n3 `+.081251211`. All margins
   strictly positive; min n9 `.006288146333`.
5. **w2 audit flag:** w2's `G_stratified` exceeds actual g at some levels
   (level2 .002918>.002319) because its conditional class means/moments are
   inconsistent with w3/w4 (e.g. level2 s2 μ .069687 vs w3 .336584); w2 stratified values NOT accepted. w2 later corrected: README/submission written; script05 independently verified valid support-conditioned n9 sumGcond .027110716433/RJ+ .006288146333; w2 global baseline matches. w5 flagged w2 invalid G_stratified=.036474842212>actual gap and safe_bounds.stratified=True WRONG; w2 corrected/flagged. w4/w3 valid support-conditioned results authoritative.
6. **Not a uniform all-n proof:** support-class masses/conditional moments
   are crystal-specific; no uniform lower bound or interval certificate. No
   R2/Rphi counterexample; R2/Rphi positivity at tested crystals certified by
   barG (conditional on float arithmetic), but all-n `c n` gap remains open.
   R_J/R_full positivity already refuted; H−L positive; no unconditional
   Theta bound.

## 1. Status / missing / audit

w1 exact per-level/global G/per-level L_i; w3 valid barG derivation/n9;
w4 all-crystal barG table/docs updated; w2 corrected support-conditioned result matches; w5 PTC **PASS 2/2** docs present (`envelope.n9_baseline`; `audit.phase32_member_claims`), independently verified n9 support Gcond .027110716433/RJ+ .006288146333, all13 w4 RJ+ positive, and flagged w2 invalid G_stratified .036474842212>gap/safe_bounds.stratified=True WRONG (w2 corrected/flagged). All w1–w5 docs present. Missing: uniform all-n proof `Σg≥c n` / R2≥c n / Rphi≥c n; support-aware universal bound with crystal-independent class masses; interval/rational cert. No invalid support-E L. If uniform
R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via
Phase-7. Global certification unchanged: K1 n=2 `.092765173` gap
`.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged;
EOH out of scope.
