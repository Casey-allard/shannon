# POD E REPORT — Phase 32 (goal round 31): L=ln3 sharp G short .000944 at n9; support-conditioned barG closes n9 (.006288 margin) and all13 tested crystals

**Program:** Shannon C7 first-principles program · **Phase:** 32 (goal round 31)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-164`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Root L=ln3 mean+variance envelope insufficient at n9

`Y_i=−ln C_i∈[0,ln3]`, `g_i=E Y_i+ln E e^{-Y_i}`, `R2=R_J+Σg_i`. Sharp
`G(μ,v;L)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, d=L−μ, verified (LP err≤5.7e−8).
n9 best-R2: R_J `−.0208225701`, R2 `+.006290758767`, actual gap
`.027113328867`; **ΣG=`.019878462866`**, **R_J+ΣG `−.000944107234<0`** short
`.000944107234`. Per-level EC `[.650216817,.819798773,.610892988,
.818746807,1,.735823056,1,1,1]`; μ `[.430449407,.201015804,.510114941,
.200706920,0,.313551502,0,0,0]`; VarY `[0,.004798711,.029922283,.001457489,
0,.012613254,0,0,0]`; g `[0,.002319437,.017281464,.000726528,0,.006785900,
0,0,0]`; G `[0,.001819287,.012555849,.000552130,0,.004951196,0,0,0]`.
Levels5,7,8,9 deterministic; active levels max support3 → per-level L_i=ln3
identical (no closure). Naive class sum `Σw_sG_s=.0000172` weak.

## 2. Support-conditioned barG valid; closes n9 and all13 crystals

Within support class s∈{1,2,3}, Y∈[0,ln s], conditional μ_s,v_s,
`G_s=G(μ_s,v_s;ln s)≤g_s=μ_s+ln E_s[e^{−Y}]`. Then
`barG_i=μ_i+lnΣ_s mass_{i,s}exp(G_{i,s}−μ_{i,s})`
`≤μ_i+lnΣ_s mass_{i,s}E_{i,s}[e^{−Y}]=g_i`. Valid; retains between-class
mean variation.

**n9:** ΣbarG=`.027110716433` (only `2.6124e−6` below actual gap),
**R_J+ΣbarG=`.006288146333>0`** ⇒ certifies **R2≥.006288146333>0** at n9
(float64; no interval cert). Gcond per level `[0,.002319436706,
.017281463891,.000723915955,0,.006785899881,0,0,0]`; residual only level4
support2 internal variance (`Y≈.228692/.248042`); other conditional
variances≈0.

**w4 all13 tested crystals:** `R_J+ΣbarG>0` all, `any_Gcond_gt_g=False`, no
negatives: n9best `+.006288146333` (min); n6 K* `+.030747108`; n15
K*+n9best `+.037035254`; n12 K*+K* `+.061494216`; n9 K*+line `+.111998319`;
n6 K `+.190253473`; n9 K6+line `+.271504684`; n12 K6+K* `+.221000581`; n12
K6+K6 `+.380506946`; n15 K6+n9best `+.196541619`; n15 K*+K*+line
`+.142745427`; n9 3lines `+.243753633`; H n3 `+.081251211`. So barG certifies
R2 positive at every tested crystal.

## 3. Audit flags / missing

**w2 naive stratified `G_stratified` exceeds actual gap/g** (w5: `.036474842212>gap`; safe_bounds.stratified=True WRONG); w2 flagged it and corrected via script05 valid support-conditioned Gcond matching n9 `.027110716433`/RJ+`.006288146333`. w2/w5 docs present; w5 PTC **PASS 2/2**, independently recomputed base ΣG `.019878462865947` short `.000944107234`, valid support Gcond `.027110716433≤gap .027113328868` residual `2.61e−6`, RJ+`.006288146333>0`, all13 w4 positive, flagged w2 invalid stratified. **Not a uniform all-n proof:**
class masses/moments are crystal-specific; no distribution-free support
bound/uniform c/interval cert. Missing universal `Σg≥c n` / R2≥c n /
Rphi≥c n, crystal-independent support bound/interval cert. No R2/Rphi
counterexample; R_J/R_full already refuted; H−L positive; no unconditional
Theta bound; no invalid support-E L. If uniform R2≥c n or Rphi≥c n proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; EOH out of scope.
