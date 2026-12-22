# c7-v-w4 — Phase-31 audit: coset-simplex Fourier/quotient valid; 342 pairwise mixtures no R2/Rφ≤0 (minima vertices); sharp mean+variance envelope FAILS baseline; w1_Yidist invalid/w5 old L retracted; flattening no lower R2

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-163`
**Window:** 2026-12-21 19:27–19:33 EST. Write scope: `runs/phase31/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 6 candidates (`E31-01..02`, `S31-01..03`, `ALL31-01`).

## 0. FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in the audited phase-31 material; no Q_H² updates.** Coset-simplex: **all `q∈Δ343` give `p_q∈P9` exact u1 face minimizers** (Fourier support `K⊂A9`), all **343 vertices** share baseline `R2=.006290758767,Rφ=.429682791149,RJ=−.0208225700997,Rfull=.0031757848688`; uniform q gives uniform F7^9 `R2=Rφ=6.3323947`. **All 342 pairwise coset mixtures (`19,494` evals) have no `R2≤0/Rφ≤0`; per-g minima are all at t=0 vertices, interior raises (max R2 `1.001204752`, max Rφ `1.361423108`).** Full 343-simplex optimization not completed. **Sharp marginal mean+variance envelope FAILS to certify R2 at baseline:** correct `ΣG=.015618537452`, `R_J+ΣG=−.005204032648<0`, `c_env=−.000578225850<0`, fails c=0 and c0; mean+variance marginals alone insufficient. **w1_Yidist is invalid (EC>1/negative Y means) and NOT used; w5 earlier G with L=.5888626 gave wrong positive +.0042736 and is RETRACTED; correct L=ln7.** Flattening 14,042 evals finds **no R2 lower than baseline, 0 negative**; best gap reduced but R2 rises. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod S root present, Pod E root absent cutoff; Pod S w5 pass=true discrepancies flagged.

### E31-01 — coset quotient/Fourier proof + row-law correction
- For all `q∈Δ343`, `p_q(x)=q(Kx)/|H|` has Fourier support `K⊂A9` (K hitting) ⇒ `W^{⊗9}p_q=θ^{−9}1`, `p_q∈P9` exact u1 global face minimizer. All343 syndrome weights equal **`Z0=2.415977352616=|H|θ^{−9}`**, offset counts39–65; D9 total19683, `D0=H∩D9` size39.
- **Correct row law** at X-syndrome s: leaf weights `q(s+Kd)Wd/Z0`, X syndromes~q; a single trie with `q(Kd)Wd/Z0` is valid only s=0/uniform, **not general q**. w2 scan uses correct two-row X-average for `q=(1−t)δ0+tδg`. All343 vertices `q=δ_s` are translates and have same baseline `R2=.006290758767102833,Rφ=.429682791149,RJ=−.020822570099733,Rfull=.003175784868794,Ea=2.801243955546,target=1.649547815037,D39,H−L=.882103906111`. Note w2 “vertex Rφ `.516431574789`” is at this R2-min plane; separate n9 Rφ min `.429682791149` is another shear plane, not this K. Uniform q R2=Rφ=6.3323947. w1 343 vertex ranges R2 `.00629075877–.645138953`, Rφ `.429682791–.845117834`, RJ `−.02082257.. .527974`, Rfull `.00317578.. .718296`. **No concavity/full-simplex/negative proved.**

### E31-02 — pairwise coset mixtures negative; full simplex incomplete
- w2 all342 g, t grid21 + bounded Brent per g (`xatol2e−5,maxiter18`, 36 extra/g) = **19,494 evals**: `any_R2_le0=false`, `any_Rphi_le0=false`; **per-g minima all at t=0 vertex** `R2=.006290758767103277,Rφ=.5164315747890067`; no interior lower. Overall per-g max R2 `1.001204752295` at g=(3,5,6),t=.5; max Rφ `1.361423107694` at g=(1,0,0),t=.5. Pairwise mixtures raise interior values.
- **Full343-simplex not completed by w2.** w4 `quotient_opt.log` partial: vertex subset R2 all `.006290758767`, Rφ `.5164315748`; uniform_q R2 `6.332394697`,Rφ `6.65939602`; sampled dirs t=.1/.3/1/3 R2 `4.05–6.09`,Rφ `4.51–6.44`; no output JSON. No negative/no new lower; finite nonexhaustive; no proof.

### S31-01 — sharp marginal mean+variance envelope FAILS at baseline
- `Y=−lnC∈[0,L=ln7=1.945910149]`; `g=E[Y]+lnE[e^{−Y}]=E[−lnC]+lnEC≥0`; `R2=R_J+Σg`. Sharp two-point extremizer `G(μ,v)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, `d=L−μ`, `0≤v≤μd`; `P(Y=L)=v/(d²+v)`, `a=μ−v/d`; Chebyshev `{1,y,y²,e^{−y}}` Wronskian `−2e^{−y}≠0`; sharp/equality condition.
- At baseline correct per-level `G=[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0]`, **`ΣG=.015618537452138882`**; actual sum gaps `Σg=.027113328866836317`; `R_J=−.020822570099733095`, `R2=.006290758767103277`, `c0=R2/9=.0006989731963448`; **`R_J+ΣG=−.005204032647594213<0`**, **`c_env=(ΣG+R_J)/9=−.00057822584973259<0`**; fails c=0 and c0; loss `Σ(g−G)=.011494791414697` (**42.40%** actual gap); actual C_i laws 2–3 interior atoms, no mass at C=1/7; G strict at i1,i2,i3,i5; G not jointly convex (Hessian indefinite; 332/1000 midpoint violations). **Mean+variance marginals cannot certify positive R2 or c0; no all-n proof; actual R2 positive `.00629`.**
- **Corrections:** w5 earlier L=.5888626 gave wrong `ΣG=.025096188` and claimed positive lower bound `+.0042736` — **RETRACTED**; correct L=ln7; w2/w3 correct. **w1_Yidist invalid (EC>1, negative Y means for i≥1) and NOT used** (w5 discrepancy).

### S31-02 — flattening/local search negative
- **14,042 evaluations** (162 single-entry edits, 41 hitting; 5000 random perms; 3000 perm gap hillclimb; 1000 random shear; 2500 shear gap SA; 2500 full gap SA). Baseline validated `R2=.006290758767103277,RJ=−.020822570099733,Rφ=.516431574789006,gap_sum=.027113328866836`; EC `[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]`, VarC `[0,.00291124,.017149738,.000967942,0,.008539103,0,0,0]`.
- **`R2_lower_than_baseline_count=0`, `negative_R2_count=0`, best R2 baseline.** Best gap `.017078442202` at shear φ `[[1,5],[3,3],[4,1]]`, K rows `[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]`, D33,A33,RJ `.108207721679`,R2 `.125286163881`,Rφ `.483797849567`: gap lowered `.010035` but R2 rises. Best Rφ `.464045191372` perm `[6,1,0,2,3,4,5,7,8]`, R2 `.261294197`, not beat `.429682791`. No R2≤0/Rφ≤0; finite local; no proof.

### S31-03 — docs/roots/Q_H²
- Pod S `PHASE31_RESULTS.md` present honest: sharp envelope fails baseline (ΣG `.015618537452`, RJ+ΣG `−.005204032648<0`, c_env `−.00057822585<0`, fails c0), actual R2 `.006290758767`; G sharp two-point; flattening14,042 no lower R2/no negative; **w1_Yidist INVALID not used; w5 old L retracted**; w2/w3 correct; w5 final **pass=true, audit_complete=true**, discrepancies record w1 invalidity and corrected L; no finite-only Θ.
- Pod E root **absent at cutoff19:30:22**; workers w1 quotient,w2 pairwise coset scan,w3 theory,w4 partial quotient_opt log, w5 PTC report present; no Pod E root. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. No material overclaim in final Pod S root; w1_Yidist erroneous/w5 old L retracted accurately; Pod E root pending; no negative found.

### Verdict table
| id | object | verdict |
|---|---|---|
| E31-01 | coset Fourier/quotient/vertices | **VALID DERIVATION + row-law correction**: all q `p_q∈P9`; 343 vertices baseline R2 `.006290758767`/Rφ `.429682791`; uniform q R2=Rφ `6.3323947`; single-trie invalid general q, w2 two-row average correct; no negative/full-simplex proof |
| E31-02 | pairwise coset mixtures | **VALID FINITE NEGATIVE**: 342g/19,494 evals no R2/Rφ≤0; per-g minima t0 vertices `.006290758767/.516431574789`; interior max `1.001205/1.361423`; full343-simplex incomplete; no proof |
| S31-01 | sharp mean+variance envelope | **VALID SHARP ENVELOPE FAILURE**: correct L=ln7, ΣG `.015618537452`, RJ+ΣG `−.005204032648<0`, c_env `−.000578226<0`, fails c0/c=0; cannot certify positive R2; w5 old L `.58886` retracted, w1_Yidist invalid; no counterexample/Θ |
| S31-02 | flattening/local search | **VALID NEGATIVE**: 14,042 evals lower R2 count0/negative0; best gap `.0170784` at R2 `.125286` (gap down R2 up); best Rφ `.464045` positive not beat `.429682791`; no R2/Rφ≤0/no proof |
| S31-03 | docs/roots/corrections/Q_H² | **VALID DOC AUDIT**: Pod S root honest (envelope fails; w1_Yidist invalid; w5 old L retracted; w5 pass true discrepancies); Pod E root absent cutoff; full simplex pending; no Q_H²/108/Θ overclaim |
| ALL31-01 | FINAL | **OPEN / NO COMPLETE PROOF OR COUNTEREXAMPLE FOR Θ(C7); coset quotient/Fourier valid; 342 pairwise mixtures no R2/Rφ≤0/minima vertices; sharp envelope FAILS baseline RJ+ΣG `−.005204<0`, c_env `−.000578<0`; w1_Yidist invalid/w5 old L retracted; flattening no lower R2/no negative; no R2/Rφ≤0; no Θ bound** |

## 1. Receipt
Read-only verification: envelope correct L=ln7 `ΣG=.015618537452`, `RJ+ΣG=−.005204032648`, `c_env=−.00057822585`; old L=.58886 `.025096` positive `.0042736` retracted; w1_Yidist invalid EC>1/negative Y not used; flattening 14,042 lowerR2=0 negative=0; w5 pass true. Pod E w2 pairwise342g/19,494 evals any R2/Rφ≤0 false, minima t0 vertices `.006290758767/.516431574789`, max `1.001204752/1.361423108`; full simplex incomplete. No negative/no proof.

## 2. Audit conclusions
1. **Coset-simplex: Fourier proof p_q∈P9 for all q; 343 vertices identical baseline; uniform q high; correct row law two-row average; 342 pairwise mixtures no R2/Rφ≤0, minima at vertices; full343-simplex not completed; no proof/negative.**
2. **Sharp G(μ,v) with L=ln7 fails baseline: ΣG .0156185 < −RJ .0208226; R_J+ΣG=−.005204<0; c_env−.000578<0; mean+variance marginals insufficient; old w5 L=.58886/w1_Yidist invalid/wrong retracted/not used; actual R2 .00629 positive.**
3. **Flattening 14,042 evals no R2 lower than baseline/0 negative; best gap `.017078` at R2 `.125286` gap down R2 up; bestRφ `.464045` not beat `.429682791`; no R2/Rφ≤0.**
4. **Pod S root present honest with corrections; Pod E root absent cutoff; w5 pass true discrepancies; no Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged.**

## 3. Coverage
Polled phase31 dirs 19:27–19:33 EST. Pod E brief/w1–w5; Pod S lead/w1–w5/root; only E/S/V. Anything later not audited.
