# c7-v-w4 — Phase-20 audit: c_cap/R_full=.1149 retracted, Bellman LP equivalence, harmonic V, NO SOS/Handelman certificate, tangent C0* local only

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-131`
**Window:** 2026-12-21 18:09–18:15 EST. Write scope: `runs/phase20/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 7 candidates (`C20-01`, `E20-01`, `E20-02`, `S20-01..03`, `ALL20-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-20 material.** Two corrections with independent verification:
1. **`c_cap=.01914983` / `R_full=.11489899` for the n6 mixture `0.8H×H+0.2H2×H2` is REFUTED** (p_y double-count bug). Correct **`C_full=.199885639488`, `Lambda=.341564751682`, `target=1.206808258269`, `R_full=.403201620267`, `R_full/6=.06720027>c_H=.02708374`**. `c_cap` retracted; H remains tightest tested. Pod E root corrected.
2. **Phase-19 “no fixed C0 works at known n6 points” is overstated**; optimized **`C0*=.404881769889`** gives positive Q at known benchmarks including uniform6 `.0398916` and p_outer `.00222476`. My Phase-19 audit repeated that claim—corrected here.
**No SOS/Handelman certificate exists** (neither LP/SDP built nor solved; no dual gap/PSD/rational/separating vector). Bellman arbitrary-potential LP is equivalent to the target, not a shortcut. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Pods E/S/V only; no A/L/T.

### C20-01 — c_cap / R_full=.1149 REFUTED (independently verified)
Direct sparse W6 computation on `p_n6=.8 pH1⊗pH1+.2 pH2⊗pH2`, H1=`ker(1,2,3)`, H2=`ker(1,2,4)`, support4753, m=θ^{−6}=`.0007498995262`:
- pure H×H control: `C_full=.3455643103`, `R_full=.1625024222` matches known.
- mixture: **`C_full=.199885639488`, `Lambda=.341564751682`, `target=1.206808258269`, `R_full=.403201620267`, `R_full/n=.06720027>c_H`**; R_rep `.5023650529`, R2 `.6106945206`. My `outputs/audit_n6_mixture.out` matches Pod E corrected `02/03` files to 1e-12.
- Old `C_full=.26667963`/`R_full=.11489899` arose because rowmix entries already contained `p_y` and `add()` multiplied by `p_y` again; Phase-19 w2/lead c_cap inherited bug. Pod E w2 phase20 `01_potential_mixture.json` mix `.16250242` was pure H×H due `Tmat(H1,H1,.8)` both args H1; corrected in 02/03. **Root retracts c_cap; brief/stale w3 rows superseded; c_H restored.** λ-grid corrected: endpoints `.16250242`, λ=.1/.9 `.260634`, .2/.8 `.403202`, .3/.7 `.565798`, .4/.6 `.703028`, .5 `.758221`—endpoints min, no lower cap.

### Bellman potential — Pod E
- **E20-01 VALID finite-DAG equivalence/LP circularity:** for A `W_A=E[remaining∏C]`, B `W_B=E[remaining∏q]`, `TW=W`, `W(terminal)=1`; `V_ρ=ρ^{−(n−i)}W` gives `TV_ρ=ρ³V_ρ`, terminal1, root `Eproduct/ρ^n=exp(−R+cn)`. Any nonnegative super-solution `TV≤ρ³V, V(terminal)≥1` yields `Eproduct·V(term)≤ρ^nV(root)`; root≤1 iff `R≥cn`. Minimum root over super-solutions `=Eproduct/ρ^n`; arbitrary-V LP **circular/equivalent to target**, not independent shortcut. At `c_H=.02708374` all tested roots≤1 (LP equals exact backward harmonic ≤6e-15): p1 `.837013`; p1² `.700590`; p2 A `.819230`/B `.813225`; S20 `.861070/.855459`; p1³ `.586403`; p1⊗p2 `.685706/.680680`; H `1.0`; Hdef `.918173`; uniform `.131395`; S62 `.859173/.851871`; S65 `.843443/.836747`; p* `.863316/.854621`; p2² `.671137/.661335`; S20² `.741442/.731810`; p1⁴ `.490826`; corrected mixture A `.711868`/B `.786078`. Full indicator basis contains exact `V_ρ`; only low-dimensional feature restriction is meaningful. No strict potential/uniform proof/counterexample.
- **E20-02 VALID harmonic nonconstant V/finite negative:** n3 `V_A(x)=M0(x)/ρ³`, `V_B=Cx/ρ³`, `TV=ρ³V` identically. Ranges: H `[1,1]` constant; Hdef `[.91817,.91817]`; p1³ `[.07954,1.64022]` root `.58640`; p1⊗p2 VA `[.13215,1.35870]`/VB `[.12406,1.35545]`; S62 VA `[.31998,1.40364]`/VB `[.27252,1.40364]`; S65 VA `[.26852,1.41870]`/VB `[.24466,1.41870]`; p* VA `[.16255,1.32299]`/VB `[.14732,1.32299]`. Prefix V can exceed1 while weighted root≤1; harmonic fixes V=1 pointwise failures (p1 future x=5 triple `M=1>ρ³(p1)=.609673` ratio1.64022; V1 fails independent of c). Corrected mixture: max normalized M `1.16575` (level0 `.539926`, level3 `.587847`), C-path ratio `1.35898`, K-path `2.18418`, max Cx `.333693`, Rfull `.403202`, root B `.786078<1`. No low-degree p-independent strict V/uniform proof; no `R_full≤0` after correction.

### SOS/Handelman / tangent — Pod S
- **S20-01 VALID HONEST NULL CERTIFICATE STATUS:** **NO actual SOS/Handelman certificate, no rigorous dual gap, no separating direction/Q<0 counterexample.** w1 prospective symmetry-reduced degree-3 Handelman LP has **586 nonnegative orbit variables** (G=F7³⋊(sign×S3), order16464; orbit counts d0..3 `[1,1,20,564]`, cumulative586) but **NOT assembled/solved**: no expansion, no LP/SDP objective/status/gap/dual. w2 sparse Gram: P3 343 vars, affine dim218, rank125, 343 inequalities; Q cubic homogenized degree4; **59,340** degree-2 monomials; dense Gram symmetric entries ~1.76e9; translation-invariant 342 blocks +174 = **5,162,667** invariant quadratic variables before coordinate group; no sparse SDP run; Handelman degree-3 monomials `C(346,3)=6,843,880` not attempted. w4 full-group ambient orbits d0..6 `[1,1,20,564,38276,2501992,143834916]`, cumulative≤4 38,862 before affine ideal; symmetry alone insufficient. No PSD/rational certificate/reconstruction; root honest null.
- **S20-02 VALID LOCAL/FINITE TANGENT + KNOWN-POINT CORRECTION:** normalized `Q_C0*/m²=1−lnC0*−C_full/C0*−target`; at w3 `C0*=.404881769889`: H `.002224761133` tie p_outer `.002224761133`; H×H `.150591718695`; uniform3 `.856718363490`; p1 `.013350214758`; p2 `.161684483225`; p1³ `.607570691353`; p1⊗p2 `.463269210799`; uniform6 `.03989162`; w4 C0* .404881748688 gives H `.002224737484`, p_outer `.002224811201`. **H first-order optimal on P3 tangent cone:** analytic cubic gradient tangent LP min `∇Q(H)·d=+2.5146266578>0` (HiGHS optimal, residual≤7e-13); along minimizer t=.0001.. .05 Q rises `.002476→.117007`; H→uniform L rises `.002246→.856718`; p_t n6 ray positive min p_outer `.0022248`; SLSQP from uniform/.99H+.01uniform/random returns H or positive; 30 random vertices L `.44569–.55427`; 39 candidates positive; Phase19 15 vertices/60 mixtures/coset lines positive at C0*. No Q<0/no Rfull≤0. **Phase-19 known-point obstruction was wrong** (only C_H and arbitrary Cstar tested); C0* covers known n6 uniform6/p_outer; my Phase19 audit repeated it—corrected. Still **no global proof**: no SLSQP/multistart full Hessian at C0*, no interval B&B, no SOS/Handelman; H local/first-order only; all-n open.
- **S20-03 docs/audit:** Pod E and Pod S `PHASE20_RESULTS` present; Pod S w5 pass true/discrepancies[] with SOS/p_t gaps flagged; Pod E root retracts c_cap, corrected mixture, LP roots≤1, harmonic circularity; Pod E w5 report present. Brief/stale w3 old c_cap and w2 old mixture output superseded; no material overclaim remaining. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ.

### Verdict table
| id | object | verdict |
|---|---|---|
| C20-01 | c_cap `.01914983` / mixture R_full `.11489899` | **REFUTED/OVERCLAIM corrected**: double-count p_y; true Rfull `.4032016203`, Cfull `.1998856395`, Rfull/n `.06720027>c_H`; c_cap retracted; independent receipt matches |
| E20-01 | finite-DAG Bellman potential LP equivalence | **VALID theorem/LP circularity**: min root `=Eproduct/ρ^n`; roots≤1 tested at c_H; not independent shortcut; no uniform proof |
| E20-02 | harmonic nonconstant V / V1 failure | **VALID FINITE**: V1 fails pointwise; harmonic `TV=ρ³V` fixes weighted root≤1; corrected mixture rootB `.786078`; no strict low-degree V/Rfull≤0 |
| S20-01 | SOS/Handelman certificate | **VALID HONEST NULL**: NO actual LP/SDP certificate, no dual gap/PSD/rational, no separating Q<0; size counts only |
| S20-02 | tangent C0* local/first-order | **VALID LOCAL/FINITE + correction**: C0* passes known benchmarks incl uniform6/p_outer; H tangent LP +2.5146266578>0; no global proof/SOS/B&B; no counterexample |
| S20-03 | roots/docs/w5/Q_H² carried | **VALID DOC/AUDIT**: roots honest; c_cap retracted; SOS gap flagged; corrected mixture verified; no other pods; no Q_H²/108/Θ overclaim |
| ALL20-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); c_cap/Rfull=.1149 REFUTED→.40320>H; known-point C0 obstruction corrected; Bellman LP equivalent/open; NO SOS/Handelman cert; local tangent only; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| direct sparse n6 mixture C_full/R_full; pure H×H control | pure H×H Cfull `.3455643103014711`, Rfull `.162502422177039`; mixture Cfull `.19988563948805368`, Lambda `.34156475168167105`, target `1.206808258269659`, Rfull `.4032016202656017`, Rfull/n `.06720027004427>c_H`; matches Pod E corrected to 1e-12 | `audit_n6_mixture.out` |
| old rowmix double p_y trace | old Cfull `.26667963`/Rfull `.11489899`; corrected `.19988564/.40320162`; seed bug in Phase19 w2 rowmix/add | `probe_phase19_rowmix.py`, `probe_mix_variants.out` |

## 2. Audit conclusions
1. **c_cap/Rfull=.1149 retracted; corrected mixture Rfull=.40320162>H, so H remains tightest tested R_full/n=.02708374; c_H stands.** Independent direct computation matches Pod E correction; old w2/brief/w3 rows superseded.
2. **Finite-DAG Bellman potential LP proves only harmonic root=Eproduct/ρ^n; arbitrary-V route circular/equivalent to target; roots≤1 all tested at c_H; no uniform proof/no counterexample; harmonic V nonconstant and fixes V1; V1 failure pointwise not average.**
3. **No SOS/Handelman certificate (not assembled/solved; no dual gap/PSD/rational/separation); tangent C0* passes known benchmarks including uniform6/p_outer; H first-order local min +2.5146266578; no global proof/B&B/Hessian; no Q<0/Rfull≤0. Phase19 known-point obstruction was overstated and my prior acceptance corrected.**
4. **No Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged; no material overclaim remaining; roots present.**

## 3. Coverage
Polled phase20 dirs 18:09–18:15 EST. Pod E brief/w1–w5 + corrected files/root; Pod S lead/w1–w5/root; only E/S/V. Anything later not audited.
