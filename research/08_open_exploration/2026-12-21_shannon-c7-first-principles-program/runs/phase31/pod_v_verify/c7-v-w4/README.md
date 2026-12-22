# c7-v-w4 — Phase-31 audit: coset-simplex Fourier/quotient valid; 342 pairwise mixtures no R2/Rφ≤0/minima vertices; sharp mean+variance envelope FAILS baseline; w1_Yidist invalid/w5 old L retracted; flattening no lower R2

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-163`
Window 2026-12-21 19:27–19:33 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E31-01..02`, `S31-01..03`, `ALL31-01`) |
| [submission.md](submission.md) | full phase-31 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase31; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod S root present, Pod E root absent cutoff; Pod S w5 pass=true discrepancies.

**Coset-simplex:** all `q∈Δ343` give `p_q∈P9` exact u1 face minimizers (Fourier support K⊂A9); all343 vertices same baseline **`R2=.006290758767102833,Rφ=.429682791149,RJ=−.020822570099733,Rfull=.003175784868794,Ea=2.801243955546,target=1.649547815037,D39,H−L=.882103906111`**; uniform q=1/343 uniform F7^9 `R2=Rφ=6.3323947`. Correct row law `q(s+Kd)Wd/Z0` averaged X~q (Z0 `2.415977352616`, counts39–65, D9 total19683); single-trie valid only s=0/uniform; w2 two-row average correct. **All342 g pairwise mixtures, 19,494 evals:** any_R2_le0=false, any_Rphi_le0=false; per-g minima all t=0 vertex `R2=.006290758767103277,Rφ=.5164315747890067`; no interior lower; max R2 `1.001204752` g(3,5,6),t.5; max Rφ `1.361423108` g(1,0,0),t.5. Full343-simplex not completed; w4 quotient_opt partial log only (vertices/uniform/sampled dirs no output); no negative/no proof.

**Sharp mean+variance envelope FAILS baseline:** G(μ,v) two-point extremizer L=ln7=1.945910149; correct per-level G `[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0]`, **ΣG=.015618537452138882**; actual sum gaps `.027113328866836`; `R_J=−.020822570099733`; **RJ+ΣG=−.005204032648<0**, **c_env=−.000578225850<0**, fails c0 and c=0; loss `.011494791415` (42.40%); G not jointly convex (332/1000 midpoint violations), actual C_i interior2–3 atoms no C=1/7. **w5 earlier L=.5888626 positive lower +.0042736 RETRACTED; correct L=ln7. w1_Yidist invalid EC>1/negative Y means NOT used.** Mean+variance marginals cannot certify positive R2/c0; actual R2 `.00629`.

**Flattening:** 14,042 evals, `R2_lower_than_baseline_count=0`, `negative_R2_count=0`; best gap `.017078442202` at shear φ[[1,5],[3,3],[4,1]] rows[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],D33,R2 `.125286164`,RJ `.108207722`,Rφ `.483797850` (gap down R2 up); bestRφ `.464045191` perm not beat `.429682791`; no R2≤0/Rφ≤0; no proof. Pod S root honest; Pod E root absent cutoff; w5 pass true discrepancies; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
