# c7-v-w4 — Phase-29 audit: n12 4D hitting R2/Rφ all positive; best n12 R2 +.061494 direct (verified), newer w4 shear +.0527025; R_J/R_full negative again; no proof/no counterexample

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-157`
**Window:** 2026-12-21 19:15–19:18 EST. Write scope: `runs/phase29/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 5 candidates (`E29-01..02`, `S29-01..02`, `ALL29-01`).

## 0. FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in the audited phase-29 material; no Q_H² updates.** For n12 4D hitting `K≤F7^12`, every sampled plane is an exact P12 u1 minimizer (`K` size2401 all nonzero hit `{3,4}`, `K⊥` size `7^8=5,764,801`, `W^{⊗12}p=θ^{−12}1`, `m=5.6234929939e−7`, actual `H−L=8ln7−12lnθ=1.1761385414818104`), and **R2/Rφ stay positive on all scans — no R2≤0 or Rφ≤0 counterexample**. **Best n12 R2 `+.061494215949902` at K\*⊕K\*** (independently verified by tensor additivity) and best n12 Rφ `+.633175904380` at K\*+line+line; but **newer w4 shear search finds lower positive n12 minima R2 `+.05270254020037` (K\*+K\*_shear312) and Rφ `+.61714443535329` (K6+line+line_shear123)** — Pod E root n12 minima `.0614942/.633176` are outdated/superseded by these lower positive values. n12 minima remain **above** Phase28 n9 minima (R2 `.00629075877`, Rφ `.429682791`); no crossing. **R_J `−.040796239919<0` at K\*⊕K\*** and R_full negative at K6⊕K6/K6⊕K\*; those positivity routes remain dead, **not H−L/TRMI/Θ**. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 early pass=false pending w4/w2 outputs (w2 later present, w4 absent).

### E29-01 — n12 direct sums independently verified additive
- **My independent `outputs/audit_n12_direct.out`** (tensor additivity from independent Phase27 n6/n3 receipts) matches Pod E w1/w4 to ≤9e−16:
  - **K\*⊕K\***: `R2=.06149421594990212`, `Rφ=.6563891569455365`, **`R_J=−.04079623991938863`**, `Rfull=.09634222215709354`, `Cfull=.11288598027214683`, `Ea=3.5407831152117573`, target `2.0850347716605526`, `D121`, `H−L=1.1761385414818104`.
  - **K6⊕K6**: R2 `.380506946052334`, Rφ `.65764010111857`, R_J `.211297533798824`, **Rfull `−.130694001636292`**, Cfull `.106540790937927`, Ea `4.024574377978712`, target `2.369921355298236`, D169.
  - **K6⊕K\***: R2 `.22100058100111805`, Rφ `.6570146290320532`, R_J `.08525064693971768`, **Rfull `−.01717588973959923`**, Cfull `.10966750486811361`, Ea `3.7826787465952343`, target `2.2274780634793943`, D143.
  - **K\*+line+line**: R2 `.19324953015225643`, Rφ `.6331759043800694`, R_J `.14210430221761106`, Rfull `.21067353325585214`, D99.
- All `R2/Rφ` positive; **R_J negative at K\*⊕K\***; **R_full negative at K6⊕K6/K6⊕K\***; H−L positive `1.17613854`; kills only those relaxation positivity, not H−L/TRMI/Θ. w1 direct sums D169/121/143/117 verified; n9shear⊕L3 R2 `.08754197`/Rφ `.66892224` positive.

### E29-02 — Pod E n12 search; root minima superseded by w4 shear
- **w2 132 n12 hitting planes** (4 shear9+124 greedy+4 direct): `any_R2_le0=false`, `any_Rphi_le0=false`; min R2 `+.061494215949902`/min Rφ `+.656389156946` at K\*⊕K\* (D121, Ea `3.540783115212`, target `2.085034771661`, R_J `−.040796239919` the only R_J≤0 plane, Rfull `.096342222157`); min R_full `−.274558079785` greedy_66; R_full≤0 on 125/132. w4 14 independent random n12 planes R2 `.297–.737` all R2/Rφ positive; w3 12 evaluated random twists min R2 `.383633561738`, min Rφ `.834098222187`.
- **Pod E root reports best n12 R2 `.0614942`/Rφ `.633176`, BUT newer w4 shear_search (693 shears evaluated, 798 hits) finds lower positive minima:** min R2 **`+.052702540200370684`** at K\*+K\*_shear312 basis `[[4,2,1,4,3,0,0..],[4,3,1,1,0,2,0..],[0..,4,2,1,4,3,0],[0..,4,3,1,3,0,2]]`, D121, E `3.540783115212`, m `5.6234929939e−7`, Kperp `5764801`, Cfull `.112885980272`, Rfull `.096342222157`, R2 `.052702540200`, Rφ `.655616628668`, hitting true; min Rφ **`+.6171444353532904`** at K6+line+line_shear123 basis `[[1,1,2,4,6,1,0..],[5,3,2,1,5,0,0..],[0..,1,2,3,0,0,0],[0..,0,0,0,1,2,3]]`, D99, E `3.29888748383`, target `1.94259147984`, Cfull `.116104455676`, Rfull `.210673533256`, R2 `.333537474830`, Rφ `.617144435353`, hitting true; `negative_R2=[]`, `negative_Rphi=[]`.
- **Root n12 minima `.061494/.633176` outdated/superseded by w4 lower positive `.05270254/.61714444`; still no R2/Rφ≤0.** n12 minima > n9 minima R2 `.00629075877`/Rφ `.429682791`; no crossing. Nonexhaustive; no proof/Θ.

### S29-01 — Pod S w2/w3 n12 shears/direct/products
- `K12=K9×0+span{(u,L)}`, L=(1,2,3): all `7^6=117649` cosets per K9 are hitting; **sampled/hillclimbed 1745 evaluations** per K9 bestR2. u=0 gives R2 `.08754196985575646`, Rφ `.6689222377442259`, R_J `.060428640989`, D117; best R2/Rφ both u0 (no shear improvement in sampled 1745); best R_J u `[0,2,0,0,0,0]` `.034997508545`; no R2≤0/Rφ≤0; no lower than direct K\*⊕K\* `.061494` on this sampled shear family; **no exhaustive 117649 shears**.
- w3 direct products additive: lead×lead R2 `.380506946052`/Rφ `.657640101118`/R_J `.211297533798`/Rfull `−.130694001637`; K\*×K\* R2 `.0614942159499`/Rφ `.656389156945`/R_J `−.040796239919`/Rfull `.096342222157`; lead×K\* R2 `.221000581001`/Rφ `.657014629032`/Rfull `−.017175889740`. r1_shear_probes n9 lead split 20 shears R2 range `.397350346675–.446580823199`, Rφ `.669880288691–.709185490552`, Rfull `−.1752595..−.0634640`, R_J `.2655433.. .3024950` all positive R2/Rφ; min row u `[6,1,4,0,6,3,4,3,2]` R2 `.3973503`, Rφ `.6698803`, Rfull `−.0963101`, R_J `.2655433`. **w4 output absent cutoff; w5 early pass=false pending w4/w2 outputs** (w2 present later, un-audited by w5). Valid finite negative/positive samples; no proof/no counterexample.

### S29-02 — docs/roots/Q_H²
- Pod E `PHASE29_RESULTS.md/json` present honest: no n12 R2/Rφ≤0; w2 132 planes min values above; w4 14 random positive; w3 twists positive; direct sums additive; no crossing n9 minima; no proof. **Root n12 min R2 `.0614942`/min Rφ `.633176` outdated/superseded by w4 shear_search later `+.0527025402`/`+.6171444354` (both positive; neg lists empty), so no-R2/Rφ-negative conclusion remains.**
- Pod S `PHASE29_RESULTS` root **absent at cutoff19:17:02**; w2 shear output, w3 theory, w1 direct-product scripts present; w4 output absent; **w5 early pass=false, audit_complete=false pending w1/w2/w4 outputs** (w2 arrived later; w4 absent); Pod S direct-product/shear results consistent with Pod E.
- No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. No material overclaim in Pod E root except not-cross-updated n12 minima superseded by w4 positive lower; root honest. Pod S w5 pending accurately flagged; Pod S root absent.

### Verdict table
| id | object | verdict |
|---|---|---|
| E29-01 | n12 direct sums | **VALID EXACT/ADDITIVE (independently verified)**: K\*⊕K\* R2 `.06149421595`, Rφ `.65638915695`, R_J `−.040796<0`, Rfull `.096342`; K6⊕K6 R2 `.380507`/Rφ `.65764`/Rfull `−.130694`; K6⊕K\* R2 `.221001`/Rfull `−.017176`; K\*+line+line Rφ `.633176`; H−L `1.17613854`; no R2/Rφ≤0 |
| E29-02 | Pod E n12 search/new w4 shear minima | **VALID FINITE NEGATIVE for R2/Rφ**: 132 planes no R2/Rφ≤0, min R2 `.0614942`; newer w4 shear `+.0527025402` K\*+K\*_shear312 / `+.6171444354` K6+line+line_shear123, root `.061494/.633176` superseded positive; no n12 improvement on n9; no proof |
| S29-01 | Pod S w2/w3 shears/direct | **VALID FINITE NEGATIVE/POSITIVE SAMPLES**: sampled 1745 K12 shears u0 best R2 `.08754197`/Rφ `.66892224`; no lower than direct; direct products additive positive R2/Rφ; r1 probes positive R2/Rφ; w4 absent, w5 early pending; no R2/Rφ≤0/no proof |
| S29-02 | roots/docs/Q_H² carried | **VALID DOC AUDIT**: Pod E root honest/no n12 R2/Rφ negative but n12 minima superseded by w4 lower positive; Pod S root absent; w5 early pass false pending w4/w2; no Q_H²/108/Θ overclaim |
| ALL29-01 | FINAL | **OPEN / NO COMPLETE PROOF OR COUNTEREXAMPLE FOR Θ(C7); n12 R2/Rφ all positive; best n12 R2 `+.06149421595` direct K\*⊕K\* (verified) and newer `+.0527025402` w4 shear; best n12 Rφ `+.6171444354`; R_J `−.040796<0` at K\*⊕K\*, Rfull negative; H−L `+1.17613854`; no R2/Rφ≤0; n12 minima > n9; no Θ bound** |

## 1. Independent receipt (`outputs/audit_n12_direct.out`)
Tensor-additive verification from independent n6/n3 receipts: K\*⊕K\* `R2 .06149421594990212`, `Rφ .6563891569455365`, `R_J −.04079623991938863`, `Rfull .09634222215709354`, `Cfull .11288598027214683`, `Ea 3.5407831152117573`, target `2.0850347716605526`, `H−L 1.1761385414818104`; K6⊕K6 `R2 .380506946052334`, `Rφ .65764010111857`, `Rfull −.130694001636292`; K6⊕K\* `R2 .22100058100111805`, `Rφ .6570146290320532`, `Rfull −.01717588973959923`; K\*+line+line `R2 .19324953015225643`, `Rφ .6331759043800694`, `Rfull .21067353325585214`. Matches Pod E w1/w4 ≤9e−16.

## 2. Audit conclusions
1. **n12 4D hitting crystals: R2/Rφ positive on all Pod E w2 132 planes, w4 14 random, w3 12 twists, w1 direct sums, Pod S sampled 1745 K12 shears and direct products; no R2≤0/Rφ≤0 counterexample; no all-n proof.**
2. **Best n12 R2 `.06149421595` at K\*⊕K\* independently verified; newer w4 shear minima `+.0527025402` (R2), `+.6171444354` (Rφ) lower positive supersede Pod E root `.061494/.633176`; n12 minima remain > n9 `.00629076/.4296828`; no crossing.**
3. **R_J negative at K\*⊕K\* `−.040796239919` and at n12 w4 best-R2? (record RJ not shown; n6/n9 already negative); R_full negative at K6⊕K6/K6⊕K\*; those positivity routes dead at global crystals; H−L positive `1.17613854`; R2/Rφ survive; no H−L/TRMI/Θ counterexample.**
4. **Pod E root present honest but n12 minima outdated; Pod S root absent cutoff; w5 early pass=false pending w4/w2 outputs (w2 present later, w4 absent); no Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged.**

## 3. Coverage
Polled phase29 dirs 19:15–19:18 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5; only E/S/V. Anything later not audited.
