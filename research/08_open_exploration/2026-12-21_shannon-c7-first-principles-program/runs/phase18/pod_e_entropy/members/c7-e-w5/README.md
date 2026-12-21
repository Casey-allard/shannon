# c7-e-w5 — Phase 18: independent evaluator for `R_J`, `R_full/C_full`; validity, non-order, tensor and search audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-123` (phase 18).
**Harness status:** `PASS`, **6/6 checks** (`outputs/ptc_phase18_report.json/.txt`).
**Status:** `partial` — independent per-level/path evaluator for `R_J`,
`R_full=−ln C_full−target`, `C_full=Σ_x p_xΣ_yK_x(y)²`, plus R2/R_phi/R_rep/gap
verified. **Known minimum H u1: `R_J=R_full=.0812512111`**; all five bounds
positive on all 19 rows; no negative `R_J`/`R_full` found. `R_full` is a
**valid** lower bound on `H−L` (full-row Rényi-2+Jensen), **not ordered vs R2**
in general; earlier w3 sign-reversed "counterexample" corrected.
No unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase18_harness}.py`,
`outputs/ptc_phase18_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase18_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: `K_x(y)=p_yW_xy/m`; `q_i=Pr_q(Y_i·|X=x,Y_<i)`; `C_i=Σq_i²`;
`C_x=Σ_yK_x(y)²`; `C_full=Σ_xp_xC_x=m⁻²Σ_{x,y}p_xp_y²W_xy²`;
`target=μln(1/s)=nΛln(1/s)`;
`R_J=Σ−ln(E C_i)−target`; `R_full=−ln C_full−target`;
`R_rep=−ln E_q[∏C_i]−target`; `R2=ΣE[−ln C_i]−target`;
`R_phi=ΣEφ(C_i)−target`.

**Validity of R_full:** per x, `H₂(Y|X=x)=−ln C_x≤H(Y|X=x)`;
average and Jensen give
`−ln C_full=−ln E_x C_x≤E_x[−ln C_x]=H₂(Y|X)≤H(Y|X)`.
Hence `R_full≤H(Y|X)−target=H−L`. No comparison `R_full≤R2` is asserted:
both are valid lower bounds on `H−L`, but `R2` uses sequential product
collisions while `R_full` uses average full-row collision.

---

## 1. Known-value table (independent; all rows positive)

| candidate | n | C_full | R_J | R_full | R2 | R_phi | R_rep | gap H−L |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| p1 u1 | 1 | .709737283 | .204999903 | .204999903 | .263963026 | .327956932 | .204999903 | .328375897 |
| p2 u1 | 2 | .612973525 | .234696531 | **.260914676** | .311468746 | .431685351 | .253558162 | .448010488 |
| p1² u1 | 2 | .503727011 | .409999807 | .409999807 | .527926052 | .655913864 | .409999807 | .656751794 |
| p1³ u1 | 3 | .357513840 | .614999710 | .614999710 | .791889079 | .983870797 | .614999710 | .985127692 |
| p1⊗p2 u1 | 3 | .435050164 | .439696435 | **.465914579** | .575431772 | .759642283 | .458558065 | .776386385 |
| **H u1** | 3 | .587847183 | **.081251211** | **.081251211** | .081251211 | .152490663 | .081251211 | .294034635 |
| H s=.6 | 3 | .533160638 | .166621057 | .166621057 | .166621057 | .197298457 | .166621057 | .359072069 |
| uniform n1 | 1 | .362993941 | .703599411 | .703599411 | .703599411 | .739932891 | .703599411 | .746648261 |
| uniform n2 | 2 | .131764601 | 1.407198822 | 1.407198822 | 1.407198822 | 1.479865782 | 1.407198822 | 1.493296523 |
| uniform n3 | 3 | .047829752 | 2.110798232 | 2.110798232 | 2.110798232 | 2.219798673 | 2.110798232 | 2.239944784 |
| S62 s=.6 | 3 | .606900915 | **.210744610** | **.241571231** | .287901375 | .407480631 | .233035935 | .419036310 |
| S65 s=.6 | 3 | .589799541 | **.232441664** | **.259485002** | .315644814 | .439650003 | .251513885 | .449995363 |
| p* s=.6 | 3 | .645978919 | **.252733911** | **.238348191** | .343801065 | .483097496 | .228225285 | .488370609 |
| n2 S20 s=.6 | 2 | .695283936 | **.193388709** | **.210284982** | .262097522 | .359222727 | .203746541 | .363070356 |
| n1 BranchA s=.6 | 1 | .721824420 | .208504672 | .208504672 | .261669509 | .329127196 | .208504672 | .330530804 |
| H×H n6 u1 | 6 | .345564310 | .162502422 | .162502422 | .162502422 | .304981326 | .162502422 | .588069271 |
| p1⁴ n4 u1 | 4 | .253740902 | .819999614 | .819999614 | 1.055852105 | 1.311827729 | .819999614 | 1.313503589 |
| p2² n4 u1 | 4 | .375736542 | .469393063 | **.521829351** | .622937492 | .863370702 | .507116324 | .896020976 |
| p1²⊗p2 n4 u1 | 4 | .308771322 | .644696338 | .670914482 | .839394798 | 1.087599215 | .663557969 | 1.104762282 |

- Matches known values within 3e−6: p1 both `.20499990`; p2 R_J `.23469653`,
  R_full `.26091468`; p1⊗p2 `.43969643/.46591458`; p2² R_full `.52182935`;
  H both `.0812512111`; H s=.6 both `.16662106`; uniform `.70359941/
  1.40719882/2.11079823`; S62 `.21074461/.24157123`; S65 `.23244166/
  .25948500`; p* `.25273391/.23834819`; S20 `.19338871/.21028498`; H×H
  `.16250242`.
- **All tested R_J,R_full,R2,R_phi,R_rep positive**; min R_J=R_full=H u1
  `.0812512111`; no negative anywhere in table.
- Verified `R_full≤gap=H−L` every row (e.g. p2 `.260915≤.448010`; H×H
  `.162502≤.588069`); `R_J≤R2`, `R_rep≤R2`, `R2≤R_phi` every row.
- **R_full vs R2:** `R_full≤R2` holds at every tested table point, but no
  universal order. Abstract joint witness (not Gibbs/KKT): `R_full=4.4394 >
  R2=.0173`; so non-order confirmed and earlier w3 sign-reversed claim
  corrected. `R_full` is valid on `H−L`; use it as a search target.
- `R_J` vs `R_full` differ at p2 (.234697 vs .260915), p1⊗p2
  (.439696 vs .465915), S62/S65/p*/S20; agree at H/Hdef/H×H/uniform/p1 powers.
  Both positive; R_J min = R_full min = H u1.

---

## 2. Tensor additivity

For `p⊗r`, `q=q_p⊗q_r`; `E C_i` sequence concatenates, `C_full` multiplicative
(product conditional collisions), target additive. Hence `R_J,R_full,R2,
R_phi,R_rep` additive. Verified:
- H×H n6: `R_J=R_full=.16250242=2×.0812512111`; R_phi `.304981326=2×`;
  gap `.588069271=2×`.
- p1⁴ n4: `.819999614=4×p1`; p2² n4: R_J `.469393063=2×.234696531`,
  R_full `.521829351=2×.260914676`; p1²⊗p2 n4: R_J `.644696338`, R_full
  `.670914482`, R2 `.839394798`; all positive.

If uniform `R_J≥c n>0` or `R_full≥c n>0` were proved, then `H−L≥c n`
(R_J via R_J≤R2≤H−L; R_full directly) ⇒ `Δ≥c`, `I_q/n≤lnθ` ⇒
`TRMI(c/lnθ)>0` ⇒ conditional Θ<θ via Phase-7; no such uniform proof exists.

---

## 3. Phase-18 member claim audit

- **w1 `rfull_bound.json`:** no negative R_full; no tested R_full>R2
  violations; min H `.081251211`; p1/p2 match; H² scaled `.16250242`;
  per-x p2 check shows 11/21 x where full-row vs sequential differ (e.g.
  x=4 fails sum-level comparison). Consistent; note confirms candidate
  `R_full<=R2` is not guaranteed but valid on `H−L`.
- **w1 `optimize_rj.json`:** n1 best `RJ=.2049999034` (p1), n2 best
  `.2346965315` (p2), n3 sample best `.0812512111` (H); no below-H or
  negative found; multistart/SLSQP numeric only.
- **w3 `01_face_mixture_RJ_Rfull.json`:** face mixtures from H: all ray
  points `R_J,R_full≥.081251211` (minimum at t=0 H); values increase away;
  tensor checks ~1e−15; no negative/below-H.
- **w4 `search_rj_rfull.json`:** 60 n2 LP vertices,25 n3 vertices, mixtures,
  n4 products; `any_RJ_le_zero=[]`, `any_Rfull_le_zero=[]`; min both H
  `.081251211`; p2²/p1⁴ values match. No negative.
- **w2:** no output JSON at harness run (search maybe running); inventory
  recorded. No counterexample claim to accept.
- No optimization found below H `.0812512111`; no negative `R_J`/`R_full`;
  no uniform positivity proof; no invalid support-`E L` used. No
  unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 4. Provenance

Read-only: phase-18 brief, PHASE17_SYNTHESIS; phase-5 w1 n2_minimizers;
phase-0 pstar/W6; phase-18 w1 `rfull_bound`,`optimize_rj`, w3
`01_face_mixture_RJ_Rfull`, w4 `search_rj_rfull`. Writes only in this member dir.
