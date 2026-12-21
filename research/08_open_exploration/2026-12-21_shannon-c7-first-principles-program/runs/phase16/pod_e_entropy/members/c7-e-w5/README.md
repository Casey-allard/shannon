# c7-e-w5 — Phase 16: Jensen collapse `R_rep` of `R2`; actual `E_q[Z]` enumeration and identity failure

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-117` (phase 16).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase16_report.json/.txt`).
**Status:** `partial` — actual `E_q[Z]` by exact x,y-path enumeration and
candidate formula implemented independently. **Identity fails at p2**
(actual `.617499500040` vs candidate `.612973524595`, diff `.004525975445`)
and at p1⊗p2, S62, S65, p*, n2 S20, p2², p1²⊗p2; holds at n1/p1 powers, H,
H×H, uniform. Pilot `R_rep` values verified; **R_rep≤R2** (Jensen) on all
rows; all tested `R_rep>0` (min `+.08125121` at H u1). No uniform proof of
`R_rep≥c n`; no negative R_rep found. No unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase16_harness}.py`,
`outputs/ptc_phase16_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase16_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: `K_x(y)=p_yW_xy/m`; `q_i(·|x,y_<i)` 7-symbol sequential
conditional; `C_i=Σ q_i²`; `Z=∏_i C_i`; `target=μln(1/s)=nΛln(1/s)`;
`R_rep=−ln E_q[Z]−target`; `R2=E_q[−ln Z]−target=Σ_i E[−ln C_i]−target`;
Jensen: `−ln E Z≤E[−ln Z]` ⇒ `R_rep≤R2`.

**Actual E_q[Z]:** for each x in support and each y path (row `K_x(y)>0`),
compute prefix weights `w(prefix)=Σ_{tail}K_x`, conditional collision
`C_i(prefix)=Σ_symbols (w_child/w)²`, then `E_x[Z]=Σ_y K_x(y)∏_i C_i`;
`E_q[Z]=Σ_x p_x E_x[Z]`. **Candidate:** `m⁻²Σ_{x,y}p_x p_y²W_xy²=Σ_x p_xΣ_yK_x(y)²`
(full-row collision; not product of sequential conditionals in general).

---

## 1. Pilot verification and identity failure

| row | n | E_q[Z] actual | candidate | candidate−actual | R_rep | R2 | Jensen gap | identity? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| p1 u1 | 1 | .7097372833 | .7097372833 | ~0 | **.20499990** | .26396303 | .05896312 | yes |
| p2 u1 | 2 | **.6174995000** | **.6129735246** | **−.0045259754** | **.25355816** | .31146875 | .05791058 | **NO** |
| p1² u1 | 2 | .503727011 | .503727011 | ~0 | .40999981 | .52792605 | .11792625 | yes |
| p1³ u1 | 3 | .357513840 | .357513840 | ~0 | .61499971 | .79188908 | .17688937 | yes |
| p1⊗p2 u1 | 3 | .438262418 | .435050164 | −.003212254 | .45855807 | .57543177 | .11687371 | **NO** |
| H u1 | 3 | .5878471828 | .5878471828 | ~0 | **.08125121** | .08125121 | 0 | yes |
| H s=.6 | 3 | .5331606379 | .5331606379 | ~0 | **.16662106** | .16662106 | 0 | yes |
| uniform n1 | 1 | .362993941 | .362993941 | ~0 | .70359941 | .70359941 | 0 | yes |
| uniform n2 | 2 | .131764601 | .131764601 | ~0 | 1.40719882 | 1.40719882 | 0 | yes |
| uniform n3 | 3 | .047829752 | .047829752 | ~0 | 2.11079823 | 2.11079823 | 0 | yes |
| S62 s=.6 | 3 | .612103164 | .606900915 | −.005202248 | .23303594 | .28790137 | .05486544 | **NO** |
| S65 s=.6 | 3 | .594519690 | .589799541 | −.004720148 | .25151389 | .31564481 | .06413093 | **NO** |
| p* s=.6 | 3 | .652551313 | .645978919 | −.006572393 | .22822529 | .34380106 | .11557578 | **NO** |
| n2 S20 s=.6 | 2 | .699844903 | .695283936 | −.004560967 | .20374654 | .26209752 | .05835098 | **NO** |
| n1 BranchA s=.6 | 1 | .721824420 | .721824420 | ~0 | .20850467 | .26166951 | .05316484 | yes |
| H×H u1 | 6 | .345564310 | .345564310 | ~0 | **.16250242** | .16250242 | 0 | yes |
| p1⁴ u1 | 4 | .253740902 | .253740902 | ~0 | .81999961 | 1.05585210 | .23585249 | yes |
| p2² u1 | 4 | .381305633 | .375736542 | −.005569091 | .50711632 | .62293749 | .11582117 | **NO** |
| p1²⊗p2 u1 | 4 | .311051178 | .308771322 | −.002279856 | .66355797 | .83939480 | .17583683 | **NO** |

- Lead pilot: p1 `.20499990`, p2 `.25355816`, H u1 `.08125121` (=R2),
  H s=.6 `.16662106`, H×H `.16250242=2×H`, uniform n1 `.70359941`,
  n2 `1.40719882`, n3 `2.11079823` (=R2) — all reproduced; R2 p1
  `.26396303`, p2 `.31146875`.
- **Identity failure at p2 confirmed:** actual `.617499500040` vs candidate
  `.612973524595`; diff `.004525975445` (0.74%). Candidate is
  `E_q[Σ_yK_x(y)²]` (full-row collision), not `E[q]` of product of sequential
  `C_i`. It holds at n1 (single C1), H (C2=C3=1,C1 constant), uniform (all C_i
  constant), p1 powers (structure), H×H; fails on p2,p1⊗p2,S62,S65,p*,n2S20,
  p2²,p1²⊗p2.
- **Jensen R_rep≤R2** holds all rows (numerical tolerance; H/uniform/H×H
  equality since Z constant). Jensen gaps listed; large at p1³ `.176889`,
  p1⊗p2 `.116874`, p* `.115576`, p2² `.115821`, p1⁴ `.235852`.
- **All tested R_rep>0 and R2>0.** Minimum R_rep `+.08125121` at H u1
  (`R_rep/n=.02708374`); H s=.6 `.16662106`; p1 `.20499990`; p2 `.25355816`;
  n2 S20 `.20374654`; BranchA `.20850467`; S62 `.23303594`; p* `.22822529`;
  S65 `.25151389`; products positive. No negative R_rep found.

---

## 2. Tensor scaling [verified]

For product `q=q_p⊗q_r`: `Z_{p⊗r}=Z_p Z_r` with independent blocks ⇒
`E Z` multiplicative; `R_rep,R2,Rphi,target` additive; candidate
multiplicative; per-level collision sequence concatenates. Verified:
- H×H n6: `EZ=(.5878471828)²=.345564310`, `R_rep=2*.08125121=.16250242=2×H`,
  `R2=2×H`; equality Rrep=R2 (Z constant).
- H^m: `R_rep=m*.08125121` (w1 up to H^4); p1^4: `4*.20499990=.81999961`;
  p2²: `2*.25355816=.50711632`; p1²⊗p2: `R_rep(p1²)+R_rep(p2)=.40999981+.25355816=.66355797`.
- Candidate product scaling: H×H candidate `.345564310` (identity holds);
  p2² candidate `(.6129735246)²=.375736542` while actual EZ `.381305633`
  (identity fails for product factors with p2).

---

## 3. Phase-16 member claim audit

- **w1 `rep_scaling.json` / `product_scaling.json`:** E Z multiplicative,
  R_rep/R2/Rphi additive; min R_rep H u1 `.08125121`, per-n `.02708374`,
  negative `[]`; H×H EZ `.34556431`, Rrep `.16250242`, consistent with ours.
- **w2 `01_rrep_search.json`:** 51 tested points; `any_R_rep_le_0=False`,
  `any_R2_le_0=False`, min R_rep `.081251211` at H u1; p2 identity failure;
  numeric search only.
- **w3 `01_replica_collision.json`:** identity failures include p2 n2,
  p1⊗p2 n3, S62/S65/p*, n2 S20, products; min Rrep `.081251211`; theory:
  n=2 difference `C1 E c2−E[q1 c2]=−Cov_{q1}(c2,q1)`; equality cases n1,
  product/uniform/H; tensor additive. Consistent; no proof/counterexample
  beyond identity failure.
- **w4 `rrep_table.json`:** all rows positive (`any_Rrep_le_zero=False`,
  negative list `[]`), min H u1 `.08125121`; identity failures include p2,
  p1⊗p2, p2², p1²⊗p2, S62/S65 variants, p*, n2 S20, n4 product, K⊥; matches
  our failure set plus variants. No negative R_rep.
- No uniform proof of `R_rep≥c n>0` or `R2≥c n>0` in w1–w4 outputs;
  no negative R_rep counterexample found. R_rep positive is empirical at
  tested candidates; candidate identity is false in general.
- If uniform `R_rep≥c n>0` were proved: `R_rep≥c n ⇒ R2≥R_rep≥c n` (Jensen)
  ⇒ `H−L≥E[−ln Z]−target=R2≥c n` (since H(q_i)≥−ln C_i) ⇒ `Δ≥c`;
  `I_q/n≤lnθ` ⇒ TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. None proved.

---

## 4. Status/negative

- No proof of uniform `R_rep`/`R2` positivity; identity false; Jensen gap
  means `R_rep` is a strictly weaker relaxation at p2/S62/S65/p*/products.
  A negative R_rep would kill only this stronger relaxation, not R2; none
  found.
- No unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 5. Provenance

Read-only: phase-16 brief; phase-5 w1 n2_minimizers; phase-0 pstar/W6;
phase-16 w1 `rep_scaling`,`product_scaling`, w2 `01_rrep_search`, w3
`01_replica_collision`, w4 `rrep_table`. Writes only in this member dir.
