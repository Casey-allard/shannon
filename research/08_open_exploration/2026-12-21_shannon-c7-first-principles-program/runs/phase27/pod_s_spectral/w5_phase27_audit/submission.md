# w5_phase27_audit — Phase 27 submission to lead `c7-pod-s` (CRITICAL R_J<0 confirmed)

**Worker:** `c7-s-w5` · **task-150** · **tree-6be26c8968d658d3**
**Status:** complete; **pass:true, audit_complete:true**; `verify_phase27_audit.json` is valid JSON. Discrepancies: lead H−L typo and **ordered orbit5 crystal R_J<0 failure**. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase27_audit.py`, outputs `phase27_audit.json`, `phase27_audit.log`, `verify_phase27_audit.json`.

## Findings
- **K/P6 verified:** v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6); |K|=49, nonzero48 all hit{3,4}; **K∩D6={0}**, K∩{0,±1,±2}⁶ nonzero=0; K⊂A6. |K⊥|=2401, K⊥∩D6 has13 elements. Uniform K⊥: p≥0,sum1; **max|W⁶p−θ⁻⁶1|=6.51e−19**; m=.000749899526196.
- **Independent values:** E[a]=**2.01228718898910**; C_full=**.326405868418327**; target=**1.18496067764896**; **R_full=−.06534700081797**; EC=[.494144235971,.826584903129,.728297466966,.924794924653,1,1]; **R_J=.105648766900**, **R2=.190253473026**, **R_phi=.328820050559**; H=7.783640596221,L6=7.195571325480,**H−L=.588069270741**. Match lead/fixed w1.
- **H−L typo:** ≈4.47989 in target/brief is wrong; actual ln2401−6lnθ=**.588069270741**. R_full is still a valid negative lower bound ≤H−L; only R_full negative, H−L positive.
- **w1 current fixed JSON matches all our values** (R_J .105648766900,R2 .190253473026,R_phi .328820050559; EC corrected). Earlier w1 erroneous EC=[.3264,.5483,...] fixed; no remaining w1 discrepancy.
- **w2:** 7 GL2 orbits,4228 hitting multisets/593775 combos; R_full values [.1625024,.0481711,.1625024,.0481711,.0481711,.0481711,−.065347]; one negative R_full orbit (lead K,size504); lead_pair values match. **Order-dependence:** lead reports lead K in same R_full orbit as orbit6 rep ((0,1),(0,2),(1,0),(1,3),(2,0),(3,6)) but lower R_J/R2/R_phi than rep; R_full count/orbit-invariant while sequential R_J/R2/Rphi order-dependent. w2 JSON only stores R_full/L_C0 per orbit; order-dependence lead-reported, not independently recomputed for rep by w5.
- **w4 n9:** D9=19683,H−L=.882103906111. K6lead+K3: C=.191876770192,E=2.776535152101,target=1.634997724655,Rfull=.015904210271,RJ=.186899977988,R2=.271504684115,Rphi=.481310713513. three_lines Rfull=.243753633266,RJ=.243753633266. 69 random K6+K3: min Rfull=.01590421,min RJ=.06085309,min R2=.10320664,min Rphi=.44933807; **no negatives**. w4 first six EC match our corrected n6 EC.
- No finite-only Θ claim; no overclaim beyond finite K/n9 tested.

## CRITICAL: ordered orbit5 crystal R_J<0 — independently confirmed
Ordered rows `[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]]`, v1=(0,2,3,1,1,0),v2=(1,5,3,2,0,2); uniform on K⊥:
- |K|=49,nonzero48 all hit{3,4}; K∩D6={0}; |K⊥|=2401; K⊥∩D6=11; p≥0,sum1; max|W⁶p−θ⁻⁶1|=6.51e−19.
- Independent **R_J=−.020398119959306** (lead −.020398119959765; w1 appended −.020398119959358; all agree to ~5e−13) **NEGATIVE**.
- **R2=.030747107975**, **R_phi=.328194578473**, **R_full=+.048171111079**, **H−L=.588069270741** all positive. E[a]=1.770391557606,C_full=.335985089360,target=1.042517385830; EC=[.734697064096,.737684887429,.958264331862,.692842833130,1,1].
- Genuine P6 hitting-plane crystal with R_J<0; refutes blanket R_J positivity and R_J-based lower bound here. R2/Rphi/Rfull remain positive; no H−L/Θ violation or finite-only Θ claim. w1 `02_verify_orbit5.json` appended matches w2/lead; w4 n9 tested families positive only; w2 full5040 order scan explains order-dependence (R_full invariant, sequential R_J/R2/Rphi order-dependent).
