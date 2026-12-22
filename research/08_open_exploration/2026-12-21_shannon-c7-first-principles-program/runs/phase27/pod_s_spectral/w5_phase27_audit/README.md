# w5_phase27_audit — Phase 27 hitting-plane crystal audit (R_J negative confirmed)

**Worker:** `c7-s-w5` · **task-150** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase27/pod_s_spectral/w5_phase27_audit/`.
**Status:** complete; **pass:true, audit_complete:true**; JSON validated. Discrepancies: lead H−L typo and **new R_J<0 ordered crystal failure**.

## Files
- `scripts/phase27_audit.py` — independent K/hitting/K⊥/P6 and sequential R_J/R2/R_phi/R_full audit; `outputs/phase27_audit.json`.
- `outputs/phase27_audit.log`, `outputs/verify_phase27_audit.json` (valid JSON).

## K and P6
Basis v1=(1,1,2,4,6,4), v2=(5,3,2,1,5,6); |K|=49, nonzero48 **all hit {3,4}**; **K∩D6={0}**, K∩{0,±1,±2}⁶ nonzero=0; K⊂A6. |K⊥|=2401, 13 D6 elements in K⊥ (including0). p=uniform K⊥: p≥0,sum1, independent **max|W⁶p−θ⁻⁶1|=6.51e−19**, m=θ⁻⁶=.000749899526195769.

## Independent values
E[a]=**2.01228718898910**; C_full=**.326405868418327**; target=**1.18496067764896**; **R_full=−.06534700081797** (negative valid lower bound); EC levels [.494144235971,.826584903129,.728297466966,.924794924653,1,1]; **R_J=.105648766900**, **R2=.190253473026**, **R_phi=.328820050559**; H=7.783640596221, L6=7.195571325480, **H−L=.588069270741**. Match lead values and fixed w1.

## Corrections/audits
- **Lead H−L typo:** target/brief value ≈4.47989 is wrong; actual ln2401−6lnθ=**.588069270741**. w1 also flags this. R_full remains ≤H−L; only R_full is negative.
- **w1:** current fixed JSON matches our values/lead exactly (R_J .105648766900, R2 .190253473026, R_phi .328820050559; EC corrected to [.494144,.826585,.728297,.924795,1,1]). Earlier w1 EC=[.3264,.5483,...] was erroneous and has been fixed; no remaining w1 discrepancy.
- **w2:** 7 GL2 orbits, 4228 hitting multisets of 593775 combos; orbit R_full values [.1625024,.0481711,.1625024,.0481711,.0481711,.0481711,−.065347]; one negative R_full orbit (lead K, size504); lead_pair values match ours. **Order-dependence:** lead reports lead K is in same R_full orbit as orbit6 rep ((0,1),(0,2),(1,0),(1,3),(2,0),(3,6)) but has lower R_J/R2/R_phi than rep; R_full orbit-invariant/count-only while sequential R_J/R2/R_phi depend on coordinate order/prefixes. w2 JSON only stores R_full/L_C0 per orbit; order-dependence is lead-reported, not independently recomputed for orbit6 rep by w5.
- **w4 n9:** D9 19683, H−L=.882103906111. K6lead+K3 A_size39: C=.191876770192,E=2.776535152101,target=1.634997724655,R_full=.015904210271,R_J=.186899977988,R2=.271504684115,R_phi=.481310713513. three_lines R_full=.243753633266,R_J=.243753633266. 5000 random tries→69 K6+K3: min Rfull=.01590421,min RJ=.06085309,min R2=.10320664,min Rphi=.44933807; **no negative values**. w4 n9 first six EC levels match our corrected n6 EC, independently corroborating our sequential values.
- No finite-only Θ claim; R_full negative only kills that relaxation, not H−L positive.

## CRITICAL new failure — R_J<0 at ordered orbit5 crystal (independently confirmed)
Ordered rows `[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]]` (V1=[0,2,3,1,1,0],V2=[1,5,3,2,0,2]), uniform on K⊥:
- |K|=49, nonzero48 all hit{3,4}; K∩D6={0}; |K⊥|=2401; p≥0,sum1; max|W⁶p−θ⁻⁶1|=6.51e−19.
- Independent **E[a]=1.770391557606; C_full=.335985089360; target=1.042517385830; R_full=+.048171111079**; EC=[.734697064096,.737684887429,.958264331862,.692842833130,1,1].
- **R_J=−.020398119959** (lead −.020398119959765; matches to5e−13) **NEGATIVE**; **R2=.030747107975**, **R_phi=.328194578473**, **R_full=.048171111079**, **H−L=.588069270741** all positive.
- Thus R_J positivity/relaxation fails at this n6 hitting-plane crystal; R2/Rφ/R_full not violated here; H−L positive; no finite-only Θ claim. R_full is orbit/count-invariant, R_J/R2/Rφ are order/prefix-dependent; w2 full5040 order scan result confirmed.
