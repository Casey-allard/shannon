# Phase 27 / Pod S / c7-s-w2 — n6 hitting 2-plane scan + all 720 coordinate orderings

**Write scope:** this directory only (`runs/phase27/pod_s_spectral/w2_scan_n6_planes/`).
No git/installs/pycache/other-pod writes.

## Headline

- All **2D hitting planes K<=F7^6** classified: 25 row types, 593,775 signed row
  multisets, **4,228 hitting multisets**, **7 GL2/signed-coordinate orbits**.
- R_full/E_adj/C_full/target are coordinate-order invariant: R_full range
  **[-.065347000818, .162502422177]**; only **1 orbit negative** (lead K orbit,
  R_full=-.065347000818), **no further negative R_full**.
- **R_J/R2/R_phi are NOT coordinate-permutation invariant.** Scanning all **720
  distinct orderings of each of the 7 orbits (5,040 orderings)** gives:
  * **R_J min = -0.020398119960 (orbit5; NEGATIVE!)**
  * R2 min = +0.021955432225 (orbit5) >0
  * R_phi min = +0.296847404346 (orbit1) >0
  Thus **R_J<=0 is attained by a uniform hitting-plane crystal in P6**, while R2 and
  R_phi remain positive in all 5,040 orderings.  R_full negative remains at the lead K
  orbit only.  No R2/R_phi<=0 found.

## 1. Enumeration of hitting 2-planes K (row-functional method)

For a basis (v1,v2) of K, coordinate rows w_i=(v1_i,v2_i)∈F7²; K={(w_i·t)_i}.
Coordinate signs identify w_i~-w_i; permutations reorder rows; GL2 basis changes act
on rows.  Row types modulo sign: 25 (zero +24); unordered multisets size6:
C(30,6)=593,775; hitting property (every nonzero t has some w_i·t∈{3,4}) via coverage
masks of 48 nonzero t: **4,228 hitting multisets**; GL2 orbits: **7**.

R_full-table (order-invariant values; E_adj=E_q[a]=target/ln(1/u1)):

| orbit | rep rows w_i | GL2 orbit size | E_adj | C_full | target | R_full | L_C0* |
|---|---|---:|---:|---:|---:|---:|---:|
|0|[[0,1],[0,2],[0,3],[1,0],[2,0],[3,0]]|28|1.528496|.34556431|.90007409|+.16250242|.15059173|
|1|[[0,1],[0,2],[0,3],[1,0],[2,0],[3,1]]|1008|1.770392|.33598509|1.04251739|+.04817111|.03180774|
|2|[[0,1],[0,2],[0,3],[1,0],[2,1],[3,1]]|336|1.528496|.34556431|.90007409|+.16250242|.15059173|
|3|[[0,1],[0,2],[0,3],[1,0],[2,1],[3,2]]|—|1.770392|.33598509|1.04251739|+.04817111|.03180774|
|4|[[0,1],[0,2],[0,3],[1,0],[2,1],[3,4]]|—|1.770392|.33598509|1.04251739|+.04817111|.03180774|
|5|[[0,1],[0,2],[1,0],[1,2],[2,5],[3,3]]|—|1.770392|.33598509|1.04251739|+.04817111|.03180774|
|6|[[0,1],[0,2],[1,0],[1,3],[2,0],[3,6]]|—|2.012287|.32640587|1.18496068|**−.06534700**|−.08697625|

(Exact orbit sizes/values in `01_plane_orbits.json`; rows/values per orbit there.)
Lead K original rows [(1,5),(1,3),(2,2),(4,1),(6,5),(4,6)] is in orbit6:
E_adj=2.012287188989, C_full=.326405868418, target=1.184960677649,
R_full=-.065347000818, L_C0*=-.086976246479 (negative tangent Q_C0* too).  Its
original-order R_J=.105648766899, R2=.190253473026, R_phi=.328820050568
(`03_lead_ordered.json`, matches lead/w1).  No other orbit has R_full<0.

## 2. Full coordinate-permutation scan (5040 orderings)

Uniform p on H=K⊥: row conditional is translation-invariant:
Y=x+D, D∈L=H∩D6 with prob ∝ u1^{a(D)}; |L| small (orbit Ns sums 9..13).  Hence
R_J/R2/R_phi for any ordering can be computed exactly from the small prefix DP on L
(validated against direct 2401-point evaluator and lead ordering to ~1e-14).

All 720 distinct permutations of the six rows per orbit scanned (`03_orderings_scan.json`):

| orbit | #perms | min R_J | min R2 | min R_phi | max R_J | any≤0 |
|---|---:|---:|---:|---:|---:|---|
|0|720|.162502422|.162502422|.304981326|.162502422|no|
|1|720|.047651994|.055173484|**.296847404**|.230289262|no|
|2|720|.162502422|.162502422|.304981326|.162502422|no|
|3|720|.047651994|.055173484|.296847404|.230289262|no|
|4|720|.047651994|.055173484|.296847404|.230289262|no|
|5|720|**−.020398120**|**.021955432**|.312163109|.350977325|**yes (R_J)**|
|6|720|.022131779|.059725066|.327327219|.201889882|no|

Global minima: **R_J=-.020398119959693872 (orbit5)**; **R2=.02195543222542118
(orbit5)**; **R_phi=.2968474043464966 (orbit1)**. Only nonpositive value anywhere:
R_J<0 for some orderings of orbit5; R2/R_phi positive in all5040.

**Explicit R_J-failing crystal (orbit5, minimizing order):**
rows ordered `[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]]`, K={(Σ...)}; uniform p on
K⊥ (|K⊥|=2401; support2401).  Direct 2401-point evaluation (not just DP):
C_full=.335985089360, target=1.042517385830, R_full=+.048171111079,
**R_J=-.02039811995976537**, R2=.0307471079749806, R_phi=.328194578462991.
So **R_J relaxation fails (negative) at a genuine P6 hitting-plane crystal**, while
R2/R_phi remain positive there.  (Lead's R_full-negative orbit6 still has min R_J
positive .022131779 over orderings.)

## 3. Other notes

- R_full/E_adj/C_full/target/L_C0* invariant under coordinate order; R_J/R2/R_phi
  order-dependent (lead original vs rep values differ; scan fixes minima).
- Lead original values appear in orbit6 scan to ~1e-14; w1 K/values confirmed.
- All floating-point; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_enumerate_planes.py`, `02_eval_Rphi_RJ.py`, `03_scan_orderings.py`
- `outputs/01_plane_orbits.json`, `02_plane_RJR2Rphi.json`, `03_lead_ordered.json`,
  `03_orderings_scan.json`, `04_summary.json`, `04_direct_verify_orderings.json`
