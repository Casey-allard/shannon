# Phase 27 submission — n6 hitting 2-plane scan; R_J negative at P6 crystal

**Worker:** c7-s-w2 (task-150, tree-6be26c8968d658d3).

## Enumeration
Row-functionals w_i=(v1_i,v2_i)∈F7²; 25 sign types (zero+24); C(30,6)=593,775
multisets; hitting coverage of 48 nonzero t by coordinates dot∈{3,4}: **4,228 hitting
multisets**; **7 GL2/signed-coordinate orbits**.  R_full table in
`outputs/01_plane_orbits.json`; R_full range [−.065347000818,+.162502422177]; **only
orbit6 (lead K) has negative R_full −.065347000818**; no further negative R_full.
Lead K: E_adj=2.012287188989,C_full=.326405868418,target=1.184960677649,
R_full=−.065347000818,L_C0*=−.086976246479; original-order R_J=.105648766899,
R2=.190253473026,R_phi=.328820050568 (verified in `03_lead_ordered.json`).

## Coordinate order matters — full 720-permutation scan per orbit (5040 total)
Uniform p on K⊥ has row conditional Y=x+D, D∈H∩D6 with weight∝u1^a(D), so R_J/R2/R_phi
computed from small prefix DP on L (validated to ~1e-14 direct).  Results:
- **R_J min = −0.020398119959693872 at orbit5** (NEGATIVE).
- R2 min=+.02195543222542118 (orbit5) >0.
- R_phi min=+.2968474043464966 (orbit1) >0.
- Per-orbit minimum table in `outputs/03_orderings_scan.json`; only orbit5 has any
  nonpositive value (R_J); R2/R_phi positive across all 5,040 orderings.

**Explicit R_J-failing P6 crystal (orbit5 order):**
rows ordered [[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]], uniform p on K⊥ (support2401).
Direct 2401-point eval: C_full=.335985089360,target=1.042517385830,
R_full=+.048171111079, **R_J=−.02039811995976537**, R2=.0307471079749806,
R_phi=.328194578462991.  So R_J relaxation fails at a genuine u1 P6 hitting-plane
crystal; R2/R_phi pass there.  Lead R_full-negative orbit6 has min R_J=.022131779
over orderings (positive); its lead ordering values matched to ~1e-14.

## Caveats
R_J/R2/R_phi order-dependent; R_full/E_adj/C_full/target order-invariant.  All numeric;
no exact rational certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_enumerate_planes.py`, `02_eval_Rphi_RJ.py`, `03_scan_orderings.py`
- `outputs/01_plane_orbits.json`, `02_plane_RJR2Rphi.json`, `03_lead_ordered.json`,
  `03_orderings_scan.json`, `04_summary.json`, `04_direct_verify_orderings.json`
