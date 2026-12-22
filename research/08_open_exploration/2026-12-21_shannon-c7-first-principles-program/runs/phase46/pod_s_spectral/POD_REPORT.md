# Pod S — POD_REPORT (Phase 46)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-207` |
| Phase | 46 — K9 bestgap mutations/shears & local search from D171 record |
| Write scope | `runs/phase46/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-46 complete; **NUMERICAL R2<0 COUNTEREXAMPLE at n12 confirmed**; w5 semi-audit final pass:true,audit_complete:true |

# Headline: numerical R2<0 counterexample at n12
**Witness K12 rows:** `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`. Derived from Phase45 D171 record by coordinate swap columns6↔11.
- **rank4; hitting all2400 nonzero bad0; D=171**, Z=3.241831803464918; Ea=4.128111492897206,target=2.430890490582186,Cfull=.10750839906863438.
- EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.814984285,.814480015,1,1,1,1]; Elog=2.339236165694.
- **R2=−0.09165432488814851** (w2; independent direct3^12 enumeration −.0916543248881605; lead −.0916543248881605; w1 −.09165432488815961; w5 −.09165432488815961). **Rphi=.63118416676578>0; RJ=−.15422032613440972; Rfull=−.20070418698672654.** H−L12=1.17613854148181>0 remains positive.
- **R2≤0 relaxation refuted numerically at n12;** Rphi remains positive. R2 negative because EC .814984/.814480 yield −lnC contributions below target (Elog2.339236<target2.430890). Float64 only; no exact rational/interval certificate; finite-n numerical counterexample does not alter certified corridor; no finite-only Θ claim. **w5 semi-audit final pass:true,audit_complete:true independently rebuilt D171/rank4/hitting2400 and reproduced all EC/R2/Rphi/RJ/Rfull.**

## Other negative points / local search
- **w1 exhaustive single-entry edits from D171:**288 tested,82 valid rank4/hitting; best R2 edit[3,7]=5 (row3 col8 0→5) → **R2−.01231490227476506**,D149,Rphi.658238108061,RJ−.053207557049,Rfull−.096185111771,Ea3.931516899692,target2.315123286149,Cfull.108724494008; w4 confirms −.012314902274765505. w1 also independently confirmed primary negative witness in `02_verify_negative_R2.json`; sign/row/GL invariance details in `01_exhaustive_edits.json`; docs fallback.
- **w4 independent random3000 perms +2500 swap hillclimb:** best R2 **−.025739337031672527** at perm [0,1,3,4,9,11,6,7,8,5,10,2] (K rows [[4,5,5,2,4,0,1,3,4,1,0,0],[5,3,5,5,2,0,5,3,1,6,0,4],[0,0,0,0,2,0,1,2,3,0,0,0],[0,0,0,0,1,3,5,0,0,0,2,0]]),Rphi.6134937233564277,RJ−.09247457572033069,Rfull−.20070418698672698,D171; dense D12 revalidated; best Rphi permutation .592597002804 still above known n12 best .573899143626; all343 plain K9-shaped shears best R2 .019390791170 (D171 record's extra row3 edit lies outside plain shear family); docs present.
- **w2 swap search on D171 (132 evals):** immediately found negative R2 at swap6↔11; best Rphi from swap search **.5957880380859777** at separate K with R2 .08227631644,RJ−.00307338,Rfull−.20070419,D171,rank4/hitting2400/0bad; 288 single-entry edits on D171 (82 hitting) did not beat negative R2, best edit Rphi .63118417. Docs present.
- **w3 structure:** D171 base and pure shear swapped D149 level EC/Elog/Ephi, weight hist, single/double scans in `01_d171_structure.json`; docs present. Independently verified secondary negative double-edit (row3=5e6+5e7+L) by own direct3^12 D enumeration+p36.stats: D149,rank4,hitting2400 bad0,R2−.0123149022747651,Rphi.658238108060678,RJ−.053207557048811,Rfull−.096185111771239. D171/pure swapped MI(9|3)=2ln7/ln7; only valid row3 a e_j+L is a5j6, only valid second entry b5k7; other raw low-R2 candidates hitting-invalid. w1 docs/hillclimb present (K hillclimb R2−.0190055 after2 edits; best order Rphi .587187059249 >.573899).
- **No Rphi≤0; no drop below Rphi target .573899143626 found (best local w4 .592597002804).**

## Audit/open
w5 semi-audit final pass:true,audit_complete:true: independently confirmed negative R2 witness (rank4,hitting2400 bad0,D171,EC/Elog/R2/Rphi/RJ/Rfull match); Rphi positive,H−L12 positive; other candidates semi-audited from outputs. w1/w2/w3/w4 docs present. **Open:** numerical R2<0 counterexample at n12 needs exact/high-precision/rational confirmation (float64 only); Rphi remains positive; no Rphi≤0; other K9 mutations×all343 shears not fully scanned; w1 local hillclimb may add points; no all-n proof; no drop below n9 Rphi etc; no finite-only Θ claim; corridor unchanged.

Files: PHASE46_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_D171_local/, w2_K9_mut_shears/,
w3_structure/, w4_independent_search/, w5_phase46_audit/.
