# c7-v-w2 — Phase 10 submission: Pod E grand proof sprint audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-99; tree-6be26c8968d658d3). **Target:** `runs/phase10/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 3 doc issues).

## 0. Explicit answer
**No proof of any uniform β>0 TRMI, no proof of H≥L_n+c n, no proof of the PZ second-moment condition, no proof of H≥(17/16)L_n or H≥(2/3)n ln7; no certified-global counterexample; no unconditional Θ(C7) bound; corridor unchanged.** Root PHASE10_RESULTS/LEDGER/BLOCKER/POD_REPORT honestly state UNPROVED/no counterexample; only repeated E/E2 typos for p1⊗p2 and n4 p2⊗p2.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P10-ENTROPY-GAP-WEAK-TRMI-PZ-UNPROVED | any β>0 TRMI, H≥L_n+c n, PZ condition, H≥17/16L, H≥2/3nln7 unproved; no counterexample | **CONDITIONAL/OPEN** |
| P10-PZ-E2-TABLE-AND-EXTREMAL-OBSTRUCTION | 28 window pass actual-E2 PZ/LP; H/Hdef/p1 D=0 extremal; p1 .054809 artifact | **VALID_FRAGMENT** |
| P10-DERIVATIVE-ENVELOPE-CORRECTION | total m_n'' E2 identity false when p(s) varies; fixed-p valid; log m_n numerically concave; LSI gap0 | **VALID_FRAGMENT** |
| P10-SEARCHES-AND-VERTEX-EVIDENCE | n3 FISTA local point not global; w2 ascent/w3 25 vertices negative coverage | **VALID_FRAGMENT/negative** |
| P10-PRIOR-AND-THETA-STATUS | conditional Θ bounds, linear K⊥, phase6 refutations, α(Q_H²)=21 finite, K1 etc unchanged | **PRIOR_ART** |
| P10-ROOT-DOCS-AUDIT | honest unproved/no counterexample; repeated E/E2 typos p1⊗p2 and n4 p2⊗p2 | **VALID_FRAGMENT** |

## 2. Verified details
- PZ/LP: all 28 window pass; trivial 1−Λ fails 11/28. S62 E=.504709,E2=1.056110,D=.458018,PZ .758802 margin .042234,LP .755427,E2maxPZ1.280288,E2maxLP1.329761. H×H .043861; S65 .049895; H .053376; p* .053381. H n3 E=.764248,E2=2.292744,D=0,PZ=qx=.745251,target .798627. Hdef E=.905028,E2=2.715084,D=0,PZ .698324. Outside s=.70–.95 fail.
- Extremal: H a∈{0,3} only, D=0,E2=nE, PZ=1−Λ=qx; no universal E2≤c nμ or D>0 from a-range/mean alone. p1 n1 E2=E=.234113; w1 .054809 is infeasibility artifact; PZ E2max .758983; phase10 root diagnoses correctly.
- Derivative: fixed-p E2 formula valid; total envelope m_n'' formula false. Exact n1 BranchA s=.6: m31/101,m'1200/10201,m''−221500/1030301; E=720/3131=E2 actual; total formula −7020/316231=−.022199; diff −79740/316231. log m_n numerically concave in ln s; LSI gap0 (component counts); no proof.
- Searches: w4 n3 FISTA local m=.028734677425>global p* .028437990688 (not global; passes PZ/H); w2 ascent n2 .06108908<.07467971,n3 .01560848<.02040816; w3 25 random n3 LP vertices support125 H4.4927–4.5478>ln49, norm .0123–.0135<1/49; no low-support<49 vertex found; negative evidence only.
- Chain: PZ⇒qx≤m^{1/16}⇒H2≥17/16L⇒H≥17/16L⇒nΔ≥L/16≥Iq/16⇒TRMI(1/16)⇒conditional Θ≤3.3141480544; not strong H≥2/3nln7 or TRMI1/8 (Hdef passes weak but fails1/8/non-global). Prior conditional bounds/linear K⊥/phase6 refutations/phase5 stationary theorem/α(Q_H²)=21 finite/K1 gap .000491897 unchanged; p*,n2 s<1,n4 global open; no unconditional Θ; EOH out of scope.
- Root typos: PHASE10_RESULTS sec0.5/LEDGER P1/BLOCKER/POD_REPORT: p1⊗p2 E=.6365,E2=1.5808 wrong; actual w4 pz_table u1 p1xp2 E=.622181392,E2=.970704794,D=.895839383. n4 p2⊗p2 E=.9193 wrong; actual n4 S20² E=.599617508,E2=.991835622,D=1.406634411. D/E2/D correct per row except E/E2 as noted; correct values from w4 pz_table/w5. Other root numbers checked match.

Deliverables: README.md, submission.json, submission.md, scripts/60,100+carried, outputs/pod_e_poll.log, pod_e_snapshot_final.json. All runs pinned.
