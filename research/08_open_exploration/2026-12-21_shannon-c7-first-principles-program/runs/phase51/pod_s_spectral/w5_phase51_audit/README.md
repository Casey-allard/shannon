# w5_phase51_audit — Phase 51 n15/n18 shear/twist low-Rphi audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-222** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase51/pod_s_spectral/w5_phase51_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines recorded; no Phase51 worker outputs at audit time.

## Known baselines
- **D141 n12 Rφ-min .5692533082091198**,D141,R2=.341589235681,RJ=.017489409077 (order-dependent; identity order .573899143626,R2=.348599872351).
- n9 Rφ-min .429682791149129,R2=.26145148765147974,D41.
- n15 product R2=.028246190992525122,D429 (Rφ order-dependent; expected baseline not specified in this snapshot).
- n18 product R2=.012581517534207887,Rφ=1.0328631495780098,D1521.
- Phase46 context: R2≤0 proven at n12 (−.09165432488815961; D149 order −.098152577055); Rφ positive; R2≤Rφ always.

Targets: genuine Rφ<.5692533082091198 or Rφ≤0; audit n15/n18 shear/twist candidates/params/transformations.

## Pending
No Phase51 w1/w2/w4 n15/n18 shear/twist candidates (rank/nonzero/hitting bad0,D, R2/Rφ/RJ/Rfull) or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (current; w1 partial,w4 pending)
- **w1 n15 shear partial200 rows:** best Rφ s0 .7217439711627698,R2 .422840446769817,D423,RJ .34959444160177,Rfull .0339493617494,Ea4.5765293947075,target2.6949470247124,Cfull.065291306291; bestR2 .4088446711 at s[0,3,4,3],Rφ .809969052,D549. None below D141 .569253.
- **D discrepancy RESOLVED:** w1 **D423 correct**, w3 reported D625 wrong. 3 script K15split block-diag K12(D141)+L3(D3); true D15=141*3=423. w3 line76 prints stale/wrong len(D); metrics match w1 and valid. Flag w3 D count metadata bug.
- **w3 ranks:** split K15 rank5,rankA12=4,rankB3=1,MI0; shear example rankB3=2,MI ln7; neighbors min Rφ .774837. Qualitative structural.
- **w2 n18 twists:** D141⊕K6min baseline Rφ .866100712543,R2 .513544025631,D1551,RJ .41423425,Rfull .0008692617; K6star .897447887/K6bestR2 .896675358; twist234 evals no Rφ improvement; bestR2 .426075595758,Rφ .947642918. No Rφ<.569253/≤0.
- **w4 pending.** Semi-audit only; no full independent recompute; no finite-only Θ claim.

## w1 n15 FULL scan finalized
- **FULL2401 s∈F7⁴ complete (293.36s), rows2401, D range403–651**; partial200 superseded. K12 D141 validated R2=.341589235681,Rφ=.569253308209,Rfull−.047301849339.
- Best Rφ s[0,0,0,0] **.7217439711627698**,D423,R2=.422840446770,RJ=.349594441602,Rfull=.033949361749,Ea4.576529394708,target2.694947024712,Cfull.065291306291. Improves prior n15 best .72638980658 but **above n12 record .569253308209**.
- **Best R2=.378597393832 at s[5,5,0,0],D429,Rφ=.771842871391** (partial-row best .4088446711 superseded).
- K15 best rows validated **rank5,hitting all16806 nonzero bad0**.
- D discrepancy: w1 exact **D423=3*141** (D12 kernel141 × {0,±v}); w3 D625 not reproduced though metrics same; w1 correct, w3 metadata bug remains flagged. No local order/edit/L rescans; L-choice covered up to syndrome reparametrization. No Rφ≤0; no finite-only Θ claim.
