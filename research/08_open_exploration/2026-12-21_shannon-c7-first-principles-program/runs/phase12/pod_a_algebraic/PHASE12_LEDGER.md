# PHASE12_LEDGER.md — Pod A Round 12

## A. Gibbs variational dual with local potentials

| id | statement | status | evidence |
|---|---|---|---|
| P12-1 | For any f, q_f∝e^{-f}: D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p), equality f=−log p; Gibbs is UPPER bound on entropy; U_min(f)=logZ+min_{P_n}E_pf upper-bounds min entropy; U_min<ln49 would be counterexample, U_min≥ln49 gives no lower certificate | **proved/definition; wildcard direction flagged wrong** | w1 README; w5 phase12_verification.json |
| P12-2 | w1 n=3 best D: ti1 4.582913354; ti2 4.710718805; ti12 4.622709863; full12 4.573196464 — all >ln49=3.891820298; no D<ln49 | **numerical (inner LP HiGHS + L-BFGS)** | w1 01_gibbs_local_dual.json |
| P12-3 | n=2 best D 3.00189–3.47355 > floor2.594547; known p2(.56): full12 tight D=2.826457=H, TI gaps~1.0; n3 p1³ TI tight H=4.582913; p2⊗p1 only full12 tight H=4.354095 | **numerical** | w1 02_local_dual_known_points.json |
| P12-4 | At n=3 hyperplane p_H (H=ln49), every local class incl full12 gives D=ln343=5.837730447, gap ln7, f=0 optimal ⇒ local potentials not tight on p_H; nonlocal/global constraints required; finite local-potential Gibbs lower-bound certificate impossible in principle from upper-bound inequality | **numerical + proof of direction** | w1; w5 |
| P12-4b | w4 late: dual U(φ)=logZ(φ)−max_{P_n}E_pφ; non-invariant order-3 hyperplane indicator φ_α=α·1_{x0+2x1+3x2=0}: U=log(294+49e^α)−α → ln49 from above as α→∞; partial n2 TI1/TI2/noninv1 U=3.05527557, noninv2 3.00343816; n3 TI1 U=4.58291335; U<ln49 only counterexample; no lower certificate | **verified upper-bound direction + construction** | w4 README/submission/outputs/phase12_gibbs_partial.json |
| P12-5 | No counterexample D<ln49 found; no entropy-gap lower bound from Gibbs | **negative** | w1; w4 |

## B. Fourier-width wildcard lemma

| id | statement | status | evidence |
|---|---|---|---|
| P12-6 | Equivalence H2(q)≤ln7 ⇔ R(p)=Σ_h c(h)^2/(49 S2^2)≥1 at n=3; H2(q)=−ln(Σ|hat p|^4/(N^2 S2^2)) | **proved/verified** | w3 phase12_fourier_width.json; w5 |
| P12-7 | **Refuted at n=3:** explicit LP vertex p (support125, residual~5e−12) has R<1 and H2(q)>ln7 (w3 stored R=.424600,H2q=2.802518; w5 recompute R=.3722,H2q=2.9342; both violate). 120/120 random LP vertices R<1 (0.372–0.497); 56 hyperplane cosets R=1 equality; uniform R=7; mixtures≥4.93 | **counterexample vector + LP stats; w5 verified; w3 notes inconsistent** | w3 outputs/phase12_counterexample.json; w5 phase12_verification.json |
| P12-8 | On vector, strong collision S2=.012337<1/49=.020408 (H2(p)=4.395>3.8918) and Rényi2 uncertainty hold; only Fourier-width sufficient condition fails; direct floors open | **verified/numerical** | w3; w5 |
| P12-9 | w5 also finds H2(q)≤ln7 false on p1,p1²,p2,p1³,p1×p2 with margins .138–.988; H equality, uniform pass | **verified** | w5 phase12_verification.json |

## C. Rational interval B&B for n=2

| id | statement | status | evidence |
|---|---|---|---|
| P12-10 | Exact-rational box bound p^T M p≥l^TMl+2 min_{0≤d≤u−l,Σd=1−Σl}(Ml)^Td via fractional knapsack, M=W_s⊗W_s nonnegative; best-first widest-coordinate midpoint splitting | **valid exact branch bound** | w2 bnb_n2.json; w5 audit |
| P12-11 | 60 nodes per s at .56/.58/.60: certified global LB=1/16=.0625 all three; gaps .028663/.029765/.030757 to exact KKT candidates; ~3.5 s; w5 reproduced LB=1/16, open12 | **numerical exact-rational B&B; weak** | w2; w5 repro_w2_bnb.json |
| P12-12 | Finite certificate logically possible but not practical with naive box B&B (49 dims, exponential; order392 symmetry still high dim); need αBB/interval-Hessian tighter bounds, rational K1/SOS+K2, or support-orbit exclusion | **assessment** | w2 README; w5; w4 |
| P12-13 | n=2 exact candidates unchanged (Phase11): .56 13190812676266797/144694809804295625=.0911629981345412; .58 60526034141811/655999347571844=.092265387710896; .60 143104/1534511=.09325707016763; K1 brackets widths 8.26e−5/3.11e−4/4.92e−4; global optimality open | **exact rational candidates; global open** | Phase11; w2 |

## D. Verification (w5)

| id | statement | status | evidence |
|---|---|---|---|
| P12-14 | Gibbs identity/sign verified; flagged direction error in wildcard/STATUS; U(f) upper bounds min H; only U<ln49 is counterexample; w1 best D>=4.573>ln49 no counterexample | **PASS/flag** | w5 phase12_verification.json |
| P12-15 | n=3 P3 reproduced: 124 independent constraints, rank124 (248 real rows), kernel219, dim218; p1³,p1×p2,H,uniform,w3vec residual≤6.7e−13 | **verified** | w5 |
| P12-16 | w3 JSON scalar fields/notes inconsistent with own saved p vector: vector recompute R=.3722,H2q=2.9342 vs stored .4246/2.8025; notes claim no counterexample. Vector still violates R≥1/H2q≤ln7 | **flagged/discrepancy resolved** | w5 |
| P12-17 | w2 B&B audit: exact Fraction method valid, LB=1/16 reproduced, open12 at nodes60 all s; README open_boxes61 stale minor; no global closure | **PASS** | w5 repro_w2_bnb |
| P12-18 | Corridor unchanged; no finite-level Θ claim | **held** | all |

## E. Conclusion

Gibbs variational dual with local potentials is an upper-bound tool and cannot
certify the entropy lower floor; n=3 local dual values strictly above ln49,
local potentials not tight on hyperplane p_H; no counterexample. Fourier-width
wildcard lemma refuted at n=3 by explicit LP vertex (R<1,H2q>ln7), though direct
collision/entropy floors remain open. Rational interval box B&B valid but far
too weak (LB=1/16 at 60 nodes) to close n=2 global gap; finite certificate
logically possible but not practical with naive box B&B; need tighter
αBB/interval Hessian or rational SOS/K1/K2 + symmetry/support reduction.
No strict Θ(C7) bound; corridor unchanged; no finite-level Θ claim.
