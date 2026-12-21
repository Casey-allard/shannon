# PHASE4_LEDGER.md — Pod A Round 4

## A. Q_H exact verification

| id | statement | status | evidence |
|---|---|---|---|
| P4-1 | Q_H = Cay(Z7²,S0(B=(1,2,3))), |S0|=27, n=49, 26-regular, 637 edges, connected, no loops; S0 matches all workers | **verified exact** | lead qh_basic.json; w5 verify_qh.json |
| P4-2 | α(Q_H)=4 (735 max 4-sets, none extendable), ω(Q_H)=8, 1379 maximal cliques (49×8+1330×7), clique cover 7, fractional clique cover 49/8=6.125 | **verified exact/computer-assisted** | w1 01/02/06; w5; w3 |
| P4-3 | θ(Q_H)=5.216754752740535 = −35+98y−42y² (y=2cos(π/7)) = θ(C7)³/7; CLARABEL 5.2167547527837; rational interval width 7.34e−60 | **verified** | lead qh_basic; w5 verify_qh |
| P4-4 | θ'(Q_H)=5.2167547577 (=θ, no gap); θ(complement)=9.39281265592 | **computer-assisted** | w3 qh_theta_variants.json |
| P4-5 | Θ(Q_H) ≥ √21=4.58257569495584 (α(Q²)≥21, α(Q³)≥84) | **prior-certified/relied** | Phase-3 synthesis; w3 |

## B. Fractional Haemers / minrank on Q_H

| id | statement | status | evidence |
|---|---|---|---|
| P4-6 | d=1 fitting matrix rank 7 over F2,F3,F5,F7,F11,F13,Q,R,C from 7-clique partition J7; hence minrank≤7 all fields, H_f≤7 | **computer-assisted exact** | w1 02/06; w2 clique_partition |
| P4-7 | Fractional clique cover 49/8 gives H_f(Q_H)≤49/8=6.125 | **proved / LP verified** | w1; w3; w2 |
| P4-8 | Lower: minrank(Q_H)≥α=4; H_f(Q_H)≥Θ(Q_H)≥√21=4.582575695 ⇒ H_f∈[4.582575695,6.125] | **proved** | w1/w3 |
| P4-9 | F2 group-circulant min rank = 7 exactly (k=0,1 infeasible; k=2 orbits (8,13) trivial=1 gives rank 1+3·2=7; lead independently rebuilt matrix rank7) | **exact corrected** | w1 07 + corrected formula; w1 message |
| P4-10 | Field/ring screens: I+cA ranks Fp (min F3 30, F7 35, ...); 60 random symmetric fitting min 46–48; circulant over C random f all rank49; Z[i]/Z4/Z8/Z6 no drop; Fp[Z7²] min I+cA over F7 35 | **computer-assisted/numerical** | w1 03/06; w3 algebra screen |
| P4-11 | Numerical minrank_R(Q_H)≤7: r=5 residual19.17, r=6 3.66, r=7 3.1e−16 (max nonedge 4.4e−9), r=8 7.2e−16; no rank≤6 fit found | **numerical** | lead qh_minrank_factor_search.json, r*.npy |
| P4-12 | Fractional d≥2 search: d=2 r=10 24 trials best residual4.96 (infeasible threshold<1e−7, not converged); r=11 partial 4.35; d≥3 not run | **numerical / incomplete** | w1 05 summary |
| P4-13 | Fractional Haemers H_f(Q_H)<θ(Q_H) | **not found / open** | — |

## C. G_p on Q_H

| id | statement | status | evidence |
|---|---|---|---|
| P4-14 | Exact clique-partition d-representations: d=1 rank7, G_p≤7·7^p (7.068439 at p=.005); d=2 (13 cliques) G_p≤6.565911; d=3 (19 cliques) G_p≤6.398402 (rational/Sturm intervals [6.39840181,6.39840181] at p=1/200,1/20) | **computer-assisted exact** | w5 qh_gp_search.json; w2 summary |
| P4-15 | Lower bounds G_p(Q_H)≥α=4, ≥√21 (tensor hierarchy), fixed-d trace 49^p d^{p−1}; G_p=49 for p≥1 | **proved** | w2/w3/w4 |
| P4-16 | New w4 theorem ⇒ G_p(Q_H)≥49^p for p∈(0,1]; hence G_p(Q_H)≥θ(Q_H) for p≥log₄₉θ(Q_H)=0.42443… | **proved** | w4 README Theorem 4.3/Cor 4.4; lead compute threshold |
| P4-17 | Window for p<0.42443: max(√21,49^p) ≤ G_p(Q_H) ≤ 6.398402 (θ inside); no sub-θ G_p(Q_H) | **proved window** | w5/w2/w4 |
| P4-18 | Search negatives: block-circulant d=1 best36.09–48.63; d=2 37.67–46.79; general d=1 best=7.715302; seeded d=2 best=6.5659; translation-orbit avg d=2 43.87; random fractional cover mixtures d=1 best 28.88; AP rank13/16/20/24 residual 2.66/0.28/0.37/0.45; similarity no improvement | **numerical** | w2/w4/w5/lead |

## D. Other nonconic bounds on Q_H

| id | statement | status | evidence |
|---|---|---|---|
| P4-19 | Box secant: r_+(Q_H)≥α−1=3 proved; numerical r=3 best +0.2170, r=4 best +0.00225 (no strict), r=5 strict witness (rank5, diag dev4.4e−16, all 539 nonedges negative, max −0.0590997); r6–9 valid. Φ_box=6>θ(Q_H) | **computer-assisted/numerical** | w3 qh_box_secant.json, witness npy |
| P4-20 | Box secant `1+r_+` not all-n submultiplicative; even rank4 Φ_box=5<θ would be finite-level only, not a theta-tightness refutation | **proved (prior)** | w3 |
| P4-21 | θ variant screens: θ=5.21675475705, θ'=5.21675475770, θ(complement)=9.39281266, fractional clique cover 6.125; no <θ all-n bound | **computer-assisted/numerical** | w3 qh_theta_variants.json |

## E. G_p(C7) theorem + remaining

| id | statement | status | evidence |
|---|---|---|---|
| P4-22 | **Block-identity Schatten lemma (PROVED):** Σσ_i(M)^p ≥ d n^p for all nd×nd M with d×d diag blocks I_d, 0<p≤1 | **proved** (Rotfel'd–Thompson + pinching) | w4 README Thm4.1–4.4; numerical sanity 30000 pairs 0 violations |
| P4-23 | Therefore G_p(G)≥n^p for every n-vertex graph; G_p(C7)≥7^p; **G_p(C7)≥θ(C7) for p≥log7θ=0.6162986961…**; at p=1 both equal 7 | **proved** | w4; lead recompute threshold |
| P4-24 | For 0<p<0.6162986961: max(7^p,3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p; G_p≥θ open | **proved window / open** | w4 phase4_bounds.json |
| P4-25 | G_p≥H_f open; rank≥8 d=2 lower bound open; rank-7 d=2 stratum classified at (7/2)2^p (Phase 2) | **open/proved prior** | w4; w5 verification |
| P4-26 | All Phase-4 Q_H candidate checks/rechecks PASS (w1,w2,w3,w4,w5); rank-7 classification verified exact rational similarities; lead pre-correction invalid samples excluded | **verified** | w5 recheck_phase4_peers.json; verify_rank7_classification.json |

## F. Conclusion

No certified bound below θ(Q_H)=5.216754752740535; theta-tightness of Q_H
remains open. **Major proved advance:** block-identity Schatten lemma ⇒
`G_p≥n^p`, `G_p(C7)≥7^p`, closing `G_p(C7)≥θ` for `p≥0.6162986961`.
Remaining: Q_H sub-θ fractional-Haemers/G_p (or proof ≥θ); G_p(C7) for
p<0.6162986961 / G_p≥H_f / rank≥8 d=2.
