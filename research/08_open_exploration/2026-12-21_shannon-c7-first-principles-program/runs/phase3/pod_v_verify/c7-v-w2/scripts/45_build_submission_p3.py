#!/usr/bin/env python3
"""Build phase-3 c7-v-w2 submission.json (Q_H / alpha(Q_H^2) audit of Pod L)."""
from __future__ import annotations

import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "submission.json")
P = "runs/phase3/pod_l_lower/"
P2 = "runs/phase2/pod_l_lower/"
C = []


def add(**kw):
    kw.setdefault("pod", "pod_l_lower")
    kw.setdefault("phase", 3)
    kw.setdefault("claims_solution", False)
    C.append(kw)


add(
    id="P3-FIBRE-UPPER-24",
    title="w3 row-fibre bound: alpha(Q_H^2) <= 24 via averaging an 8-clique of Q_H",
    claim="Q=Q_(1,2,3) Cayley on Z7^2, |S|=26, degree 26, edges 637, alpha(Q)=4 exact, omega(Q)=8. Explicit 8-clique C0=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]. For independent S in Q^2 and any clique C of Q, the union of row fibres over C is independent in Q => sum_{x in C}|S_x|<=4. Averaging over all translates (or Aut images) of C gives 8|S|<=49*4=196 => |S|<=24.5 => alpha(Q^2)<=24.",
    files=[P + "members/c7-l-w3/outputs/fiber_bound_and_20set.json", P + "members/c7-l-w3/scripts/fiber_bound_and_20set.py", P + "members/c7-l-w3/submission.json", P + "members/c7-l-w1/outputs/q2_upper24_proof.txt", P + "members/c7-l-w1/scripts/verify_upper24.py", P + "members/c7-l-w4/outputs/phase3_audit.json"],
    laws_checked=["row fibre union over clique C independent in Q: if x,x' in C distinct (adjacent) and y in S_x, y' in S_x' with y=y' or y~y' in Q then (x,y),(x',y') adjacent in Q^2 — contradiction; within same row adjacent y~y' also conflicts since first coords equal; so union independent and size <= alpha(Q)=4",
                  "translation averaging: each vertex of Q lies in exactly |C|=8 translates; sum_t sum_{x in C+t}|S_x| = 8|S| <= 49*4; integer => <=24"],
    exact_checks=["my scripts/41 (outputs/41_qh_phase3_receipts.json): Q edges 637 degree 26; C0 valid 8-clique; my independent max-clique search omega=8; alpha(Q)=4 MILP status optimal; translation coverage min=max=8 sum392; bound=49*4/8=24.5 floor 24",
                 "w3 output: clique C0 verified, 294 Aut images with multiplicity, 49 distinct cliques, coverage 48 per vertex over 294*8/49=48, bound 4*294/48=24.5 -> 24; w1 q2_upper24_proof.txt same; w4 phase3 audit: images294 distinct49 coverage[48] bound49/2 floor24",
                 "theta(Q)^2=27.21453 > 24, so this is a genuine strict finite-level drop below theta(Q)^2"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["Finite-level n=2 only; no all-n extension; gives no strict upper bound Theta(Q)<theta(Q) or Theta(C7)<theta."],
    prior_art=["Row/column fibre / fractional-clique-cover bounds for strong products of vertex-transitive graphs (standard double counting)."],
    notes=["Clean elementary rigorous bound; independently re-proved by me."],
)

add(
    id="P3-ROWCOUNT-UPPER-23",
    title="Row-fibre integer relaxation over all 1379 maximal cliques of Q: alpha(Q_H^2) <= 23 (lead / Pod V c7-v-w4, independently reproduced)",
    claim="For S independent in Q^2, row counts m_x=|S_x| are integers 0..4 with sum_{x in C} m_x <= alpha(Q)=4 for every clique C of Q (hence for all maximal cliques). Maximising sum m_x over integer m satisfying these 1379 inequalities gives a rigorous upper bound. ILP optimum = 23.",
    files=[P + "members/c7-l-w3/outputs/gprime_structure.json", P + "members/c7-l-w4/outputs/phase3_audit.json", "runs/phase3/pod_v_verify/c7-v-w4/scripts/audit_alphaQ2_23.py", "runs/phase3/pod_v_verify/c7-v-w4/outputs/audit_alphaQ2_23.out", P + "members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt"],
    laws_checked=["validity of row-count relaxation: every independent S yields feasible integer m; max over relaxation >= alpha(Q^2); only maximal cliques needed since any clique is contained in a maximal clique and m>=0",
                  "alpha(Q)=4 exact (my MILP; w3/w4), all 1379 maximal cliques = 49 size 8 + 1330 size 7 (my BK enumeration and w4 agree)"],
    exact_checks=["my independent run (outputs/43_rowcount_ilp.txt/json): maximal cliques 1379 {7:1330,8:49}; row-count ILP over 49 vars m∈{0..4}, 1379 constraints: status optimal, objective 23, dual -23.000000000000252, m vector feasible all clique constraints, sum 23; LP relaxation value 24.5",
                 "Pod V c7-v-w4 audit_alphaQ2_23.out: same clique counts, all cliques/maximal true, ILP status 0, obj 23, dual -23.000000000000252; lead reproduced (RETRACTED note; bonus_lp_status says certified upper 23)",
                 "Note: my 2401-variable z-MILP with only clique constraints (both row+col) timed out at 120s with incumbent22/dual24 (outputs/42), not needed; the 49-variable row-count ILP is the sharp/valid 23 bound"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["Finite-level n=2 only; exact alpha(Q^2) not determined (lower 21); no all-n implication."],
    prior_art=["Row-fibre integer LP relaxation; fractional clique cover style bounds."],
    notes=["Important: upper 23 is rigorous without solving the 1672-vertex conflict ILP."],
)

add(
    id="P3-21SET-LOWER",
    title="w1 verified 21-set in Q_H^2 (C++ ILS); lift 1029 words C7^6 rate 3.1773805; products rate sqrt21",
    claim="w1 C++ ILS on G'=Q^2[Nbar(0)] found a 20-set; adding the origin gives a 21-set in Q^2. Verified: 21 distinct, 0 conflicts. set_Gprime entries are LOCAL indices into q2_meta['allowed'] (global interpretation invalid). Lift: 7^2*21=1029 words in C7^6 (H^2-invariant), rate 1029^(1/6)=3.1773805237; product with alpha(Q)=4 gives 84-set in Q^3 rate 84^(1/3)=4.379519; all-n rate sqrt21=4.5825757 (best known from Q).",
    files=[P + "members/c7-l-w1/outputs/q2_ils_cpp.json", P + "members/c7-l-w1/outputs/q2_ils_cpp_log.txt", P + "members/c7-l-w1/outputs/q2_ils_best_vertices.txt", P + "members/c7-l-w1/outputs/q2_21set.json", P + "members/c7-l-w1/outputs/verify_q2_21.txt", P + "members/c7-l-w1/scripts/verify_q2_21.py", P + "members/c7-l-w1/scripts/ils_q2.cpp", P + "members/c7-l-w4/outputs/phase3_audit.json"],
    laws_checked=["independence in strong product Q^2: pairwise check all 210 pairs; distinct; 0 conflicts",
                  "lift: pi:C7^3->Q_H surjective homomorphism with fibres size 7; independent I in Q^2 lifts to H^2-invariant code pi^{-2}(I) in C7^6 of size 49*|I|; rate (49*21)^(1/6)=1029^(1/6)",
                  "product: I21 x max 4-set gives 84-set in Q^3; rate 84^(1/3)"],
    exact_checks=["my scripts/41: w1 21set = [(0,0)] + [(v//49,v%49) for v in allowed[S]] => size 21 distinct True bad_pairs 0 independent True; wrong global interpretation gives 60 bad pairs; w4 phase3 audit: size21 pairs210 conflicts0 independent True",
                 "w1 verify_q2_21.txt: distinct21, Q^2 independent True, lifted size1029 independent True, lift rate 3.1773805236628263, Q^3 product size84 independent True",
                 "w5 phase2 20-set valid too: my 41 phase2_20set bad_pairs 0; its projection sizes 17,10 (phase2 q2_ils.json); w5 phase3 ILS witness 20 independent (w4 audit)"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Finite explicit code; does not determine alpha(Q^2) (upper23); lift rate 3.17738 < global C7 record 3.25884 so no corridor change; no all-n family approaching theta(Q)."],
    prior_art=["ILS maximum independent set heuristics; coset lift pi:C7^3->Q_H (Pod L phase2/3)."],
    notes=["I independently verified the 21-set itself; the 1029-word lift is verified by w1/w4 structurally via the homomorphism; I did not rebuild the 1029 words but checked rate."],
)

add(
    id="P3-ALPHA-Q2-OPEN",
    title="Exact alpha(Q_H^2): target 27 is FALSE; rigorous interval [21,23]; exact value OPEN",
    claim="The phase-2 target question alpha(Q^2)=27? is answered NO: 27 is impossible (<=23<27; even <=24 via elementary fibre bound). Combined verified lower 21 and upper 23: 21 <= alpha(Q^2) <= 23. Exact alpha(Q^2) is NOT determined; alpha(G') in [20,22]. No all-n theta-rate family; Theta(Q)>=sqrt21=4.5825757, still far below theta(Q)=5.21675475.",
    files=[P + "members/c7-l-w1/outputs/q2_ilp.json", P + "members/c7-l-w1/outputs/q2_ilp.txt", P + "members/c7-pod-l/outputs/bonus_lp_status.txt", P + "members/c7-pod-l/outputs/structural_milp_q2.json", P + "members/c7-l-w4/outputs/phase3_audit.json"],
    laws_checked=["exact methods attempted: w1 ILP 1672 free vars, 444587 constraints incl 444588 conflict edges +49 clique constraints, objective cut >=20: stopped ~180s without proven optimum/dual bound; w5 2401-var MILP timeout; w4 BBMC/BnB tests timeout; lead structural MILP (1672 vars +444588 edges +5159 clique rows) MILP timeout, LP bound 24.0 only; lead fibre2 LP unfinished; no completed exact optimum"],
    exact_checks=["rigorous bounds independently verified: lower 21 (my 41), upper 24 (my 41), upper 23 (my 43)",
                 "structural_milp_q2.json: lp_status0 lp_bound 23.999999999999947 nf1672 rows449747 edges444588; no MILP result (bonus_lp_status: MILP did not finish, no value claimed)",
                 "w1 q2_ilp.txt: STATUS did not complete ~3min; no valid optimum/dual; bounds 21<=alpha<=23",
                 "w4 phase3_audit: certified interval 21<=alpha(Q^2)<=24 before upper23; w4 test_bnb 25s/30s timed out best17/19"],
    verdict="CONDITIONAL",
    proof_gaps=["Gap 21 vs 23 open. Exact alpha(Q^2) NOT proved. No exact 24/27-set exists (27 impossible); 22/23-set neither found nor ruled out.",
                "Q^2 target equality Theta(Q)=theta(Q) remains OPEN; finite-level bounds do not imply all-n."],
    prior_art=["Phase2 [20,27]; phase3 improves to [21,23]."],
    notes=["EXPLICIT ANSWER to lead: no complete proof/equality/strict bound; alpha(Q^2) is not 27; exact value open in [21,23]."],
)

add(
    id="P3-RETRACTED-24SET",
    title="Lead exact_alpha_q2_milp 'total 24' was a 98-constraint fibre relaxation only; reported 24-set INVALID (76 conflicts) — retracted",
    claim="Lead script exact_alpha_q2_milp.py imposed only 98 row/column clique inequalities (49 cliques x row/col; no Q^2 conflict edges) on 1672 free vertices and returned obj23+origin=24. This is only an upper bound relaxation (same as fibre bound); its S is not an independent set. Lead added exact_alpha_q2_milp.RETRACTED.txt and replaced JSON: RETRACTED true, rigorous_interval [21,23], do_not_cite.",
    files=[P + "members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt", P + "members/c7-pod-l/outputs/exact_alpha_q2_milp.json", P + "members/c7-pod-l/scripts/exact_alpha_q2_milp.py"],
    laws_checked=["independence requires pairwise conflict constraints; none were present in exact_alpha_q2_milp.py; objective 24 therefore only upper bound (actually weaker than row-count integer 23)"],
    exact_checks=["my direct verification of old S (24 points [a,b,c,d] -> two Q vertices): distinct24, bad_pairs=76 in Q^2; lift rate would be 1176^(1/6)=3.24889 but invalid; not a code",
                 "retraction text: 'reported 24-set has 76 exact conflicts in Q_H^2'; rigorous interval [21,23]; do_not_cite exact_alpha_q2_milp.json/txt",
                 "NOTE: the retracted JSON was later rewritten to the RETRACTED marker; old S was read before rewrite; original txt now says RETRACTED"],
    verdict="OVERCLAIM",
    proof_gaps=["Corrected by lead's own retraction; must not appear in final docs as code or alpha=24. No residual overclaim if retraction honoured."],
    prior_art=["—"],
    notes=["My audit independently reproduced the 76 conflicts and agrees with retraction (Pod V c7-v-w1 also flagged it)."],
)

add(
    id="P3-THETA-AND-IMPLICATION",
    title="theta(Q)=theta^3/7=5.21675475274, theta(Q)^2=27.21453015024; theta'/Delsarte LP = theta; implication is ONE-WAY only",
    claim="theta(Q) = -35+98y-42y^2 with y=2cos(pi/7) = theta(C7)^3/7 = 5.216754752740535; theta(Q^2)=theta(Q)^2=theta(C7)^6/49=27.214530150240957 (27<...<28). theta'(Q)=theta(Q); Delsarte LP equals theta on Q and powers; no strict upper below theta(Q) found. Lifting pi:C7^3->Q gives Theta(Q)<=Theta(C7)^3/7 and Theta(C7)^3>=7Theta(Q). Hence Theta(Q)=theta(Q) => Theta(C7)=theta(C7); contrapositive Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q). Converse/'iff' is NOT valid.",
    files=[P2 + "PHASE2_RESULTS.md", P + "members/c7-l-w3/submission.json", P + "members/c7-l-w5/submission.json"],
    laws_checked=["numeric algebraic identity y=2cos(pi/7), y^3-y^2-2y+1=0; exact algebraic certificate accepted Phase2 Pod V",
                  "theta multiplicativity/equality on Q^2 computed phase2; theta'=theta; Delsarte LP=theta; no strict upper",
                  "implication direction: if Theta(Q)=theta(Q)=theta^3/7 then Theta(C7)>= (7Theta(Q))^{1/3}=theta, so Theta(C7)=theta. If Theta(C7)<theta then Theta(Q)<=Theta(C7)^3/7<theta^3/7=theta(Q). Converse: Theta(C7)=theta gives only Theta(Q)<=theta(Q) (already true), not equality."],
    exact_checks=["outputs/44_theta_algebra.txt: theta7=3.317667207394096; theta7^3/7=5.216754752740535; -35+98y-42y^2=5.216754752740542 diff 7.1e-15; cubic residual 0; theta(Q)^2=27.214530150241032 vs theta7^6/49 diff 7.8e-14; 27<theta^2<28",
                 "Phase2 lead_qh_bounds: theta_SDP 5.21675475278 optimal; theta' 5.21675475275; Delsarte LP 5.216754752740533; alpha 4; omega 8; fractional clique cover 6.125",
                 "phase3 w3 submission says 'Theta(Q)=theta(Q) iff Theta(C7)=theta(C7)' — this 'iff' is WRONG; only => holds. Flag in final docs."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["No strict upper bound below theta(Q); no all-n code family near theta(Q); proving Theta(Q)<theta(Q) would NOT prove Theta(C7)<theta(C7)."],
    prior_art=["Lovasz theta multiplicativity for vertex-transitive/Cayley; Delsarte LP; Schrijver theta'; Pod L phase1/2 quotient construction; Cycle-18 S18.1 quotient prior art."],
    notes=["One-way implication is the correct conditional equality theorem."],
)

add(
    id="P3-GPRIME-STRUCTURE",
    title="G'=Q^2[Nbar(0)] structure, spectrum/inertia, theta(G') open; w2 fractional Haemers no strict bound",
    claim="G' has 1672 vertices, 444588 edges, degrees 215..648 (not regular), 45 orbits under order-72 stabilizer K=(C6xC6)⋊S2, 42816 ordered-pair orbits; spectrum min/max -117.3359..543.4068; inertia (557,1115,0), inertia bound 557 (weak). omega(G')=64 (8-clique squared), fractional clique cover >=1672/64=26.125>26. theta(G') NOT computed; bounds 20<=alpha(G')<=theta(G')<=27.21453 (now alpha(G') in [20,22] from alpha(Q²) in[21,23]). w2 fractional Haemers probes no rank≤5; no strict theta(G')<theta(Q) or <26 certificate.",
    files=[P + "members/c7-l-w2/submission.json", P + "members/c7-l-w2/README.md", P + "members/c7-l-w3/submission.json", P + "members/c7-l-w4/outputs/phase3_audit.json", P + "members/c7-l-w4/scripts/01_audit_phase3.py"],
    laws_checked=["G' = conflict graph induced on allowed vertices (non-neighbours of 0 in Q^2); alpha(Q^2)=1+alpha(G') by vertex-transitivity/translation",
                  "spectrum/inertia of G' (numerical eigenvectors), inertia bound n0+min(n+,n-) = 557 weak; theta(G') requires orbit SDP 42816 variables — not solved",
                  "omega(G')=64 = omega(Q)^2 (product clique C_out x C); valid lower bound on clique number; fractional clique cover lower ≥1672/64=26.125 (dual of clique cover? ratio n/omega)"],
    exact_checks=["w4 phase3 audit: G' n1672 edges444588 complement952368 deg min215 max648 not regular; matches w3/w1; K order72 vertex orbits45 pair orbits42816; fix histogram {0:27,4:24,22:12,40:4,262:4,1672:1}",
                 "w2: 27 irreps (12 one-dim +15 two-dim), sum d*m=1672, sum m^2=42816; no theta(G') value",
                 "phase3 w2 submission: theta(G') not computed; fractional Haemers no strict bound; G' bounds only"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["No new alpha(Q^2) upper bound beyond row-fibre 23; theta(G') unknown; inertia weak."],
    prior_art=["Spectrum/inertia of induced quotient subgraphs; representation theory of stabilizer; fractional Haemers (Bukh-Cox)."],
    notes=["Useful structural data; not a solution ingredient."],
)

add(
    id="P3-ALLN-FAMILIES-AND-LIFTS",
    title="w5 all-n / linear / product / hom-transfer family analysis: no theta-rate family; lift rates",
    claim="No independent lines in Q (0/8); 112/400 independent lines in Q^2 (size7 rate7^(1/4)=1.6266); no dim-2 subgroup in Q^2 (49>theta(Q)^2). Product families: pure Q^2 blocks rate sqrt(20)=4.472136 (now sqrt(21)=4.582576 with 21-set), Q^2×Q (20*4)^(1/3)=4.308869 (now 84^(1/3)=4.379519), (Q^2)^2×Q 4.373448; pure Q² blocks best since 4<sqrt(m2). 168 bijective homs C7^2->Q give pullback Theta(Q)<=Theta(C7)^2, not pushforward of C7² codes. No all-n family approaching theta(Q); lifts: 20-set -> 980 words C7^6 rate 3.151648; 21-set -> 1029 words rate 3.1773805.",
    files=[P + "members/c7-l-w5/submission.json", P + "members/c7-l-w5/README.md", P + "members/c7-l-w5/outputs/q_families.json", P + "members/c7-l-w1/outputs/verify_q2_21.txt"],
    laws_checked=["linear codes in Q^n = subgroups avoiding T^n; rates 7^(1/n) etc.; product rates log-size/n; hom transfer direction pullback only"],
    exact_checks=["w5 q_families.log: independent lines Q 0; Q2 112/400; product rates {'pure_Q2_rate':4.47213595499958,'Q2xQ':4.308869380063767,'Q2xQ2xQ':4.3734482957731124}; best mix Q2 blocks; hom pushforward conflicts 24/45 for C7² code",
                 "w1 verify_q2_21: 21-set lifts to 1029 words C7^6 independent; rate 3.1773805236628263; Q^3 product size84 rate 4.379519139887889",
                 "NOTE w5 README/submission written before 21-set/upper23 landed; still says 20<=alpha<=27.214. Final root docs must update to [21,23]."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["No theta-rate family; w5 stale bounds need updating in final docs; no corridor change (lift rate below 3.25884)."],
    prior_art=["Coset lifts pi:C7^3->Q_H; product constructions; linear codes in Cayley schemes."],
    notes=["No all-n improvement beyond sqrt21; Q_H equality target unresolved."],
)

add(
    id="P3-DELSARTE-INTEGER-AND-SOLVER-STATUS",
    title="Parity Delsarte integer feasibility (M=27) timed out; M=26 feasible; no bound; lead LP/MILP extras no improvement",
    claim="Lead phase3 parity-Delsarte integer MILP for Q²: M=27 status time limit (60s then 240s), no infeasibility; M=26 feasible (45 nonneg integer orbit variables C, sum325, RHS325, M=26); parity reduction B_O=2C_O for nonzero orbits. This gives no upper bound. My recompute of the M=26 C vector: sumC=325, min Fourier value over all 66 dual orbit reps = +0.085805≥0 (valid necessary solution). Lead's reported min_fourier=-25.828 is a sign bug in its verification expression, not an infeasible solution.",
    files=[P + "members/c7-pod-l/outputs/delsarte_integer_Q2b.json", P + "members/c7-pod-l/outputs/delsarte_integer_Q2b.txt", P + "members/c7-pod-l/scripts/delsarte_integer_Q2b.py", P + "members/c7-pod-l/outputs/delsarte_int_M27.txt", P + "members/c7-pod-l/outputs/bonus_lp_status.txt"],
    laws_checked=["Delsarte/Fourier necessary conditions: b_g=|C∩(C+g)| integers, b_0=M, b_g=0 for T, sum b=M², Fourier bhat(a)>=0; parity B_O even for nonzero orbits because -I in L; integer orbit sums; all necessary only",
                  "M=27 timeout => no conclusion; M=26 feasible => cannot rule out 26 (indeed 26 already ruled out by fibre bound 23); Delsarte integer is weaker than row-count ILP 23"],
    exact_checks=["lead delsarte_integer_Q2b.json: M27 status1 feasibleFalse time60.009; M26 status0 feasibleTrue time0.1048 sumC325 lenC45 min_fourier -25.828 (bug)",
                 "my recompute using rebuilt L, 66 orbits, K: C sums325, min over dual reps of M+2ΣC K = +0.085805, max676, 0 negative; so C is Delsarte-feasible necessary state; the reported negative min_fourier is a verification formula sign/index error",
                 "lead delsarte_int_M27.txt: M27 tlim240 status1 time240.02 rhs351 ub_minmax [54,351] nv45; no infeasibility",
                 "bonus_lp_status.txt: structural MILP LP optimum 24.0 exactly; MILP did not finish; fibre2 LP did not finish; no further certified bounds"],
    verdict="OPEN",
    proof_gaps=["No upper bound from Delsarte integer (M27 unresolved); M26 feasible. Not a candidate for exact α. Delsarte LP equals theta=27.2145 (phase2); integer parity is weaker than 23 bound."],
    prior_art=["Delsarte LP for codes in abelian Cayley schemes; integer/parity strengthening; Horn/linear programming bounds."],
    notes=["Lead's min_fourier field is a verification bug; solution actually Fourier-positive. Check final docs don't cite negative."],
)

add(
    id="P3-FINAL-ROOT-DOCS-AUDIT",
    title="Pod L phase-3 root docs audit (14:28): PHASE3_RESULTS, LEDGER, BLOCKER, POD_REPORT.md/json, ROSTER — honest, retraction honoured, one-way implication corrected",
    claim="Root docs present 14:28 EST (107 files): PHASE3_RESULTS.md, LEDGER.md, BLOCKER.md, POD_REPORT.md/json, ROSTER.json (README.md not yet at snapshot). Executive verdict: corridor unchanged; alpha(Q^2) in [21,23] rigorous, exact in {21,22,23} open; no theta-tightness decision; no all-n theta-rate family; no strict multiplicative upper bound below theta(Q); retraction of lead exact_alpha_q2_milp recorded; conditional implication retained as one-way.",
    files=[P + "PHASE3_RESULTS.md", P + "LEDGER.md", P + "BLOCKER.md", P + "POD_REPORT.md", P + "POD_REPORT.json", P + "ROSTER.json"],
    laws_checked=["no finite-level overclaim: alpha(Q^2)<=23<theta(Q)^2=27.21453 labelled strict finite gap only; no Theta(Q)<theta(Q) or Theta(C7)<theta claim; Theta(Q)=theta(Q) open",
                  "retraction honoured: PHASE3_RESULTS §5/POD_REPORT key result 7/LEDGER P3-09/BLOCKER P3-8 all say exact_alpha_q2_milp was 98 fibre inequalities only, reported 24-set has 76 conflicts, objective24 fibre relaxation only, overwritten RETRACTED, not cited as code/bound",
                  "theta implication corrected: final root docs say Theta(Q)=theta(Q) => Theta(C7)=theta(C7) only; contrapositive C7<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q); converse NOT established (PHASE3_RESULTS §0/§4, LEDGER P3-13 'not equivalence', BLOCKER Q-star-asymptotic, POD_REPORT key result 8); w3 submission/README corrected likewise; earlier 'iff' wording removed",
                  "bounds match my independent checks: lower21 verified, upper24 row-fibre, upper23 row-count ILP over 1379 maximal cliques; exact alpha open; no invalid value cited"],
    exact_checks=["PHASE3_RESULTS: '21 <= alpha(Q^2) <= 23' (was [20,27]); 'Exact alpha(Q^2) in {21,22,23} remains open'; 'No theta-tightness decision'; 'Retraction recorded'; 'Conditional implication retained: Theta(Q)=theta(Q) => Theta(C7)=theta(C7)... converse not established'",
                 "LEDGER P3-13: 'Theta(Q)=theta(Q) => Theta(C7)=theta(C7); contrapositive ...; converse not established'; status summary 'conditional implication (not equivalence) retained'",
                 "BLOCKER Q-star-asymptotic: 'Positive => Theta(C7)=theta(C7); Negative => refutes this equality target only'; Q-star-upper no multiplicative <theta(Q); exact alpha open",
                 "POD_REPORT key result 8: 'Conditional (only => established): Theta(Q)=theta(Q) => Theta(C7)=theta(C7); ... converse not established'; key result 7 retraction; key result 6 no theta-rate family",
                 "my receipts: outputs/41 (21-set valid, upper24), outputs/43 (row-count ILP 23), outputs/42 (z-MILP timeout dual24 not used), outputs/44 (theta algebra)"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Root README.md not present at snapshot (107 files incl six root docs); not required for claims. w2/w4 worker READMEs may still cite older [21,24]; root docs authoritative and explicitly say w4 final [21,24] superseded by upper23, w5 updated.",
                "Remaining open: exact alpha(Q^2) in {21,22,23}; theta(Q)=theta(Q) asymptotic; no strict upper bound; no equality proof."],
    prior_art=["Phase2 Q_H receipts; Pod V c7-v-w4/w5 row-count audit; w1 ILS; w3 fibre."],
    notes=["EXPLICIT ANSWER: no complete proof / equality / strict bound exists in Pod L phase 3; alpha(Q^2) is NOT 27; best rigorous result is 21<=alpha(Q^2)<=23; Q_H theta-tightness remains open."],
)

sub = {
    "worker": "c7-v-w2",
    "pod": "pod_v_verify",
    "target_pod": "pod_l_lower",
    "phase": 3,
    "timeline_tree": "tree-6be26c8968d658d3",
    "shared_task": "task-65",
    "calibration_refs": {
        "qh_receipts": "outputs/41_qh_phase3_receipts.json",
        "fibre_lp_allcliques": "outputs/42_fibre_lp_allcliques.json",
        "rowcount_ilp": "outputs/43_rowcount_ilp.json",
        "theta_algebra": "outputs/44_theta_algebra.txt",
    },
    "summary": {
        "n_candidates": len(C),
        "solution_claims": 0,
        "corridor_moved": False,
        "verdict_counts": {},
        "headline": "alpha(Q_H^2): rigorous interval [21,23]; NOT 27; exact open. Lower 21-set independently verified; upper24 row-fibre elementary; upper23 row-count ILP over all 1379 maximal cliques independently reproduced. Lead 'exact 24-set' was fibre relaxation only (76 conflicts) and retracted. Theta(Q)=5.21675475274, theta(Q)^2=27.21453; theta'=theta; no strict upper bound; no all-n theta-rate family; only one-way implication Theta(Q)=theta(Q)=>Theta(C7)=theta (iff in w3 submission is wrong). No complete proof; no equality or strict bound obtained.",
    },
    "doc_issues": [
        "Root README.md absent at snapshot 14:28:50 (107 files; other six root docs present).",
        "Earlier PHASE3_RESULTS/w3 submission asserted 'Theta(Q)=theta(Q) iff Theta(C7)=theta(C7)' / 'conditional equivalence'; corrected in final root docs to one-way implication (Theta(Q)=theta(Q) => Theta(C7)=theta(C7)); witness: Theta(C7)=theta only implies Theta(Q)<=theta(Q), already true; proving Theta(Q)<theta(Q) does NOT prove Theta(C7)<theta(C7). w3 submission/README updated; grep of final root docs confirms no iff claim remains.",
        "Lead exact_alpha_q2_milp output was a relaxation only (98 fibre inequalities, no conflict edges); reported S has 76 conflicts in Q^2; lead added RETRACTED notice and rewrote JSON; root docs acknowledge; not cited as code/bound. Good correction.",
        "Delsarte integer Q2b reported min_fourier=-25.828 for M=26 solution; my rebuild gives min Fourier +0.085805>=0 (their verification expression has a sign bug). M=26 feasible necessary condition only; M=27 timed out (no infeasibility); no bound from Delsarte.",
        "w5 README earlier said 20<=alpha<=27.2145 and no 21..27 set; later w1 found 21-set and w3/row-count bounds 24/23. Root docs say w5 updated to [21,23]; my check of earlier snapshot was stale.",
        "Phase2 verify_q2_20.json has 'independent_Q2': false due variable shadowing in verify_q2_20.py, while its txt printed True and my independent check confirms the 20-set is independent (190 pairs, 0 conflicts); minor historical bug, not phase3 claim.",
        "w1 exact ILP q2_ilp did not complete (~3 min) and no bound cited; structural MILP MILP timeout LP24.0; fibre2 LP unfinished; w4 BBMC/BnB timeouts; all honestly labelled scratch/timeout.",
        "theta(Q) exact algebraic expression checked numerically to 7e-15 (cubic residual 0); exact algebraic certificate accepted from Phase2 Pod V.",
    ],
    "audited_candidates": C,
}
sub["summary"]["n_candidates"] = len(C)
sub["summary"]["verdict_counts"] = dict(Counter(c["verdict"] for c in C))
with open(OUT, "w") as fh:
    json.dump(sub, fh, indent=2)
print("wrote", OUT, "with", len(C), "candidates:", sub["summary"]["verdict_counts"])
