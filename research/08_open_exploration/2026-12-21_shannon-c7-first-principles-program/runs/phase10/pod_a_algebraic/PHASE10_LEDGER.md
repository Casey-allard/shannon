# PHASE10_LEDGER.md — Pod A Round 10

## A. Genuinely new results

| id | statement | status | evidence |
|---|---|---|---|
| P10-1 | Gibbs coupling q has both marginals p (KKT); `H(p)−L_n=H(Y|X)−nΛ_n ln(1/s)`; new nonlinear lower bound `H−L_n ≥ Σ_x p_x h(p_x/m_n)−nΛ_n ln(1/s)` | **proved (identity + inequality)** | w3 phase10_entropy_attack.json; identity residual 4.4e−16 |
| P10-2 | At tightest candidate u1 hyperplane n3: RHS=+.11745586>0, actual gap .29403464, Σp h=.56749291, nΛln=.45003705 | **verified/computed** | w3; w5 |
| P10-3 | n=1 exact global minimizer: support {0,1,2,3,5}; m1=(1+s−s²)/(5−s−s²), D=1+s−s², p=(m/D,m(1−s)/D,m(1−s)/D,m/D,m); H,c,gap17 values; c .328–.331, gap17>0 all window | **computer-assisted exact KKT enumeration (127 supports) + exact rational dual feasibility** | w2 README/submission entropy_gap_analysis.json |
| P10-4 | n=2 non-product KKT candidates: m(.56)=.091162998<m1²=.09123726, m(.58)=.092265388<.09274170, m(.60)=.093257070<.09420645; c=.215676/.197340/.181535; gap17=.281657/.245738/.214796; u1 m=.090851972 tied product, c=.224005, gap17=.298103 | **exact rational KKT candidates; global optimality open** | w2 entropy_gap_analysis.json |
| P10-5 | m_n=m1^n FAILS for s>u1 (n=2 exact candidates beat product); full-support KKT point is unique product (W_s^{-1}1)^{⊗n}, value m1^n, boundary minimizers lower | **observed exact KKT structure; non-product beats product** | w2; lead note |
| P10-6 | DNN copositive SDP lower bounds for n=2 m: .09085207(.56), .09085221(.58), .09085115(.60) (SCS), gap~3e−4 to candidates | **numerical rigorous-ish lower bracket; global optimality not closed** | w2 |
| P10-7 | u1 face: F7² 8 lines none avoids B²\{0}; F7³ 57 lines, exactly 8 avoid B³\{0}; orthogonal hyperplanes size49 give p uniform with norm²=1/49=7^{-2}, H=ln49=2ln7 attaining both floors exactly | **exact enumeration** | w1 01_box_line_check |
| P10-8 | Tensor Delsarte LP norm bounds n1 .3014166, n2 .0908520 (Smin4.451746642), n3 .0273843 (Smin9.392812644); H2 lower only 2.398524/3.597786 below floors 2.594547/3.89182 | **computed; LP insufficient** | w1 03_delsarte_lp_nd |
| P10-9 | n=2 nonlinear vertex p2 (support21, residual1.5e−15): norm²=.0631731563≤floor .0746797084; H=2.8465342631≥floor2.5945468654≥(17/16)L2=2.5484315111 | **verified numeric vertex + floors** | w1 04_n2_face_opt |
| P10-10 | n=2 Frank-Wolfe norm ascent (120 starts+6 SLSQP) best norm²=.0631731563, min H=2.8465342631 at p2; no violation; sparse reweighted-L1 n2 norm .05463205 H3.008276, n3 iterate norm .01220214 H4.564556 (partial) | **numeric search negative** | w1 |
| P10-11 | w4 nonconvex multistart n1..5,s=u1..0.6: 0 violations; all c>0,gap17>0; min window c=.0980115451 at u1 hyperplane n3; max qx ratio .9332; correlated beats product for s>u1 | **numeric search negative** | w4 phase10_search.json |
| P10-12 | Lead n1/n2 multistart agrees; n2 s=.6 local min c≈.173 has m≈.093264>w2 global candidate .09325707 — not a counterexample; only global minimizers count | **caution/negative** | lead entropy_n1/n2.json |
| P10-13 | w5 verification: hyperplane n3 W1(u1) PSD eigenvalues [2.109916,1.692021,.753020,0,0,.753020,1.692021], W3 p=m·1 (dev6.94e−18), m=θ^{-3}; 11 candidate rows + cap-collision pass; n1 exact rational intervals; definitions consistent (I_q=KL(q‖p⊗p), residual8e−15). Rigorous Fraction interval/log certifier over s∈[0.55495813208737,3/5] for n=1 Branch-A global minimizer: H−(17/16)L lower .11134, H2−(17/16)L lower .070474, (2/3)nln7 floors positive | **PASS** | w5 phase10_results.json, peers_and_definitions.json |

## B. Open / blockers

| id | statement | status |
|---|---|---|
| P10-14 | Uniform positivity of (★): Σp h(p/m_n) ≥ nΛ_n ln(1/s)+c n for all global minimizers | **open** |
| P10-15 | `H≥(17/16)L_n` / any c>0 in H≥L_n+c n for all global minimizers | **open** |
| P10-16 | u1-face norm/collision floor `‖p‖²≤7^{−2n/3}` for all p∈P_n (equiv H≥H2≥(2/3)nln7) | **open; tight at hyperplanes; nonlinear vertices exist** |
| P10-17 | Global optimality certification for n≥2 (DNN gap ~3e−4; higher copositive/interval B&B/exact support enumeration) | **open** |
| P10-18 | All-n/s>u1 proof (classification of boundary supports or entropy argument without classification; u1 worst-case not proved) | **open** |
| P10-19 | Certified counterexample global minimizer violating floors/c>0 | **none found** |

## C. Conclusions

No proof of any positive uniform beta or c>0; no counterexample. New
nonlinear conditional-entropy identity/bound (★) is positive at tightest
candidate and is the most promising new route. n=1 exact global solved;
n=2 non-product exact KKT candidates beat product but global certification
open. u1-face norm floor remains open; linear/tensor LP insufficient;
nonlinear vertex passes. Corridor unchanged; no finite-level Θ claim.
