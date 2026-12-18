# W4_SP — SP after the concave-G kill: the diagonal-deficit route, calibration, and screened all-n entropy-floor targets

**Timeline:** tree-bba8c42c2ad1a828 · task w4-sp  
**Shared task:** task-38 (owner w4-sp)  
**Date:** 2026-12-17  
**Write scope:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_SP.md only. No commit. No other file written.  
**Corridor:** unchanged. This is a diagnostic memo: it proves no new upper bound and makes **no corridor claim**.

**Inputs read.** WAVE3/W3_C1SP.md (full); WAVE3_INTEGRATION.md (F6, W4-06, status/obligation sections); WAVE3_VERIFY.md §1 (independent support-73 replay); WAVE1/W1_IT.md W1-IT-02 and §5; WAVE1/W1_GAME.md W1-GAME-03; primary prior source research/07_mechanism_campaigns/operation_c7_crash/phase2/entropy-mechanism/README.md §1/EM-1 (read on wick). Targeted archive queries on wick (diagonal deficit eta entropy floor; entropy floor diagonal deficit eta Delta; entropy floor SP minimiser Delta_n; entropy floor prove Delta_n lower bound; entropy lower bound minimizer C7) surfaced EM-1, W3-C1SP §4.3, and W3_INTEGRATION W4-06 but no other all-n entropy-floor inequality. All numerical work below was on ssh wick, CPU only, NumPy, via transient /tmp/w4sp_*.py scripts; no repo script was added.

## 0. Bottom line

1. **No all-n entropy-floor proof was found; the W4-06 PASS criterion is not met.** SP (exists s0 in (u1,3/5), c>0, forall n: Delta_n(s0) >= c) remains **OPEN** and is not refuted: no recorded branch or KKT point has Delta <= 0. The record-level numerical floor is Delta = 0.132092123 at the n=3 33-code, s=.60.
2. **The diagonal-deficit route reduces SP to an exponential collision bound, not to a constant eta bound.** The exact chain Delta >= -(1/n) ln(1-eta) >= eta/n is elementary and holds for every p with m=p^T W p, eta=1-||p||_2^2/m (not only KKT points). Calibrating the sharper logarithmic form gives a record floor of **0.104430322** at s=.60 (33-code), below the older .14164 from the n<=4 grid (which did not include the 33-code branch), and **0.173340872** at s=.56 (n=2/4 product branch). The new n=3 support-73 candidate has diagonal floor 0.125287846.
3. **The literal linear inequality Delta >= eta/n cannot prove any n-uniform positive floor.** Since 0 <= eta <= 1, its right side is at most 1/n, independent of any conjecture about eta. On the product branch at s=.60, Delta_{2k}=0.181535178 is constant while eta_{2k}/(2k) -> 0 (e.g. .123348 at n=2, .108134 at n=4, .08475 at n=8). Any proof through the diagonal statistic must use the **logarithmic** form and prove 1-eta_n(s0) <= exp(-c n) for all n (the exponential diagonal-deficit target ED below), which is stronger than merely eta_n >= c0 > 0.
4. **Other screened entropy-floor candidates do not give an all-n constant either.** Conditional-entropy Rényi bounds are valid but numerically weaker than the diagonal bound on the binding rows; the support/max-atom cap bound is O(m_n) -> 0 (observed minima ~3e-5); the proved entropy-slope inequality Delta <= F_s(Lambda) is an upper, not lower, envelope; the literal concave-G template stays dead (W3-C1SP §4.2). No replacement G is proposed.
5. **Quantifier and certification caveats.** All branch values in this memo are evaluations at recorded/refined KKT branches, not certified global minima for n>=3. SP is defined with min over p in argmin m_n(s0) of Delta; at n>=3 the global-optimality status is unchanged from W3 (the support-73 point is only an independently replayed strict local KKT candidate). The u1 endpoint is excluded from the SP window and has an unresolved degenerate optimal face.

## 1. Exact diagonal-deficit identities and audit

For p in Delta, let m=p^T W_s^{tensor n} p, H=H(p), and define

    Delta_n(s;p) = (H(p) + ln m)/n,
    eta_n(s;p)   = 1 - ||p||_2^2 / m = 1 - q_x,
    q_x          = ||p||_2^2 / m = sum_x p_x^2 / m  (the diagonal share of q),
    a_x          = 1 - p_x/m  (x in supp p).

Since W_s=I+sA has nonnegative entries, diagonal 1, and s>0, m=||p||_2^2+s p^T A p >= ||p||_2^2, hence 0 <= eta <= 1 and q_x=1-eta in [0,1] for every probability p. Identities:

    n Delta_n = H(p) + ln m = sum_{x in supp p} p_x ln(m/p_x) = sum_x p_x [-ln(1-a_x)],
    eta_n = sum_x p_x a_x = s p^T A p / m.

The first equality is algebraic given m>0; at a KKT point (W p)_x=m on the support and W_xx=1, so p_x <= m and a_x in [0,1]. The diagonal chain is two lines:

    H >= H_2 = -ln sum_x p_x^2 = -ln(||p||_2^2)
    => n Delta_n >= H_2 + ln m = -ln(||p||_2^2/m) = -ln(1-eta_n)
    => Delta_n >= -(1/n) ln(1-eta_n) >= eta_n/n ,

using -ln(1-a) >= a and -ln(1-eta) >= eta. This is EM-1 of research/07_mechanism_campaigns/operation_c7_crash/phase2/entropy-mechanism/README.md:9-10,18-20; it is a universal entropy-energy inequality, with equality requiring simultaneously H=H_2 and p^T W p = sum p_x^2 (e.g. uniform on a nonadjacent two-point set gives the Delta=0 equality control recorded in itgap-proof/README.md:60). Note the Jensen route sum p_x ln(m/p_x) >= sum p_x(1-p_x/m)=eta gives only Delta>=eta/n; the Rényi-2 route and -ln(1-eta)>=eta give the strictly sharper logarithmic bound on every point with eta>0.

**Calibration check (new, including the W3 support-73 candidate).** In the table, L_2 := -(1/n) ln(1-eta) is the diagonal/Rényi-2 bound and L_1 := eta/n is the linear bound; Delta-L_2=(H-H_2)/n >=0. All values were recomputed from the stored vectors on wick; eta=1-||p||^2/m agreed with sum p_x a_x to roundoff, and the identity H(p)+ln m = sum p_x ln(m/p_x) held to roundoff. The grid files are research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz; the 33-code is research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy; support-73 was parsed from WAVE3/W3_C1SP.md:239,243 (printed weights sum to 1.000000000000398), and an exact-support solve of W_SS p = m 1, 1^T p=1 reproduced them to <5e-14 with m=0.028594941714458227, KKT residual 1.0e-17, off-support slack 0.00729135 (W3_VERIFY §1 independently PASSes this point).

### 1.1 Branch table at s = 3/5 (s=.60)

| branch | n | |S| | m | H | Delta | eta | L_2 | L_1 | Delta-L_2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| grid p1 | 1 | 5 | .306930693 | 1.51166412 | .330530804 | .229958480 | .261310843 | .229958480 | .0692199609 |
| grid p2 (S20) | 2 | 20 | .0932570702 | 2.73546576 | .181535178 | .246696870 | .141643785 | .123348435 | .0398913934 |
| grid p3 block (local) | 3 | 100 | .0286234572 | 4.24712988 | .231200387 | .419925313 | .181532804 | .139975104 | .0496675826 |
| grid p4 = p2 tensor p2 | 4 | 400 | .00869688114 | 5.47093152 | .181535178 | .432534395 | .141643785 | .108133599 | .0398913934 |
| 33-code branch | 3 | 66 | .0286046395 | 3.95046272 | .132092123 | .268962824 | .104430322 | .0896542748 | .0276618013 |
| support-73 candidate (exact KKT) | 3 | 73 | .0285949417 | 4.04167775 | .162384102 | .313303966 | .125287846 | .104434655 | .0370962554 |
| n=5 product p1 x p2 x p2 | 5 | 2000 | .00266933975 | 6.98259564 | .211334303 | .563027923 | .165577196 | .112605585 | .045757107 |
| n=5 dir1 (recorded local) | 5 | 1438 | .00271589733 | 6.98949047 | .216171520 | .593829491 | .180196447 | .118765898 | .035975073 |
| n=5 sparse500 (recorded local) | 5 | 1168 | .00271928319 | 6.78744529 | .176011664 | .512036461 | .143502918 | .102407292 | .032508746 |

Notes. The n=5 dir1/sparse500 vectors are the phase-3 local records from research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/; they are not global minima (their m exceeds the n=5 product m=.00266933975) and are included only as branch calibration. The 33-code and support-73 branches at n=3 are likewise local KKT records, not global certificates. The grid p3 block and n=4 product are the old block product branch. The grid p1 row at .60 has 5 support elements; the grid p2 has 20 support elements (S20); the .56 p2 has 21 (S21).

**Summary across the coupling grid** (minimum over all recorded branches at each s; the least L_2 values are the limiting diagonal-route evidence):

| s | min Delta (branch) | min L_2 (branch) | min L_1 (branch) |
|---:|---:|---:|---:|
| u1=.554958 | .2240052 (p2) | .1816760 (p2/p4) | .1259387 (n5 product) |
| .560000 | .2156756 (p4/p2) | .1733409 (p4/p2) | .1233959 (n5 product) |
| .580000 | .1973404 (p2/p4) | .1563968 (p2/p4) | .1162632 (p4) |
| .600000 | .1320921 (33-code) | .1044303 (33-code) | .0896543 (33-code) |

So the old EM-1 numerical floor .14164 is **superseded as a record-level diagonal observation** by .104430322 once the 33-code branch is included; the support-73 candidate does not lower it (.125287846). At s=.56 the diagonal floor is .173340872, materially larger than at s=.60; this is a calibration observation only, not a proof at either s. The overall record Delta floor over these rows is .132092123 (33-code, s=.60); the smallest Delta among the n=5 local records is .176011664 > .132092123.

### 1.2 What the diagonal route would need

Let

    ED(s0,c):  exists s0 in (u1,3/5), c>0 such that for all n and every p in Argmin m_n(s0),
               q_x(n,s0;p) = ||p||_2^2 / m_n(s0) <= exp(-c n).

If ED(s0,c) holds, the exact chain gives Delta_n(s0;p) >= c for every minimizer, hence **ED => SP with the same c**. The converse is not asserted: Delta>=c does not force the Rényi-2 diagonal bound to be at level c (the Delta-L_2=(H-H_2)/n gap can be positive). Consequently ED is a strictly stronger sufficient target, not a reformulation of SP, and should not be advertised as easier. It is also exactly the missing lemma EM-1 names: eta_n(s) >= 1-exp(-c n). Proving only eta_n(s0)>=c0>0 gives

    Delta_n(s0) >= eta_n(s0)/n >= c0/n -> 0,

and the same is true on every distribution because eta<=1, so eta/n <= 1/n. On the s=.60 product branch p2^tensor k (n=2k), q_x,2k=q_x,2^k with q_x,2=1-eta_2=.75330313..., so eta_{2k}=1-q_x,2^k -> 1 but eta_{2k}/(2k) -> 0, while Delta_{2k}=.181535178 stays constant. Numerically eta/n is .123348 at n=2, .108134 at n=4, and .08475 at n=8 on this branch. Thus any attempt to use only the linear eta/n consequence of the diagonal-deficit inequality cannot close SP — this is an algebraic obstruction, not a failed numerical search.

## 2. Other all-n entropy-floor candidates screened

### 2.1 Conditional-entropy bounds (valid, weaker)

For the Gibbs pair q(x,y)=p_x p_y W_xy/m, put q_x(y)=q(y|x)=p_y W_xy/m and Lambda=E_q[a]/n. The exact bridge identity (Stage-30 / itgap-proof/README.md; rechecked here) is

    H(Y|X) = n(Delta_n + Lambda ln(1/s)).

For any distribution q_x supported on the neighbours-or-equal of x, splitting off its atom at x gives H(q_x) >= h_2(q_x(x)) = h_2(p_x/m), where h_2 is binary entropy. Also H(q_x) >= -ln sum_y q_x(y)^2 (Rényi-2). Therefore the following are valid lower bounds on Delta:

    L_cond,h2 = (1/n) sum_x p_x h_2(p_x/m) - Lambda ln(1/s),
    L_cond,R2 = -(1/n) sum_x p_x ln( sum_y q_x(y)^2 ) - Lambda ln(1/s).

Both were evaluated on all recorded branches (with Lambda obtained from the exact bridge identity; max identity residual on rounded grid endpoints 1.4e-7, exact branches <=1e-10). Minima over the record: L_cond,h2 = .031352 (grid p4, u1; at s=.60 its min is .056854 at p4); L_cond,R2 = .091724 (33-code, s=.60). The diagonal bound has min .104430 (33-code, s=.60) and at s=.60 the conditional bounds are lower on every row. They use only the single atom p_x/m or conditional collision and do not involve a new uniform all-n lower bound; they are screened out as proof targets, not refuted as inequalities.

### 2.2 Cap / max-atom bound degenerates

KKT gives p_x <= m for every support point. If one uses only that cap and sum p_x=1, the sharpest entropy lower bound is attained at a vertex of the capped simplex: with k=floor(1/m), r=1-km, H_cap(m)=-(1-r)ln m-r ln r. Then

    H_cap(m)+ln m = r ln(m/r) <= m/e   (maximized at r=m/e),
    so  (H_cap(m)+ln m)/n <= m_n/(e n) -> 0  as n->infinity

(indeed m_n<=m_1(s)^n and m_1(s)<1 on the window). Numerically the cap bound is tiny: its overall minimum over our recorded rows is 2.765e-5 (n=5 product, u1), and its minimum at s=.60 is 3.504e-5 (grid p4). The cruder H>=-ln m bound is the tautology Delta>=0. Thus neither max-atom/cap alone nor the support-size consequence can give an n-uniform positive c.

### 2.3 Entropy-slope upper envelope and the dead concave-G template

The proved entropy-slope inequality (Stage 30 Thm S30-3A.Bridge, recorded in WAVE1/W1_IT.md:143-155) is

    Delta_n <= F_s(Lambda_n),   F_s(x)=h_2(x)+x ln(2s),

an **upper** bound on Delta in terms of Lambda. It cannot by itself give a lower floor on Delta; recorded slacks F_s(Lambda)-Delta are .268338806 (n=2,.60) and .307221424 (n=3 33-code,.60) (W3-C1SP §4.1). The literal W1-IT-02 composition template requiring concave nondecreasing G with F_s(G(x))<=x-eps near 0 is impossible by W3-C1SP §4.2 (W3_C1SP.md:186-192); we did not retry it and write no replacement G. No nonconcave G with a usable all-n theorem is proposed (the condition can trivially encode finite data and is not an inequality mechanism).

### 2.4 Other routes noted but not promoted

- **Block-product P1.** If the product branch were the global minimizer at some s0, the diagonal/Delta floor would reduce to the finite n=1,2 values (e.g. at s=.56, Delta_1=.328812, Delta_2=.215676; at s=.60 these are .330531/.181535 but the 33-code and support-73 n=3 branches are lower, and P1 is already refuted at .60 by the 33-code branch). P1 is not available as an all-n hypothesis; a restricted P1 on [u1,.5957] is an unproved separate conjecture, not an entropy-floor proof.
- **Bias-conditioned IT-GAP (EM-4).** It is a different conditional entropy strategy; the bias separator dies at d=3 (entropy-mechanism README §6), and no all-n inequality was obtained here.
- **W1-IT-03 Lambda-Shearer / fractional cover.** That is a theta-strength entropy inequality (it does not prove strictness); it does not provide the SP floor.

## 3. Status ledger

| item | status after this file | evidence |
|---|---|---|
| SP entropy floor | **OPEN; not refuted** | no recorded branch/KKT point has Delta<=0; record-level min .132092123 (33-code,.60); n=5 local min .1760; no all-n proof |
| diagonal Rényi-2 inequality Delta>=-(1/n)ln(1-eta)>=eta/n | **PROVED** (elementary, all p) | §1; exact residual checks on all rows |
| literal linear Delta>=eta/n as an SP proof | **cannot yield uniform c** | eta<=1 => RHS<=1/n; product branch eta/(2k)->0 while Delta=.181535 fixed |
| exponential diagonal target ED (q_x<=exp(-cn)) | **OPEN; sufficient for SP, stronger** | observed c limits: .104430322 at s=.60 (33-code), .173340872 at s=.56 (p2/p4); no proof, no counterexample |
| conditional-atom / conditional-Rényi bounds | **valid inequalities; numerically weaker** | minima .031352 and .091724 vs diagonal .104430 |
| max-atom cap bound | **valid but O(m_n)->0** | H_cap+lnm<=m/e; observed minima ~3e-5 |
| entropy-slope Delta<=F_s(Lambda) | **PROVED upper bound only** | not a lower floor; slacks .2683/.3072 |
| W1-IT-02 literal concave-G template | **IMPOSSIBLE (W3 lemma); remains killed** | W3-C1SP §4.2; not retried |
| P1 block product | **REFUTED at s=.60; not available** | 33-code/support-73 branches lower; restricted window unproved |
| corridor | unchanged; no claim | this memo only calibrates diagnostics |

**W4-06 acceptance/verdict.** PASS would be an explicit n-uniform c>0 at some s0; not obtained. A KILL of SP would be a feasible/KKT point with Delta<=0; none recorded. Failure of the linear eta/n route is an algebraic obstruction (not an SP kill); failure of a candidate bound is not a kill. W4-06 remains OPEN for a new inequality, and SP itself remains OPEN.

## 4. Reproduction and next falsifiers

**Reproduction (wick).** Transient scripts /tmp/w4sp_stage1.py, /tmp/w4sp_stage2.py, /tmp/w4sp_stage3.py, /tmp/w4sp_stage4.py under /home/callard/shannon/.venv/bin/python -B -W error (CPU only). They load the stored branches, apply W_s=I+sA coordinatewise, compute m=p^T W_s^{tensor n}p, H, Delta, eta, L_2, L_1, the KKT residuals, and the conditional/entropy-slope diagnostics. Key checks: KKT residuals at exact support-73 solve 1.0e-17; grid branch residuals from 1e-14 to 1e-8 due to stored rounding; identity eta=sum p_x a_x to <1e-15 on exact vectors; all Delta-L_2=(H-H_2)/n>=0. The support-73 parse and exact-support solve agree to printed precision with W3_C1SP Appendix A and W3_VERIFY §1; no external solver beyond NumPy linear algebra was needed. No GPU was used.

**Pre-registered next falsifiers (candidates, not claims).**

1. **ED candidate at s0=14/25 (0.56), c=0.17:** the largest record-level diagonal floor observed on the grid is .173340872; ED(.56,.17) is consistent with all recorded branches at s=.56 (p2 q_x=.707030 < exp(-.34)=.711770; p4 same). A KKT/global minimizer at s=.56 with q_x > exp(-.17 n) would falsify this candidate (not SP).
2. **ED candidate at s0=3/5, c=0.10:** consistent with all recorded branches at s=.60 (33-code q_x=.731037 < exp(-.30)=.740818; support-73 q_x=.686696 < .740818; p2 q_x=.753303 < exp(-.20)=.818731); it is a weaker numerical target than the s=.56 candidate. A KKT point at s=.60 with q_x > exp(-0.10 n) would falsify this candidate (not SP).
3. **Search n>=5 for lower-Delta minimizers and for worst-case argmin Delta** (red-team5 U1): a lower-H / higher-q_x global minimizer at fixed n,s0 would lower the record diagonal floor; W3 already shows the support-73/33-code branches move the n=3 floor. Branch continuation near s=.5957 and the n=5/n=6 nonproduct landscape are the natural next tests, coordinated with W4-07.
4. **Prove or refute ED structurally:** the KKT relation a_x=1-p_x/m=s(Ap)_x/m and eta=sum p_x a_x turns ED into an exponential lower bound on the mean neighbour mass; the product branch shows the required exponential scale is real (c_L2=.141644 at .60), while the 33-code branch shows nonproduct branches can reduce it (.104430 at .60). No proof of this structural statement was found.

**Relation to the killed template.** This memo does not use, revive, or repair F_s(G(x))<=x-eps for concave G. The diagonal route avoids G entirely but demands the stronger exponential collision bound ED; the conditional/cap routes are valid but insufficient. SP remains an open entropy-floor problem.

*End of W4_SP. No commit. No corridor claim.*