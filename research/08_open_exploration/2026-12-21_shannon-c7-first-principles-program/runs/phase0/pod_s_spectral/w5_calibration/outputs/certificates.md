# w5_calibration — exact certificate summary
All exact identities below are verified by `scripts/exact_calibration.py` using only
`fractions.Fraction` arithmetic in the stated number fields. Numerical SDP/MILP values
are labelled separately.

## C5
- theta(C5) = sqrt(5) ≈ 2.236067977499789696409173668731
- Primal X* = (1/5)I + ((sqrt5-1)/10)A'(distance 2); trace=1, zero on edges, <J,X*>=sqrt5; exact PSD verified (LDL pivots, circulant eigenvalues: sqrt5/5, 0, (5-sqrt5)/10).
- Dual Z* = sqrt5 I + ((5-sqrt5)/2)A - J = (5/2)(sqrt5-1)P where P_ij=(2/5)cos(2pi(i-j)/5); P^2=P exact, lambda=(5/2)(sqrt5-1)>0. Exact PSD verified.
- Orthonormal representation: u_i=(a,b cos(2pi i/5), b sin(2pi i/5)) with a^2=1/sqrt5, b^2=1-1/sqrt5; non-adjacent inner products = 0 exactly; handle sum = sqrt5; Gram eigenvalues (sqrt5, (5-sqrt5)/2, (5-sqrt5)/2).
- alpha(C5)=2 (exhaustive), alpha(C5^2)=5 (witness + theta^2), alpha(C5^3)=10 (exact integer slice DP over all 1411 independent sets of C5^2 + independent HiGHS MILP cross-check + witness), alpha(C5^4)=25 (keyed-flat 25-code + theta^4).

## G27
- G27 = SRG(27,10,1,5) = complement of Schlafli, verified exactly by A^2=5I-4A+5J; spectrum {10^1, 1^20, (-5)^6}.
- Haemers fitting matrix M=I-A is integer, nonzero diagonal, zero on non-edges, with exact rational rank 7 and explicit exact factorization M=U V^T over Q (U integer 27x7, V rational 27x7). Hence alpha(G27^n) <= 7^n and Theta(G27) <= 7.
- theta(G27)=9 exactly: primal X=(1/54)(I+J-A) rational PSD with <J,X>=9; dual Z=9I+(9/5)A-J has eigenvalues 0 (mult 7) and 54/5 (mult 20), PSD.
- alpha(G27)=6 (exact branch-and-bound, 303 nodes). Calibration gate: 6 <= F(G27) <= 7; >7 is dominated by fractional Haemers, <6 violates soundness.

## C7
- theta(C7)=7cos(pi/7)/(1+cos(pi/7)) lies in Q(c), c=cos(pi/7); exact minimal polynomial t^3+7t^2-49t+49=0, root in (3,4); rational brackets: ['620643335132865879189647060923764237260854688594397/187072209578355573530071658587684226515959365500928', '310321667566432939594823530461882118630427344297199/93536104789177786765035829293842113257979682750464'].
- Decimal theta: 3.3176672073940953927332082980723813714619
- Primal X = (1/7)I + b2 A^(2) + b3 A^(3) in Q(c), exact trace=1, zero on edges, <J,X>=theta, PSD verified (eigenvalues theta/7, 0, 0, positive).
- Dual Z = theta I + y A - J in Q(c), y=7/(2(1+c)), PSD verified (eigenvalues 0 at k=0,3 and positive at k=1,2); trace(XZ)=0 exact.
- alpha(C7)=3 (all 35 four-subsets contain an edge); alpha(C7^2)=10 (exact branch-and-bound, 3725 nodes, 0-conflict witness); alpha(C7^3)=33 (prior Lean certificate).

## W32.3 window
- theta(C7bar)=7/theta(C7)=1+1/c; decimal 2.10991626417474238284438974201282096
- 7/theta(C7) < sqrt5 verified with rational brackets; 7/Theta_lo = 14000000000000000/6517681509492217 ≈ 2.1480030866207085 < sqrt5.
- G1-tight sign triple: Delta(7/3)>0, Delta(5/2)=0, Delta(3)=0, Delta(7/2)<0; if x<3.265544 then g(12/5)>7/3.265544=875000/408193 ≈ 2.143593839.

## Numeric cross-check (not used for exact assertions)
- C5: CLARABEL={'status': 'optimal', 'value': 2.2360679793419855, 'seconds': 0.007}, SCS={'status': 'optimal', 'value': 2.236067977499964, 'seconds': 0.013}
- C7: CLARABEL={'status': 'optimal', 'value': 3.3176672104297276, 'seconds': 0.285}, SCS={'status': 'optimal', 'value': 3.317667207394081, 'seconds': 0.016}
- G27: CLARABEL={'status': 'optimal', 'value': 9.000000092365854, 'seconds': 0.12}, SCS={'status': 'optimal', 'value': 9.000000000000654, 'seconds': 0.059}
