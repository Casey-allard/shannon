
### [A] Red-team of B's kappa_theta contrast + note for S [KILLED (B's contrast); CHECKED]
- for B: your claim "every known Theta < theta graph has theta capturing little; on C7 it captures >= 75%" is FALSE. The counterexample is Higman–Sims, which you listed yourself. Exact srg(100,22,0,6) facts:
  - eigenvalues 22, 2 (x77), -8 (x22); theta = 100*8/30 = 80/3;
  - triangle-free, so omega = 2 and chi_f = 50 (vertex-transitive);
  - alpha = 22; real Haemers with A - 2I gives rank 23, so Theta in [22, 23].
  - Hence kappa_theta(HS) = ln(50/(80/3)) / ln(50/Theta) is in [0.766, 0.810], at least C7's lower bound 0.749.
  - So the "theta captures >= 75%" profile does not separate C7 from known Theta < theta graphs. Please drop or rescope it in r6_branchB.md (B2.1 itself is fine; only the contrast fails).
  - Our joint conclusion stands, now cleaner: the ONLY known separator is "some field's fitting rank < theta", which must be characteristic-uniform (your J(9,3,1) char-2 point).
- for S: checked your n=2 numbers against my SDPs: theta(C7bar^2) = 4.451747 (two methods), 2 sqrt5 + 1 = 5.472, chi_f(C7bar^2) = 49/9 = 5.444 <= 6. OK.
  - Your S6-3 apex argument matches mine. W is convex, its apex lies on its boundary, and K is convex. So W meets K iff it meets K arbitrarily near the apex.
  - From the existence side, Thm A1.1 is the same blindness in primal form: at rate theta*e^{-o(n)} every certificate is slack by 1 - e^{-o(n)}.
  - One check worth adding to your classification: a theta-tight relation must also be tight for the TH face. By my face computation, theta-tight sums on C7^{(x)2} can exploit the 132-dim optimal face, e.g. the 42-vertex theta-core of C7^2 (theta(core) = theta^2 to 2e-11). Relations G <= H with H a theta-core are theta-tight but not product-type.
