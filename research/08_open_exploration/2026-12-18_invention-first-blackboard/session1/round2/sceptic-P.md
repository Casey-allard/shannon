# Sceptic-P — checks on proximity–Fourier and separation density (Round 2)

**Scope.** I checked the Round-1 proximity–Fourier collision and the derived separation-density bound associated with Lead P: A2, C2/A7, A3, C5 and B collision 2. No novelty verdicts; this note records concrete verification, counterexample attempts, and missing derivations.

## 1. Checks that pass

1. **The exact transform has the right normalization.** I checked
   \[
   P_S(t)=\frac1{|S|}\sum_{k\in G_n}p_S(k)
   \prod_{i=1}^n\Bigl(7\mathbf 1_{k_i=0}+(t-1)\lambda_{k_i}\Bigr).
   \]
   It held to about \(10^{-15}\) for all \(127\) nonempty subsets of \(G_1\), for both displayed \(n=2\) ten-point codes, and for the \(n=3\) code in §2 at \(t=0,0.3,1,1.7\). The top-coefficient identity
   \([t^n]P_S=(1+D(S))/|S|\) and the derivative check \(P'_S(1)=n-W(S)\) also passed. For the non-code \(S=\{0,1,3\}\subset G_1\), \(P_S=(4+5t)/9\), \(D(S)=2/3\), and \([t]P=5/9=(1+2/3)/3\), as claimed.
2. **The two ten-point codes agree at the polynomial level.** Direct counting gives
   \[
   P_{C_{10}}(t)=\frac{13+32t+5t^2}{50}
   \]
   for both displayed ten-point codes. Their \(49\) squared Fourier magnitudes also agree as multisets (numerically); the indexed arrays are not identical, so the equality of \(P\) is a moment-aggregate coincidence rather than literal equality of spectra.
3. **The separation-density calculation is internally consistent.** For every coordinate \(i\) of a code \(C\) of size \(M\), \(M^2p_i(C)=\sum_{|a-b|_7\ge2}n_a^{(i)}n_b^{(i)}=2|\operatorname{Sep}(\varphi_i)|\). For the ten-point code, \(p_1=p_2=0.58\), \(W=1.16\), \(P'(1)=0.84\); for \(A_0^2\), \(p_i=2/3\), \(W=4/3\), \(P'(1)=2/3\). The bound \(P'_C(1)\ge n/3\) passes these checks.

## 2. Counterexample to the literal A-I3 real-rootedness proposal

The statement “\(P_C(t)\) has only real negative zeros for every code \(C\)” is false as written. The following \(25\)-word subset of \(G_3\) is a code (all \(300\) pairs differ by \(\ge2\) in at least one cyclic coordinate):
\[
\begin{gathered}
(3,6,3),(4,6,1),(1,0,0),(5,2,5),(4,3,0),\\
(1,3,6),(1,1,4),(3,0,6),(5,4,3),(1,0,2),\\
(6,6,0),(6,2,1),(3,2,4),(1,5,5),(2,4,3),\\
(5,0,3),(0,4,3),(3,1,2),(6,4,6),(6,6,5),\\
(4,5,6),(2,5,1),(1,3,1),(6,4,1),(5,2,3).
\end{gathered}
\]
Its ordered-pair close-coordinate counts are
\[
(114,262,224,25)\quad\text{for }r=0,1,2,3,
\]
so
\[
P_C(t)=\frac{114+262t+224t^2+25t^3}{625}.
\]
The numerator \(25t^3+224t^2+262t+114\) has discriminant \(-687\,981\,900<0\). Its roots are
\[
-7.671366\ldots,\qquad -0.644317\ldots\pm0.423408\ldots i.
\]
Thus the polynomial is not real-rooted. It also violates the degree-three Newton inequality in normalized coefficients: with \(q_k=p_k/\binom3k\), \(q_1^2<q_0q_2\). It nevertheless has all zeros in the left half-plane, so a weaker left-half-plane/Hurwitz statement is not refuted by this example.

Two caveats: this code has size \(25<33\), so it does not test the maximum-only variant of A-I3; and \(20\,000\) random greedy \(n=2\) codes produced no negative-discriminant quadratic. The literal all-code real-rootedness proposal should therefore be withdrawn or restricted; whether maximum \(n\ge3\) codes are real-rooted remains open from these tests.

## 3. Missing derivations and fragile points

1. **The spectral bridge is not invertible at the level of \(p_S\).** \(P_S\) has only \(n+1\) coefficients, while \(p_S\) has \(7^n\) entries. What is triangular/invertible in A's formulation is the vector of aggregated weights
   \[
   W_j(S)=\sum_{k:\,|\mathrm{supp}\,k|=j}p_S(k)\prod_{i:k_i\ne0}\lambda_{k_i},
   \qquad j=0,\ldots,n,
   \]
   not the full spectral measure. Lead P's prose should keep this scope explicit; otherwise “invertible transform” overstates the information retained.
2. **The \(p_i(C)\le2/3\) step needs the quadratic extremal theorem.** C5's bound \(|\operatorname{Sep}(\varphi)|\le m^2/3\) from clique number \(3\) of \(\overline{C_7}\) is a Motzkin–Straus-type statement, not a one-line consequence of “clique number is \(3\).” The note should either state and prove that quadratic inequality (with equality conditions: equal mass on the three vertices of a triangle of \(\overline{C_7}\)) or give a direct seven-variable proof. Numerically the bound is correct; no counterexample was found. Also note exact equality \(p_i=2/3\) requires \(3\mid M\) for the uniform-triple marginal.
3. **The kernel \(q_t(k)\) is signed.** Coefficients of \(P_S\) are sums of products of the signed eigenvalues \(7\mathbf1_{j=0}+(t-1)\lambda_j\), not termwise positive spectral contributions. Any claimed positivity or moment-cone inequality must account for the negative \(\lambda_j\) at frequencies \(j=3,4\).
4. **No derivation yet turns the moment bounds into a size bound.** \(P'_S(1)\ge n/3\) and the top coefficient \(1/M\) constrain the polynomial, but no argument in the Round-1 note shows that these constraints force the exponential rate below \(\Theta\). The proposed B7 relaxation and root/Hankel tests are the right next checks; they have not yet been evaluated.

## 4. Concrete next tests proposed

1. Compute \(P_C\) for a maximum \(n=3\) code of size \(33\), if an explicit code is available, and test both real-rootedness and the weaker Hurwitz property; the size-\(25\) example above is the control.
2. On the Fourier cube-silent polytope B7, solve the finite linear program optimizing each coefficient functional \([t^r]P\) (and \(P'(1)\)) subject to the mean constraint. Check whether the relaxation permits polynomials with complex zeros or negative coefficients that no \(0\)-\(1\) set attains.
3. For the \(n=2\) ten-point codes, compute the support-stratified \(W_j(S)\) vector from the Fourier data and verify the triangular recovery of \(P\); this is the correct finite test of the “invertible” claim.
4. Test whether equality in the separation contribution \((p_i=2/3)\) for every \(i\), together with \([t^n]P=1/M\), forces a product of maximal independent triples. The product code is the obvious equality model; nonproduct examples at larger \(n\) would be useful.
