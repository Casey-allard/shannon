# An exact obstruction for nine simultaneous twists

Work in the polynomial basis of the finite field 𝔽₇[z]/(z³−2). Identify two field coordinates with 𝔽₇⁶. Multiplication by z gives the same map (a,b,c) ↦ (2c,a,b) on each triple. Call this linear map T. Let H be the Cayley graph on 𝔽₇⁶ whose nonzero edge differences are in the union of the nine sets Tʲ{0,1,−1}⁶. This graph tests whether two points become confusable under any common twist.

**Claim.** Suppose S has s elements, and the nine labeled sets (i,TⁱS) give an independent set in the strong product of the complement of C₉ with C₇ to the sixth strong power. Then s ≤ 172.

**A Fourier certificate for H.** The accompanying integer verifier constructs a function f supported in that union, with f(0)=398 and sum f=62,426. Its 18 integer coefficients are listed in the script. The function is invariant under independent sign changes, swaps of the two coordinates occupying each aligned position, and T. Since T³=2I, f is constant on each punctured line over 𝔽₇. Each such line of weight w contributes 6w to a Fourier coefficient when it is orthogonal to the frequency, and −w otherwise. The script enumerates all 972 lines in the support, verifies symmetry of the zero extension on all 117,649 points, and checks the resulting Fourier coefficients on all 1,000 signed-pair frequency classes. The minimum is exactly zero. [Integer certificate and verifier](verify_nine_twist_cap.py)

Write K for the matrix K(u,v)=f(u−v). Its constant eigenvector has eigenvalue 62,426 and all nonconstant eigenvalues are nonnegative. Thus K−(62,426/7⁶)J is positive semidefinite, where J is the matrix of ones. For every primal Lovász-theta matrix X for H, its trace is 1 and its entries vanish on edges. This gives ⟨K,X⟩=398 and consequently

$$\vartheta(H)\le \frac{7^6\,398}{62426}=\frac{9751}{13}.$$

**Applying the certificate.** The labeled set (i,Tⁱx), i in ℤ/9, x in S, is also independent in the strong product of the complement of C₉ with H. Indeed, if a pair conflicts under a common twist Tʲ, shift both labels by j. The cyclic shift preserves the label conflict and produces a forbidden pair in the originally assumed independent set. Equality of physical points is also forbidden across conflicting labels. Hence 9s ≤ ϑ(complement C₉)ϑ(H). Vertex transitivity gives ϑ(C₉)ϑ(complement C₉)=9. By the odd-cycle formula, ϑ(C₉)=9c/(1+c)>135/31, where c=cos(π/9)>15/16. The last inequality follows because 8c³−6c−1=0 and this cubic increases on (1/2,1) and is negative at 15/16. In particular,

$$s < \frac{9751}{13}\frac{31}{135}<173.$$

The four labels 0,2,4,6 also form a clique in the complement of C₉. Their union gives an independent set of 4s points in H and yields the simpler upper bound s ≤ 187.

The proposed lower construction needs s ≥ 277 at this width. The certificate applies to the stated polynomial basis, any simultaneous signed-coordinate conjugate, and any generator giving the same nine twists. The coordinate reversal on both triples conjugates T⁻¹ to (a,b,c) ↦ (4c,a,b), so it also covers the polynomial-basis convention z³=4. A general change of field basis can alter which unit-coordinate cubes are confusable and requires its own bound.

A separate integer transform checked all 117,649 spectral values modulo 998244353, with exact signed recovery from the kernel mass bound. [Independent replay](../synth/check_nine_twist_spectrum.py) · [Restriction valid in every field basis](CYCLE3_SCALAR_TWISTS.md)
