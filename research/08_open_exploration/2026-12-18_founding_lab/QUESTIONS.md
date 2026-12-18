# Founding-laboratory directional questions

**Session:** 2026-12-17 (whiteboard session on Theta(C_7)).
**Corridor at entry:** 3.258840066218353 <= 3.2588407547461085 < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954.
**Rule:** these are questions, not claims. Each lines up a mechanism with a smallest falsifier. A question survives only until an exact known example kills its proposed direction.

## A. Meta-questions about where a proof could live

1. **Nonconvex gap.** Is there an explicit all-n inequality for independent sets that is true, strictly stronger than the theta/Delsarte SDP, and still multiplicative under strong powers? (Smallest falsifier: fails on C_5^2, where vartheta is attained.)
2. **Asymptotic-spectrum incompleteness.** Can one construct a new spectral point (monotone, additive under disjoint union, multiplicative under strong product) whose value at C_7 is below vartheta(C_7) and whose value at G_27 is at most 7? (Falsifier: known list already determines its value >= vartheta, or C_5 over-killed.)
3. **Quantifier swap.** Which statements currently proved only for every fixed n become false when the order of limits is changed? Can one define an n-dependent invariant whose rate is the supremum of a non-concave sequence rather than a limit of convex relaxations? (Falsifier: a finite-n upper bound above the known lower cannot be powered.)
4. **Equality rigidity.** If Theta = vartheta, what local marginal law must a near-optimal sequence converge to? Can an exact arithmetic/integrality obstruction rule out every consistent limit law? (First test: write the level-2 marginal law of a sequence of exact C_7^n codes; test its existence at k=2,3.)
5. **Non-attainment.** vartheta(C_7)^n is cubic irrational. What honest inequality uses this irrationality rather than only comparing finite decimal bounds? (Falsifier: holds for C_5^n, whose theta powers are non-integral too except even n.)

## B. Operators, matrices, and algebra

6. **Matrix-valued Delsarte.** Does a positive-definite kernel F: Z_7^n -> M_d(C) with F(x)=0 on the forbidden box, endowed with a matrix-valued Fourier transform, beat scalar Delsarte? (First test: prove whether trace reduction makes it identical to the scalar LP; if so record the exact reduction as a no-go.)
7. **Noncommutative Fourier.** Can a projective representation / twisted group algebra of Z_7^n produce a multiplicative bound that the abelian character scheme cannot see? (Falsifier: C_5^2 must remain exactly 5; a bound below 3.2588 on C_7 is impossible.)
8. **Operator-valued slack.** In the theta SDP, replace scalar positive semidefiniteness by (i) block PSD, (ii) complete positivity, or (iii) a matrix-positive cone. Is the resulting bound still multiplicative, and does it fall below vartheta(C_7)? (First test: evaluate the smallest block and check exact C_5 and G_27.)
9. **Non-linear spectral radius.** Is there a tensor-power quantity of the form rho(T_n)^{1/n}, with T_n an operator built from the box kernel, whose limit is Theta(C_7) and whose rho is an eigenvalue of a nonlinear (max-plus, tropical, or polynomial) map? (Falsifier: any scalar functional supported only on the known spectrum returns vartheta.)
10. **Tensor rank / border rank of the box tensor.** Does a rank invariant of the box tensor exist that is submultiplicative and has value below 3.3177 on C_7 but is not one of all-field fractional Haemers / partition rank? (First test: set up a concrete tensor power and check whether its asymptotic rank has a known lower bound for C_5.)

## C. Information, entropy, and probability

11. **Difference entropy.** For X,Y iid uniform on an independent set A subset Z_7^n, D=X-Y avoids {0,+-1}^n. Can an entropy inequality (Ruzsa distance, sumset entropy, or an equivalent) bound |A| below vartheta^n? (Falsifier: Shearer's inequality recovers only supermultiplicativity or a theta-tight bound; test on a C_7^2 10-code and on C_5^2.)
12. **Nonlinear SDPI.** Is there a genuinely nonlinear data-processing / entropy-power inequality satisfied by a C_7 kernel W_s whose value is strictly less than vartheta, with equality on C_5? (First test: evaluate on the exact d=2 optimizer and on C_5^2; the cube-smear fixed-beta family was already proved to collapse to 3.5.)
13. **Graph entropy spectral point.** Does Korner graph entropy (or one of its relative/Renyi variants) define a spectral point with value < vartheta on C_7? (First test: calculate explicitly on C_5,C_7,C_7-bar and the 10-code; then check multiplicativity.)
14. **Local-limit entropy.** Can one write a variational principle H(X) <= sup over local laws of a quadratic entropy functional, whose optimum is attained at a law that would exist if Theta=vartheta, and then prove the optimum is unattainable by integrality? (First test: characterize the optimal law for C_5 and try to solve it for C_7 at block size 2.)
15. **Feedback / list capacity.** Do feedback or list-of-L decoding variants of the zero-error channel have a rigorously computable upper bound for C_7 that is strictly below vartheta? (Falsifier: feedback capacity equals Theta or vartheta for C_5.)
16. **No-signalling / quantum game.** Is there a game whose classical value is log Theta(C_7) and whose commuting-operator value is provably < log vartheta(C_7)? (First test: finite NPA-(1+AB) already separates C_7^2 from vartheta^2; check whether any all-n multiplicative normalization exists.)

## D. Geometry and analytic dynamics

17. **Lovasz geometry with integrality.** Does the exact theta optimal representation of C_7 have a near-equality stability theorem: any independent set with |A| > (vartheta-eps)^n forces an actual orthonormal representation in dimension < something? If so, can rank arithmetic contradict it? (First test: compute the theta optimal Gram matrix and its nullspace; test on C_5.)
18. **Higher-order Fourier / Gowers.** Does any Gowers-box uniformity norm or higher-order Fourier identity for independent sets imply a bound better than two-point Delsarte? (Falsifier: the 3-point flat pseudo-moment passes all identities, Stage 35; any new identity must not be a consequence of pair or triple counts.)
19. **Limit graphon.** Let p_n be the normalized indicator of an optimal independent set in C_7^n, viewed as a function on a high-dimensional torus. Does the weak limit satisfy a nonlinear integral equation whose largest eigenvalue can be bounded strictly below vartheta? (First test: find the actual weak limit for C_5^2 and see whether it predicts the exact value.)
20. **Hard-core phase.** Does the independence polynomial / hard-core model of C_7^n have a zero-free region or a pressure identity at small complex activity that forces an exponential upper bound below vartheta? (Falsifier: known Heilmann-Lieb/Lee-Yang bounds only give the trivial degree bound; evaluate at n=1,2.)
21. **Compression and isoperimetry.** Can a compression/shifting or Loomis-Whitney inequality on (Z_7)^n, with the box as a non-product metric ball, prove a new anticode-type bound? (First test: the simple code-anticode bound gives (7/2)^n=3.5^n; find a strictly stronger all-n inequality that passes C_5.)
22. **Spectral gap of the theta face.** If a sequence of exact independent sets approaches the theta bound, must a certain Markov chain built from the optimal SDP solution have spectral gap zero? Can one prove the gap is bounded away from zero? (First test: diagonalize the n=1,2 theta matrices; compare C_5 and C_7.)

## E. Products, gadgets, and construction

23. **Auxiliary-graph gadget.** Does there exist a graph H whose Theta is known exactly and such that a valid upper bound on Theta(C_7 boxtimes H) is < vartheta(C_7) Theta(H)? (First test: H=C_5, G_27, and small graphs; any candidate must agree with alpha and the known lower bound at n=1.)
24. **Complement sacrifice.** W32.3 forces any multiplicative Phi with Phi(C_7)<vartheta to have Phi(C_7-bar) in (2.109916, sqrt5]. Can one construct such a Phi directly from a duality between C_7 and its complement? (First test: define Phi on both graphs and verify all known vertices C_5, G_27, K_n.)
25. **Aperiodic substitution.** Can a substitution / Bratteli / growing-state construction yield codes in C_7^n whose rate exceeds the finite-state C23 bound 3.25884 and converges toward vartheta? (First test: a single substitution step from a 10-code in C_7^2 or a 33-code in C_7^3; check conflict-free and rate.)
26. **Finite-block amplification.** Is there a nonlinear block operation (amalgamation, per-row substitution, graph homomorphism) that takes known C_7^d codes and produces a rate strictly above every known finite power? (Falsifier: direct product powers already saturate a fixed code's rate; new operation must beat C23 on an exact block.)

## F. Arithmetic and proof systems

27. **Integer rounding of Delsarte.** Can the integrality of |A| and the explicit algebraic form of the Delsarte dual produce an all-n bound strictly below vartheta^n, not merely a finite-n effect? (First test: inspect the exact dual optimal at n=1,2 for a rounding gap.)
28. **Growing-degree Positivstellensatz.** Does a degree-c n Boolean SOS certificate for the independence number improve on theta? (Falsifier: for fixed c<1, Delsarte-style fixed-degree facts; for c=1, complexity. First test: n=2, degree 4 with the exact Boolean ideal.)
29. **Arithmetic invariant.** Can p-adic valuation, Galois conjugation, or integrality of a fitting matrix give a multiplicative invariant below theta on C_7 while equal to sqrt5 on C_5? (Prior Galois obstructions forbid many finite certificates; first test: any candidate must escape the recorded finite-reduction no-go theorems.)
30. **ZFC-style finiteness.** Is the truth of Theta=vartheta connected to an extremal limit object whose finite approximants all exist but whose limit cannot be trapped by any fixed-level relaxation? What exact topological compactness statement would make that a theorem rather than a slogan?
