# SLICE-RANK / POLYNOMIAL-METHOD PROBE (2026-12-17)

Recommendation executed: look for a modern non-LP tensor/polynomial method on the cap-set analogy for the difference-free set A⊂F7^n avoiding D_n={−1,0,1}^n\{0}.

## 1. Direct Croot–Lev–Pach ternary tensor candidate

Cap-set template: T_n(x,y,z)=1[linear relation]=1 and diagonal on A^3 forces |A|≤slice rank(T_n). We searched linear relations αx+βy+γz=0 (mod 7, coordinatewise).

- At n=1, exactly 12 of 342 nonzero coefficient triples are diagonal on all seven maximum independent 3-sets of C7: permutations/orbits of (1,2,4) and (3,5,6) (quadratic-residue coefficients; 1+2+4=7=0).
- At n=2, **no** nonzero linear relation is diagonal on all 980 maximum 10-codes: after the first maximum code all 342 coefficients have a non-diagonal solution. (The n=1 relation also immediately has a non-diagonal triple in n=2; example for (1,2,4): (0,0),(4,2),(5,6).)

So the clean CLP/linear-relation tensor does not extend from n=1 to n=2. This is a fresh exact no-go for that concrete template.

## 2. Polynomial-method dimension bound

Let P∈F7[x1..xn] vanish on all non-edge differences (outside D_n) with P(0)≠0 and degree≤d. Then {P(x−a):a∈A} restricts to the |A| independent delta functions on A, hence |A|≤dim(degree≤d polynomials)=C(n+d,n).

Exact modular linear algebra on the evaluation matrix of the 40 (n=2) /316 (n=3) complement points:
- n=2: no polynomial of degree≤6; first nullspace at d=7 (nullity 2), giving bound C(9,2)=36 (α2=10, θ²=11.0069).
- n=3: first nonzero nullspace also at d=7 (nullity 3), giving bound C(10,3)=120 (α3=33, θ³=36.5173).
- n=1: min degree4 would give C(5,1)=5 (α1=3).

The naive polynomial-degree method is weaker than the theta bound at n=2 and n=3 by a large factor.

## 3. Finite-field convolution rank baseline

The matrix M_xy=1[x−y∈D] has rank7 over F7 (full; in characteristic7 the circulant carries no nontrivial 7th roots), so its Kronecker-power rank bound is 7^n. Its real eigenvalues are 1+2cos(2πk/7), i.e. ω(C7) eigen values; no small modular-rank win.

## Bottom line

The easiest cap-set-style slice-rank path does not transfer to the C7 box: no linear tensor survives n=2 and the polynomial degree bound is loose. If slice rank is to work here it needs a genuinely nonlinear tensor/multiset trick, e.g. a weighted ternary relation family rather than a single linear form. We have not found it in this probe.
