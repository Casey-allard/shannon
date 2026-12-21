# Pod S — Phase 8 BLOCKER (task-89, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Target: u1-face entropy floor `H(p)≥(2/3)n ln7` for all
p∈P_n=ker R_n∩Δ (linear-code case proved Phase 7); or nonuniform
counterexample; if face solved, extend to s>u1 global minimizers.

## Exact setup

u1=1/(2cos(π/7))=.5549581320873712; θ=7/(1+2u1)=3.3176672073940954;
W_u1=I+u1A(C7) PSD, zero modes freq {3,4}; R_n=W^{⊗n}−θ^{-n}J^{⊗n};
P_n=ker R_n∩Δ = all global minimizers at u1; equivalently
{p≥0, Σp=1, \hat p(ξ)=0 ∀ξ∈B^n\{0}}, B={0,±1,±2}; rank 5^n−1, kernel dim
7^n−5^n+1, affine face dim 7^n−5^n (n=2:24, n=3:218). p_x≤θ^{-n} ∀x,
H≥nlnθ=1.19926n. Linear code p uniform H=K^⊥ with K hit {3,4}: k/n≤1/3
(Alon–Füredi) ⇒ H≥(2/3)nln7 equality direct sums; n=3 hyperplane
H=2ln7, ||p||²=1/49, R=.093411091947.

## PROVED / VERIFIED in Phase 8

1. Exact Fourier face reformulation/ranks/equivalence with ker R_n∩Δ (w5
   certified; w1-w4 use).
2. Vertex characterization: p vertex iff support S, |S|≤5^n, characters of
   B^n restricted to S linearly independent (rank |S|), p_S>0 unique solution
   A_S p_S=b. Entropy min attained at a vertex.
3. n=1 face fully enumerated (7 vertices): min H=1.52763778>floor1.29727343;
   max ||p||²=.23085101<7^{-2/3}=.27327588.
4. n=3 hyperplane p_H attains H=2ln7 and ||p||²=1/49=7^{-2}; structured
   coset mixtures/products pass; n=3 random vertices H≥4.43.
5. Rényi-2 sufficient bound: ||p||₂²≤7^{-2n/3} ⇒ H≥H2≥(2/3)nln7 ⇒ at u1
   Δ≥.0980115451, R≥.0817265571>1/16. Holds in all n≤3 samples; equality n=3.
6. Max-atom LP and even positive-definite autocorrelation LP both max at
   θ^{-n} for n=1,2,3, strictly above collision target 7^{-2n/3}; max-atom
   entropy bound only nlnθ=1.199n. Linear relaxations insufficient.

## REMAINING BLOCKERS (OPEN)

### B1. Main missing lemma: entropy floor / collision bound
Prove (or refute) for all n and all p∈P_n:
`H(p)≥(2/3)n ln7`; clean sufficient target `||p||₂²≤7^{-2n/3}`
(equivalently q_x=θ^n||p||²≤(θ/7^{2/3})^n≈.9067^n). Not proved; no
counterexample found. Equality at n=3 hyperplane. Nonlinear extreme points
exist (n=2 support21 nonuniform), so Alon–Füredi linear-code proof does not
exhaust P_n.

### B2. n=2 global optimization not certified
Sampling (w1: 300 random vertices min H=2.9134; w3/w4/lead 1500-4000+ vertices
min H=2.84653426, support21, max ||p||²=.06317316; lead adaptive max same)
gives no violation; floor 2.59454687, collision target .07467971. No exhaustive
vertex enumeration or global max ||p||²/min H certificate. Majorization bound
from top1/top2 constraints gives ||p||²≤.090795 (too weak); max-atom and
autocorrelation LP give .090852 (too weak). Need higher-order quadratic
factorization or exhaustive/LP/SDP bound.

### B3. Nonlinear/weighted polynomial method
No generalization of Alon–Füredi to weighted p∈P_n or arbitrary extreme
points. Possible routes: use support/vertex structure, quadratic factorization
r=p*p̃, non-linear uncertainty, compression, or entropy inequalities beyond
atoms/marginals (marginals in P_|S| and products in P_n, but entropy
subadditive). Support uncertainty useless (|Z|=7^n−5^n+1); Rényi-2 spectral
uncertainty insufficient alone (H2(π) can exceed (1/3)nln7 on n=1 vertices).

### B4. s>u1 global minimizers (only if face solved)
Not attempted beyond reduction. There p not in ker R_n∩Δ; Phase-7 sufficient
target is entropy gap `H≥(17/16)L`, L=−log m≤nlnθ (not `H≥(2/3)nln7`, which is
specific to u1 face). Global optimality beyond KKT unresolved; KKT-only blocked
by code-supported crystals outside/possible inside window. No certified-global
window minimizer below 1/16 and no ratio→0 point found.

### B5. No Θ claim
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
Floor ⇒ TRMI(1/16) on u1 face only; no finite-only bound promoted.

## Single most important blocker to carry forward

> **Prove or refute `||p||₂²≤7^{-2n/3}` (equivalently entropy floor
> H(p)≥(2/3)n ln7) for all p∈ker R_n∩Δ; linear positive-definite/max-atom
> relaxations are too weak and nonlinear extreme points exist, so a genuinely
> quadratic/entropy or polynomial argument is needed. Evidence n≤3 strongly
> supports it; n=3 hyperplane attains equality.**
