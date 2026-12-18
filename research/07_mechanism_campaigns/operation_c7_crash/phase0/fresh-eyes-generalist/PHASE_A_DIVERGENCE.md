# Phase A — fresh-eyes divergence (written BEFORE reading any ledger or seat report)

Set-up read: CHARTER.md, SEED_BUBBLE.md, and the problem statement only.
Problem: Theta(C7) = lim_n alpha(C7^{boxtimes n})^{1/n}; 3.2588400 < Theta <= theta(C7)=3.3176672.
Known from the charter: alpha(C7)=3, D_int(7,2)=10. I have not opened the ledgers yet.

## Naive questions nobody asks (first-principles list)

1. What do the optimal codes actually look like? (Classify ALL maximum codes at n=2 up to automorphism;
   their automorphism group, Fourier spectrum, local stats.) Is there one shape, or many phases?
2. Is alpha(C7^n) ever equal to floor(theta^n)? What is the integrality gap theta^n / alpha_n, per n?
3. Is theta^n ever an integer? (theta is algebraic of degree 3; if theta^n is never rational, exact theta
   attainment is impossible at every finite n. Then the only question is a quantitative loss rate.)
4. What is the best LINEAR code (subgroup S <= Z_7^n with (S-S) cap {0,+-1}^n = {0})? A random-subspace
   (first-moment) count gives only rate <= log_7(7/3) -> 2.33 < alpha=3. So linear codes cannot even
   reach alpha(C7)=3! What is the true best linear/kernel rate, and what is the obstruction?
5. Do optimal codes break symmetry? What is the 'magnetic moment' M(S)=max_{xi != 0} |sum_{x in S} w^{<xi,x>}|/|S|?
6. Does the 'excess' alpha_n / 3^n begin at n=2 (10>9)? How does excess grow; is n log(7/2)-log alpha_n linear?
7. Is the optimum attained by a 'sliding-window / convolutional' (non-block) construction, or only by blocks?
8. What is Theta(complement C7)? (different object: clique number of OR powers; not equal to Theta(C7)).
9. Can an isoperimetric / packing inequality see the loss from the 3.5^n volume bound? ('defect' question)
10. Is there a finite-state certificate (a 'potential' / DP dual) that bounds alpha_n with growth < theta?
11. What would a theta-tight code have to be? Is there a rigidity theorem with an explicit slack (=gap) budget?
12. Does the hard-core partition function Z_n(lambda) have a finite-lambda phase transition whose critical value
    or 'magnetic moment' is a new invariant?

## 10 wild-idea cards (one line + why it could break the wall + first test)

### FE-1 [Idea] theta-rigidity / equality algebra
One line: classify what an exactly theta-tight code in C7^{boxtimes n} would have to be, then prove the equality
case cannot persist asymptotically (quantitative stability).
Why: the theta proof is an inequality chain (orthonormal rep + handle); equality conditions are rigid. Nobody
seems to have asked what 'alpha = theta^n' forces. A stability theorem would give exponential (not polynomial) loss.
First test: solve equality conditions at n=1,2; check irrationality of theta^n; compute the slack budget of any
near-optimal candidate (need dual solution); see whether a near-theta code would force algebraic relations.

### FE-2 [Idea] Fourier order parameter ('magnetic moment') + structure-vs-randomness dichotomy
One line: define M(S) = max_{xi != 0} |sum_{x in S} exp(2 pi i <xi,x>/7)| / |S|; test whether a large code must
be 'ordered' (M bounded away from 0); if yes, an inverse theorem pins S to a Bohr set, then bound that.
Why: spectral/Delsarte bounds only use positivity (2-point data); the |S|-vs-bias dichotomy is non-LP and is
exactly the seed's 'signal not noise'. Also ties to spontaneous symmetry breaking ('magnetic moment').
First test: enumerate all 10-codes at n=2 (49 vertices, feasible) and their Fourier spectra; compute M for known
large codes if accessible; see whether a maximally 'random' code could ever reach near-capacity.

### FE-3 [Idea] Toroidal kings / unit-cube packing and the volume-defect isoperimetric inequality
One line: alpha(C7^{boxtimes n}) = max non-attacking kings on the n-dim 7-torus = max unit L-infinity cube
packing in (R/3.5Z)^n; Theta = exponential rate; study the defect n log 3.5 - log alpha_n and try an Oler /
Blichfeldt / Minkowski-second-theorem type inequality on the torus.
Why: the volume bound 3.5^n is beaten only by global periodicity; geometry of numbers supplies non-Fourier bounds.
First test: compute defects n=1..3 (n=1: log(3.5/3), n=2: log(3.5/sqrt 10)); test any candidate isoperimetric
defect bound; calibrate C5: volume bound 2.5, theta=sqrt5=2.236 (must not over-kill C5).

### FE-4 [Idea] 'Inside-out': complement capacity / OR-power clique and the product pairing
One line: Theta(complement C7) = lim alpha(complement-C7^{boxtimes n})^{1/n} = lim omega(C7^{OR n})^{1/n}
(families where every pair is adjacent in some coordinate) is a second hard quantity; test the product
Theta(C7)*Theta(complement C7) vs 7, look for a joint (cross-) certificate.
Why: complement is the dictionary 'inside-out'; theta(complement)=7/theta exactly for vertex-transitive graphs,
and the two extremal problems have different combinatorics (difference-avoidance vs pairwise intersection).
First test: alpha(complement C7)=2; compute alpha(complement C7^{boxtimes 2}) exactly; compare with 7/3.
Sanity: C5 is self-complementary, Theta(C5)=sqrt5=Theta(complement C5).

### FE-5 [Idea] Hard-core pressure / fugacity phase transition ('magnetic moment' as order parameter)
One line: Z_n(lambda)=sum_{S independent in C7^{boxtimes n}} lambda^{|S|}; p(lambda)=lim (1/n) log Z_n(lambda) is
an upper-bound family (alpha_n <= Z_n(lambda)); ask whether p has a finite-lambda first-order transition,
with an exactly computable critical value.
Why: statistical mechanics often has solvable critical points; seed says phase/magnetic moment. Also Lee-Yang zeros
of independence polynomials are a classical (Heilmann-Lieb, claw-free) story; C7 is claw-free.
First test: compute Z_n(lambda) exactly at n=1,2; small-lambda cluster expansion; compare p(lambda) with theta.

### FE-6 [Idea] Compression / shifting normal form for codes
One line: test whether every optimal code can be compressed (Kruskal-Katona / Bollobas-Leader / algebraic
shifting) to a canonical down-set, then classify/count the canonical family.
Why: extremal set theory has very strong compression/shadow tools; a canonical form collapses the search space.
First test: enumerate max codes at n=2 and test candidate shift operations for preserving independence; if a shift
fails on n=2, record exactly why (that failure is the hidden obstruction).

### FE-7 [Idea] Recursive profile DP / potential certificate
One line: split a code by its last coordinate; cross-slices must be cross-independent; look for a finite-state
potential (dual Bellman function) on slice 'profiles' whose adversarial growth gives a bound < theta.
Why: all SDP hierarchies are 2-point correlation bounds; an adversarial DP / potential is a different certificate
class, native to the product structure of the box.
First test: write the exact slice recurrence; solve small potential LPs / brute force at n<=3; calibrate alpha_2=10.

### FE-8 [Idea] A new point in the asymptotic spectrum of graphs
One line: construct a new multiplicative monotone graph parameter (representation theory / invariant theory /
spin partition function) which is <= theta on C7; it must be exact on C5 and G27.
Why: Strassen-Zuiddam: Theta = min over the asymptotic spectrum; new parameters are 'theory building', and the
known points (theta, Haemers, alpha_f, Schrijver) are the only obstacle.
First test: list known points and their C7 values; test multiplicativity of a candidate (e.g. a partition-function
parameter from a small graph H) on C7 boxtimes C7; calibrate on C5, C5^4, G27.

### FE-9 [Idea] Polynomial method / slice rank aimed at the box
One line: attack alpha(C7^n) with a polynomial/slice-rank (CCD) argument for S-S avoiding {0,+-1}^n; seek a
decomposition whose asymptotic rank beats theta.
Why: polynomial method surprised cap-set theory; the box is a product set and might admit a simple tensor.
First test: build the cap-set-style tensor on Z_7^n for n=2,3 and compute/estimate slice rank; calibrate C5.

### FE-10 [Idea] Stationary-process / graph-entropy variational principle + Markov ansatz
One line: find the exact variational characterization of Theta as a sup of entropy rate over shift-invariant
measures/processes with a 'no-conflict' condition (careful: uniform is a false positive); optimize over
Markov/Gibbs measures to get a new lower bound or a duality certificate.
Why: a new optimization domain (processes), with phase-transition language attached; could beat block codes.
First test: pin the exact statement and check it on C5 (sqrt5) and on n=1,2 of C7; then optimize a 1-step
Markov chain numerically; is sup > 3.25884?

## One thing I would do with 100 hours and no fear
Classify ALL maximum codes at n=2 and n=3 up to symmetry (including automorphism groups and Fourier spectra),
then run a three-pronged 'structure theory of near-optimal codes': (a) theta equality algebra and slack budget;
(b) Fourier-bias inverse theorem; (c) shifting/compression. Try to turn the classification into a *forbidden local
pattern* theorem and then into an exponential upper bound. In parallel, search for a finite potential certificate.
