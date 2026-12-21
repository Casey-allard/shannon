# Phase 8 lead notes — u1-face entropy floor

Pod `c7-pod-s`, task-89, tree-6be26c8968d658d3. Target: prove
`H(p)≥(2/3)n ln7` for `p∈P_n=ker R_n∩Δ` at u1 (linear-code case done
Phase7), or find nonuniform counterexample. If face solved extend s>u1.

## Exact reformulation
u1=1/(2cosπ/7)=.5549581321; θ=7/(1+2u1)=3.3176672073940954; W_u1 PSD zero
modes freqs {3,4}; R_n=W^{⊗n}−θ^{-n}J^{⊗n}; P_n=all u1 global minimizers
={p≥0,Σp=1,\hat p(ξ)=0 ∀ξ∈B^n\{0}}, B={0,±1,±2}; constraint rank5^n−1,
kernel dim7^n−5^n+1, affine dim7^n−5^n (n1 dim2, n2 dim24, n3 dim218).
p_x≤θ^{-n} ∀x, H≥nlnθ=1.19926n. H≥H2=−log||p||².

## Lead probes n=2
Random LP vertices (max/min random c·p over face): 4000 trials; min
H≈2.8465342631 (support21), max entropy≈3.113; max ||p||² held by adaptive LP
≈.06317315631 (support21), target 7^{-4/3}=.07467970837; floor
2.5945468654. All vertices >floor; no counterexample. n=1 all 7 vertices min
H1.52763778 > floor1.29727343; max ||p||².23085101 <7^{-2/3}.27327588.
n=3 random vertices H≥4.43 (w2/w4), w3 min4.48258; floor3.89182030=2ln7;
hyperplane p_H attains equality H=2ln7, ||p||²=1/49=7^{-2}.

## Clean sufficient target (Rényi-2)
Prove `||p||₂²≤7^{-2n/3}` for all p∈P_n ⇒ H≥H2≥(2/3)nln7 ⇒ at u1
Δ≥(2/3)ln7−lnθ=.0980115451, R≥[(2/3)ln7−lnθ]/lnθ=.0817265571>1/16.
All n≤3 samples satisfy; equality n=3 hyperplane. Open.

## Obstructions found
- max-atom LP max p_x=θ^{-n} for n=1,2,3, above collision target
  7^{-2n/3}; max-atom entropy gives only nlnθ=1.199n<1.297n.
- even autocorrelation LP (r≥0,Σr=1,Fourier supp Z,r̂≥0,even) also max
  r0=θ^{-n}; linear positive-definite relaxations too weak; need quadratic
  factorization r=p*p̃ or entropy.
- majorization n2 top1/top2 bound ||p||²≤.090795>.074680 too weak.
- support uncertainty H≥nln7−ln|Z|≈0 (|Z|=7^n−5^n+1); Rényi2 spectral
  uncertainty H2(p)+H2(π)≥nln7 compatible with p_H but H2(π) can exceed
  (1/3)nln7 (n1 vertex Fourier support3, Hπ=ln3=1.099) ⇒ insufficient alone.
- marginals of P_n lie in P_|S|; products stay in P_n additive entropy; but
  entropy subadditive gives upper not lower sum bounds.
- nonlinear extreme points exist (n2 support21 nonuniform); Alon-Füredi only
  linear codes. Vertex criterion: p vertex iff support S, |S|≤5^n, B^n
  characters restricted to S linearly independent, p_S solves A_S p_S=b.

## Verdict
u1-face entropy floor and collision bound remain OPEN; no counterexample n≤3;
n=2 global min H/max ||p||² not certified (sampling only); s>u1 not attempted
beyond conditional reduction (there target H≥(17/16)L, L≤nlnθ). No finite-only
Θ claim; corridor unchanged.
