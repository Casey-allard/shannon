# Phase 7 lead status notes — weak TRMI(beta) on [u1,3/5]

Pod `c7-pod-s`, task-85, tree-6be26c8968d658d3. Targets: prove TRMI(beta)
with uniform beta>0 (target 1/16 or smaller), or find certified-global
minimizers with ratio→0. Inputs read-only. Root observation: any uniform
beta>0 on [u1,3/5] gives Θ<θ; exact u1 counterexample only caps
beta≤.093411.

Definitions: W_s=I+sA(C7); m_n(s)=min_{p∈Δ} p^T W_s^{⊗n}p;
nΔ_n=H(p)+log m_n=E_p[-log K_xx]; I_q=nΛ_n log s−log m_n; TRMI(beta):
nΔ_n≥beta I_q ⇔ R:=nΔ_n/I_q≥beta. u1=1/(2cos(π/7))=.5549581320873712,
θ=7/(1+2u1)=3.3176672073940954.

## 1. Proved in Phase 7

### A. Coding-interface theorem (Alon–Füredi)
For a linear code K≤F7^n, dim k, with hit property "every nonzero codeword
has some coordinate in {3,4}" (equivalently p uniform on H=K^⊥ is in
ker R_n at u1), represent K by generator columns g_j∈F7^k. Then
P(m)=∏_{j=1}^n((m·g_j)^2−9) over F7 has degree 2n, P(0)=(−9)^n≠0, and
P(m)=0 for all m∈F7^k\{0}. By Alon–Füredi, a nonzero polynomial vanishing
on all but one point of the grid F7^k has degree ≥k(7−1)=6k. Hence
2n≥6k ⇒ **k/n≤1/3**. Tight by direct sums of the hyperplane
K0=span(1,2,3)≤F7^3 (n=3,k=1; direct sums n=3k rate1/3). Verified for
k=1..5 direct sums; exhaustive RREF n=3/4; k=3 set-cover ILP found n=9=3k.
Consequence: no hit-property code has rate in (1/3, ρ*≈.3837); the
coding route cannot make nΔ<0 or ratio→0.

### B. TRMI(1/16) PROVED for all u1 uniform-code global minimizers
For p uniform on H=K^⊥ with hit-property code K (dim k), at s=u1:
p∈ker R_n ⇒ W^{⊗n}p=θ^{-n}1, m=θ^{-n},
nΔ=(n−k)ln7−nlnθ; I_q=n(Λ ln u1+lnθ), Λ≥0, lnu1<0, so I_q≤nlnθ.
Using k/n≤1/3:
nΔ ≥ n[(2/3)ln7−lnθ]=n·0.098223... >0,
R=nΔ/I_q ≥ [(2/3)ln7−lnθ]/lnθ = **0.081726557091927 > 1/16=0.0625**.
(Correct numeric; earlier 0.08196 in a lead update was an arithmetic typo,
flagged by w1/w3/w5 and corrected everywhere.)
Direct sums attain R=0.093411091947 (constant); hyperplane n=3 ratio
.093411091947 <1/8 but >1/16. This class cannot refute TRMI(β) for
β≤1/16 and gives no ratio→0; R→0 would need rate→ρ*=1−lnθ/ln7≈.3837>1/3.

### C. General reductions for global minimizers (w2; rigorous)
For global minimizer p, m=p^TWp, L=−log m, H=H(p):
m_n(s)≥m_n(u1)=θ^{-n} ⇒ L≤nlnθ; KKT Wp≥m1, equality on support, W_xx=1,
W_xy≥0 ⇒ p_x≤m; m≥Σp_x² ⇒ H(p)≥H2=−logΣp_x²≥L;
I_q=nΛlns+L≤L (s≤1,Λ≥0), also I_q≤H. Therefore
**R=nΔ/I_q=(H−L)/I_q ≥ H/L − 1**. Sufficient: H(p)≥(1+β)L ⇒ R≥β
(target β=1/16: H≥(17/16)L; equivalently p_max≤m^{17/16}). This is the
exact missing entropy-gap lemma for general non-uniform u1 face and s>u1
global minimizers. At u1, p∈ker R_n∩Δ gives W^{⊗n}p=θ^{-n}1 and
p_x≤θ^{-n} ∀x ⇒ H≥L and nΔ≥0 (not yet β>0 for non-uniform face).

### D. Exact u1 hyperplane certificate (w5, independent)
u1 exact in Q(cosπ/7); W_u1 eigenvalues: θ=7/(1+2u1)=2.109916264? w0=7/θ,
w1=w6=1.69202147, w2=w5=0.75302040, w3=w4=0. p uniform on
H={x0+2x1+3x2=0}, |H|=49: W_u1^{⊗3}p=θ^{-3}1 exactly in Q(c) (all 343
states); K=span(1,2,3) all 6 nonzero words hit {3,4}. Λ=0.2547493210;
nΔ=0.2940346354; I_q=3.1477486157; R=0.09341109194701235<1/8; >1/16.
This is the exact global counterexample to TRMI(1/8) at u1 (Pod E phase6).

## 2. Negative/partial results: no general uniform β proof

- **Non-uniform u1 face:** w3 alternating-projection random samples
  n=2 (60 samples) min R=0.58015, min H/n=1.75098; n=3 (40 samples)
  min R=0.70048, min H/n=1.83598; all >1/16; samples only. Hyperplane is
  the only low-ratio exact point. Needed: prove H(p)≥(17/16)nlnθ for all
  p∈ker R_n∩Δ (or any uniform β>0 entropy gap).
- **s>u1 global minimizers:** recorded window candidates all pass 1/16:
  p* n3 s=.6 R=.14528833; uniform n1 u1 R=.83941; n1 min KKT .291527;
  n2 min KKT .163601; n3 min KKT .127298; p_H KKT at s=.6 .11694495.
  Outside-window n=2 crystals at s=.70-.95 have R=.0607-.0616 slightly
  below 1/16, so any lower bound must use window end 3/5. Global
  optimality certification beyond K1 n=2 m≥.092765173 incomplete
  (n3/n4 open). No certified-global ratio→0 anywhere.
- **KKT vs global constants:** all recorded window KKT points have
  R≥.093411 (u1 p_H) / ≥.116945 at s=.6; a KKT-only proof could target
  β≤1/16 without global optimality, but no such proof obtained; KKT is
  strictly stronger hypothesis (all global are KKT) so a universal KKT
  constant ≤.093411 would imply weak TRMI; known KKT-universal caps
  .093411 (including u1) or .116945 at s=.6. Global-only proof still needs
  entropy gap above; non-global KKT constants matter only as a possible
  stronger route, and all recorded KKT points pass 1/16.

## 3. Verdict

- **PROVED:** rate≤1/3 (Alon–Füredi); TRMI(1/16) for all u1 uniform-code
  global minimizers (R≥0.081726557>1/16); general reductions R≥H/L−1 and
  entropy-gap sufficient lemma; exact u1 hyperplane certificate.
- **OPEN:** TRMI(β) for uniform β>0 on the whole window for all global
  minimizers (non-uniform u1 face and s>u1), and absence of certified-global
  ratio→0 minimal. Target 1/16 remains open outside uniform-code class.
- No finite-only Θ(C7) claim; corridor unchanged `3.2588407547461085 ≤
  Θ(C7) ≤ 3.3176672073940954`.


## Pod V corrections (recorded)
- General hit-code K: proved R>=0.081726557091927; .093411 is attained by direct sums/hyperplane; minimum over all K not proved.
- p_H global-tie at s≈.5552/.5560 is a numeric artifact; p_H is exact global only at s=u1, KKT non-global for s>u1.
- H>=(2/3)n ln7 entropy floor applies ONLY to u1 face p in ker R_n cap Delta, NOT automatic for s>u1 global minimizers (there target H>=(17/16)L, L<=n ln theta).
