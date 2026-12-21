# Pod S — Phase 7 BLOCKER (task-85, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Target: prove weak TRMI(beta) with uniform beta>0 (target
1/16 or smaller) on [u1,3/5], or certified-global minimizers with ratio→0;
assess KKT vs global constants. Definitions as in PHASE7_RESULTS.md.

## PROVED in Phase 7

1. **Alon–Füredi hit-code rate theorem:** any linear `K≤F7^n` with every
   nonzero codeword hitting `{3,4}` has `dim K/n≤1/3` (P(m)=∏_j((m·g_j)^2−9),
   degree2n, P(0)=(−9)^n≠0, vanishes on F7^k\{0}; minimal degree k(7−1)=6k).
   Tight by direct sums of `span(1,2,3)` (rate1/3).
2. **TRMI(1/16) for all u1 uniform-code global minimizers:** with p uniform
   on H=K^⊥, nΔ=(n−k)ln7−nlnθ, I_q=n(Λlnu1+lnθ)≤nlnθ, so
   `R≥[(2/3)ln7−lnθ]/lnθ=0.081726557091927>1/16`. Direct sums attain
   R=.093411091947 constant. This class cannot refute β≤1/16 or give ratio→0
   (R→0 needs rate→ρ*≈.3837>1/3).
3. **Universal reductions:** for global minimizers m≥θ^{-n} (L≤nlnθ);
   p_x≤m; H≥H2≥L; I_q≤L; hence `R=(H−L)/I_q≥H/L−1`. Sufficient entropy-gap
   lemma `H≥(1+β)L ⇒ R≥β`; for β=1/16 at u1: H≥(17/16)nlnθ=1.27421576n
   (equivalently p_max≤m^{17/16}). At u1, p∈ker R_n∩Δ gives p_x≤θ^{-n},
   H≥L, nΔ≥0.
4. **Exact u1 certificate:** W_u1^{⊗3}p=θ^{-3}1 for p uniform on
   H={x0+2x1+3x2=0} (all 343 states exact in Q(cosπ/7)); Λ=.2547493210,
   nΔ=.2940346354, I_q=3.1477486157, R=.093411091947<1/8, >1/16. This is
   the exact global TRMI(1/8) counterexample (Pod E phase6).
5. **KKT data:** recorded window KKT/global points all pass 1/16; min
   recorded .093411 (p_H at u1, global), .116945 at s=.6 KKT non-global.
   Exact boundary-KKT p_H family for s∈[u1,.6] with slacks positive and
   ratios .093411→.116945. Outside-window crystals s=.70-.95 have
   R=.0607-.0616 (<1/16) — window upper end 3/5 essential.

## REMAINING BLOCKERS (open)

### B1. Main missing lemma: uniform entropy gap
Prove ∃ uniform β>0 (target 1/16) with `H(p)≥(1+β)L=- (1+β)log m_n(s)` for
every n, s∈[u1,3/5], and every global minimizer p. Equivalently
`nΔ_n≥β(−log m_n)`. At u1 sufficient (u1 face only): **`H(p)≥(2/3)nln7` for all
p∈ker R_n∩Δ`** (proved only for uniform linear-subspace codes via
Alon–Füredi); for s>u1 no all-n entropy lower bound. Without global
optimality the lemma fails: independent-code crystals have H=L, Δ=0, R=0.
No full uniform β proof obtained; target 1/16 open outside uniform-code class.

### B2. Non-uniform u1 face (correction: H≥(2/3)nln7 applies ONLY to the u1 face, not s>u1)
p∈ker R_n∩Δ, dim 7^n−5^n+1; all are global minimizers at u1. Random samples
n=2 min R=.58015, n=3 min R=.70048 (samples only); hyperplane p_H R=.093411
is the only low-ratio exact point. Need entropy floor (2/3)nln7 (or
R≥1/16) for all nonlinear face points; possible counterexample search n=2..4.

### B3. s>u1 global minimizers / no certified-global ratio→0
Global optimality beyond u1 only partially certified (K1 n=2 m≥.092765173;
n=3/4 open). All recorded window candidates pass 1/16; no global minimizer
at u1 face or s>u1 with ratio→0 found. Need either a proof of R≥1/16 for
all window global minimizers or a certified-global counterexample.

### B4. KKT-only constants do not suffice
Code-supported KKT points (uniform on independent support S with coverage
Σ_{y∈S}s^{a(z,y)}≥1) have Δ=0, R=0 and exist outside window (s=.70-.95
crystals). Averaging forces |S|≥(7/(1+2s))^n; at u1 θ^n impossible
(α(C7^n)<θ^n), but near s=.6 rate3.1818^n compatible with known code rates
>3.2588^n. Whether such KKT supports exist inside window is open. Any
KKT-only proof of uniform β>0 must exclude them; a KKT-universal constant
is capped at .0934110919 (closed window including u1) / .116945 at s=.6.
For β=1/16 recorded KKT data pass, but no KKT proof.

### B5. No Θ claim
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
A uniform β>0 would give Θ<θ; not proved for full window; no finite-only
claim.

## Single most important blocker to carry forward

> **Entropy-gap lemma H(p)≥(1+β)L (target β=1/16) for all window global
> minimizers — at u1 prove H(p)≥(2/3)n ln7 for all p∈ker R_n∩Δ; for s>u1
> use global optimality/stationarity beyond KKT. Alternatively find a
> certified-global window minimizer with R<1/16 or a KKT crystal in window
> refuting all KKT-only β.**
