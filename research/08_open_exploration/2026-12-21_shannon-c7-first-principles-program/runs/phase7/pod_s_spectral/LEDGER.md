# Pod S — Phase 7 LEDGER (task-85, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, OPEN, FALSIFIED, KILLED. All writes
under `runs/phase7/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| U1 | **Alon–Füredi hit-code rate bound k/n≤1/3** | **PROVED (lead,w1,w3,w5)** | K linear dim k, generator columns g_j; P(m)=∏((m·g_j)^2−9)∈F7[m], deg2n, P(0)=(−9)^n≠0, P|F7^k\0=0; Alon–Füredi minimal degree vanishing on all but one grid point =k(q−1)=6k ⇒2n≥6k. Tight direct sums span(1,2,3) rate1/3; k=1..5 exact; w3 RREF n3/n4; w5 k=3 n=9 all342 messages; lead set-cover n=9=3k. |
| U2 | **TRMI(1/16) for all u1 uniform-code global minimizers** | **PROVED (lead,w1,w2,w3,w5)** | p uniform H=K^⊥, hit property ⇒ p∈ker R_n, W^{⊗n}p=θ^{-n}1, m=θ^{-n}; nΔ=(n−k)ln7−nlnθ; I_q=n(Λlnu1+lnθ)≤nlnθ; k/n≤1/3 ⇒ R≥[(2/3)ln7−lnθ]/lnθ=0.081726557091927>1/16. Direct sums R=.093411091947 constant; R→0 needs rate→ρ*≈.3837>1/3 impossible. |
| U3 | Exact u1 hyperplane certificate and TRMI(1/8) counterexample | **PROVED/VERIFIED (w5,w3,w4)** | H={x0+2x1+3x2=0}, |H|=49; W_u1^{⊗3}p=θ^{-3}1 exactly in Q(cosπ/7) all343 states; Λ=.25474932104, nΔ=.29403463537, I_q=3.14774861573, R=.09341109194701235<1/8, >1/16. u1 exact values; W_u1 eigenvalues 7/θ,1.69202147×2,.75302040×2,0×2. |
| U4 | Universal reductions/entropy-gap lemma | **PROVED reduction (w2,w4)** | m_n(s)≥m_n(u1)=θ^{-n} ⇒ L≤nlnθ; KKT p_x≤m; H≥H2≥L; I_q≤L; R=(H−L)/I_q≥H/L−1. Sufficient H≥(1+β)L⇒R≥β; β=1/16 target H≥(17/16)L (at u1 1.27421576n); p∈ker R_n∩Δ ⇒ p_x≤θ^{-n} ∀x ⇒ H≥L, nΔ≥0. |
| U5 | Uniform entropy gap for all global minimizers | **OPEN** | not proved for non-uniform u1 face or s>u1; target β=1/16 open outside uniform-code class. Crystals H=L,R=0 show global optimality essential. |
| U6 | Non-uniform u1 face | NUMERICAL/OPEN | random alternating-projection samples n2 60: min R=.58015,min H/n=1.75098; n3 40: min R=.70048,min H/n=1.83598; all >1/16 (samples only). Known face ratios n1 .30938,n2 .20646,n3 p1⊗p2 .24026,uniform .83941,p_H .0934111 min. Sufficient entropy floor H≥(2/3)nln7 unproved nonlinear. |
| U7 | s>u1 global minimizers / ratio→0 | OPEN | recorded window candidates all pass1/16: p* s=.6 .14528833; uniform n1 .83941; KKT n1 .291527,n2 .163601,n3 scan .153319,S62 .127298,S65 .137190,p_H s=.6 .11694495. Global cert only K1 n2 m≥.092765173; n3/n4 open. No certified-global ratio→0. |
| U8 | Outside-window crystals | VERIFIED (Pod E; w4 cites) | n=2 crystals s=.70-.95 R=.0607058-.0616311<1/16; window upper end 3/5 essential. Not in assigned window. |
| U9 | KKT data / KKT-universal constants | VERIFIED (w4, Pod E) | p_H boundary KKT for s in [u1,.6] exact rational rows: slacks .0002364→.0021224 positive, ratios .093411→.116945 increasing; 401-grid confirms. All recorded window KKT/global pass1/16; min recorded .093411 at u1 (global), .116945 at s=.6. KKT-universal cap .0934110919 (closed incl u1) / .116945 at .6. |
| U10 | KKT-only proof of uniform β>0 | **KILLED as automatic route** | code-supported KKT on independent support S with coverage Σ_{y∈S}s^{a(z,y)}≥1 for z∉S: uniform p solves W_SS p=1, Δ=0,R=0 ⇒ β>0 fails; such crystals exist outside window s=.70-.95. Averaging |S|≥(7/(1+2s))^n; at u1 θ^n impossible (α(C7^n)<θ^n); near s=.6 rate3.1818^n compatible known code rate>3.2588^n. Inside-window existence open; any KKT-only proof must exclude. |
| U11 | No finite-only Θ claim | VERIFIED | corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; uniform β>0 on window would give Θ<θ but not proved; no finite value promoted. |
| U12 | w5 audit | PASS | exact u1 algebraic cert/Λ/nΔ/Iq/R; rate theorem/polynomial; direct sum n3/k3; w1 audit pass; only discrepancy corrected lead typo .08196→.08172655709. |

## One-line Phase-7 outcome
Proved hit-code rate≤1/3 (Alon–Füredi) and TRMI(1/16) for all u1 uniform-code
global minimizers (R≥0.081726557>1/16; direct sums .093411); exact u1
hyperplane certificate. General non-uniform u1 face and s>u1 global minimizers
remain OPEN; entropy-gap lemma H≥(17/16)L (at u1 H≥(2/3)nln7) is the missing
input; KKT-only route blocked by code-supported crystals. Corridor unchanged.
