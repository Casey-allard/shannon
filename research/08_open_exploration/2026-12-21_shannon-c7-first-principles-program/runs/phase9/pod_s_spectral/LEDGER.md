# Pod S — Phase 9 LEDGER (task-93, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, OPEN. All writes under
`runs/phase9/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| W1 | Face/Fourier/vertex setup | VERIFIED (Phase8 + w5 audit) | P_n={p≥0,Σp=1,\hat p(ξ)=0∀ξ∈B^n\{0}}, B={0,±1,±2}; rank5^n−1, face dim7^n−5^n; vertex criterion support/rank/A_S p_S=b; p_x≤θ^{-n}. |
| W2 | n=1 all vertices | VERIFIED | min H1.52763778>floor1.29727343; max ||p||².23085101<.27327588. |
| W3 | n=2 samples | NUMERICAL | w2 300 random minH2.9022 maxcollision.061334; w3/lead 1500-4000+ minH2.8465342631 support21 nonuniform, max||p||²=.06317315631; w5 250 random maxcollision.0613628168 minH2.9121. Target .07467970837; floor2.5945468654. All pass; samples only. |
| W4 | n=2 stronger relaxations | VERIFIED too weak | level-1 moment SDP .0908520328; PD autocorrelation LP .09085197228; pair majorization .0907952843; max atom .09085197228; all >target .0746797084. No global cert. |
| W5 | n=2 exhaustive vertex enumeration | OPEN | Qhull 24D/49 facets constructed with interior uniform; not finished; no vertex list/certified minH/maxnorm. |
| W6 | n=3 hyperplane equality | **PROVED/VERIFIED exact** | p_H support49 uniform H={x0+2x1+3x2=0}; ||p_H||²=1/49=7^{-2}=7^{-6/3} exactly; H=ln49=2ln7 exactly; vertex rank49; Fourier/W³ residual ~1e-17; w5 verified. Sharp equality for both bounds. |
| W7 | n=3 random/sparse vertices | NUMERICAL | random LP H≥4.43-4.48; w2 collision ascent best .01432-.01562 H4.3485-4.4138; lead 60 sparse-objective LP support125 minH4.452426 maxcollision.014151<1/49; w5 face-check pass. No point below floor3.89182 or above1/49. |
| W8 | n=3 coset mixtures | VERIFIED (w5) | collision Σλ_i²/49≤1/49, H≥ln49; w5 100 mixtures max collision.011823, minH4.805; formula residual 3e-18. |
| W9 | n=3 sparse supports<49/nonuniform49 | OPEN | random subset search w2 sizes21–100 no feasible nonnegative; random LP vertices support125; hyperplane support49 uniform only known. Any support<49 or nonuniform support49 would refute entropy floor; none found, no proof none exist. |
| W10 | n=4 structured products | NUMERICAL | target 7^{-8/3}=.00557705884 (corrected); p1^4 collision.002840 H6.1106>floor5.1891; p2c^2 .003762 H5.8401; p2e^2 .003675 H5.8079. No n4 vertex LP. |
| W11 | w2 sparse random support search | VERIFIED negative | n2 sizes15–24 no feasible nonneg (size24 residual.003, size25 residual1.2e-15 but feasible_nonneg0 random); n3 sizes21–100 none (size125 residual5e-15). Random trials only. |
| W12 | w1/w4 theory/SOS | NO PROOF/COUNTEREXAMPLE; n=1 PROVED | no valid SOS/dual collision proof; Phase8 linear max-atom/autocorrelation LP =θ^{-n}>target; missing quadratic/entropy/polynomial argument. w4: n=1 collision bound proved analytically (ρ≤u1 ⇒ ||p||²≤(1+2u1²)/7=.230851008<7^{-2/3}); exact obstruction to degree-2 PSD-multiplier SOS: C0−||p||²=p^T(−I+A^THA)p+const with PSD multiplier impossible since for v∈ker(A), dim7^n−5^n=2,24,218, quadratic=−||v||²<0; SCS infeasible n=1,2. w1 null MILP min-support probe no useful bound. |
| W13 | Entropy/Rényi subtlety | VERIFIED | n3 floor ln49=3.89182 vs (17/16)·3lnθ=3.8226; H∈(3.8226,ln49) refutes stronger collision/entropy bound but not TRMI(1/16) entropy-gap route; H<3.8226 would threaten it. None found. |
| W14 | **Collision bound ||p||²≤7^{-2n/3} all P_n** | **OPEN** | no proof; no counterexample n≤4; main missing theorem. |
| W15 | s>u1 extension | OPEN/not attempted | u1 face specific; s>u1 needs H≥(17/16)L; global optimality open. |
| W16 | w5 audit | PASS | n3 hyperplane exact/vertex, n2 candidates, independent 250 LP search, n3 mixtures, lead point face residuals, SOS/dual bounds too weak; discrepancies empty. |
| W17 | No Θ claim | VERIFIED | corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; collision bound would give TRMI(1/16) on u1 face only. |

## One-line Phase-9 outcome
Collision bound ||p||²≤7^{-2n/3} remains OPEN; no counterexample n≤4 (n3
hyperplane equality 1/49, H=2ln7); stronger n=2 SDP/autocorrelation relaxations
still give ~.09085>.07468; n=2 global cert and n=3 sparse supports open; s>u1
not attempted. Corridor unchanged.
