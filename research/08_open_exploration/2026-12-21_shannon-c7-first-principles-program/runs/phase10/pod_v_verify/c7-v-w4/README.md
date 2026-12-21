# c7-v-w4 — Phase-10 audit: Pod A entropy-gap/collision attack, CE bound, n1/n2 exact results, Pod S structural/SDP claims

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-99`
Window 2026-12-21 16:20–16:29 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 12 candidates (`A10-01..A10-08`, `S10-01..S10-03`, `ALL10-01`) |
| [submission.md](submission.md) | full phase-10 audit report |
| `scripts/audit_entropy_ce.py` | independent Gibbs-coupling/CE bound check at u1 hyperplane |
| `scripts/audit_n1_collision.py`, `audit_face_dims.py`, `audit_weak_trmi.py` etc | phase9/7 receipts copied |
| `outputs/` | captured stdout |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited Pod A/Pod S phase-10 material; no certified counterexample to entropy-gap/weak TRMI.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no unconditional Θ bound.

**Pod A new results:**
- **CE nonlinear lower bound (VALID exact):** q marginals=p; `H(p)−L_n = H(Y|X)−nΛln(1/s) ≥ Σp h(p/m)−nΛln(1/s)`. At u1 hyperplane n3: CE `=+.1174558617>0` (my receipt: q marginal err1.04e-17, identity residual2.2e-16); actual gap `.2940346`. **Uniform positivity unproved.**
- **n=1 exact global minimizer + entropy gap (VALID):** support{0,1,2,3,5}, `m1=(1+s−s²)/(5−s−s²)`; c `.32838–.33053`, gap17>0; w5 Fraction interval cert `H−17/16L≥.11134`, `H2−17/16L≥.070474`; n1 only.
- **n=2 KKT candidates nonproduct (VALID upper bound):** s=.56 `.091162998<.09123726`; s=.6 `.093257070<.09420645`; c `.1815–.2240`; global optimality open (DNN gap~3e-4); local higher-energy traps excluded.
- **u1 face (VALID finite):** F7² 0 allowed lines; F7³ 8 allowed lines/0 planes; hyperplane equality `H=ln49,norm²=1/49`; Delsarte LP θ^{-n} insufficient; nonlinear p2 support21 norm².063173/H2.846534 passes; FW/SLSQP/sparse no violation.
- **Multistart n1–5 (VALID finite negative):** no violation; min c `.0980115451` at u1 hyperplane; max qx ratio `.9332`. w5 verification PASS; n1 interval cert positive.
- Root/docs honest/open; minor w1 `affine_dim=25` mislabel (should24), “unique support”=min-entropy branch wording, lead higher-H branches excluded; no overclaim.

**Relevant Pod S:** 8 allowed lines/0 planes/56 cosets equality; p_H single-swap isolation 14,406 none feasible; max-atom too weak; degree-2 S+N copositive minimal c=θ^{-2}=.090852>.target .0746797 (earlier unbounded objective-direction bug corrected); no proof/no counterexample. H3 unchanged: universal C open, rigorous lower C≥1.444393409 (Paley13) etc.
