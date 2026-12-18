# First variable-split closure of the theta body on C₇²

| Field | Value |
| :--- | :--- |
| Status | active (level-2 result obtained; all-n rate question remains open) |
| Started | 2026-12-18 |
| Question | Does the first split closure of the theta body on C₇² reduce the theta upper bound, and can any finite split depth give a rate below theta? |
| Builds on | `../2026-12-18_founding_lab/WHITEBOARD.md` (theta split-closure candidate W-1); `../2026-12-18_founding_lab/seats/wildcards.md`; prior single-vertex split probe; standard theta body / Lovász theta |
| Assumption it breaks | This is the first all-n candidate from the founding whiteboard that is not a constant-degree SDP: it intersects the theta body with variable split convex hulls. It targets finite-level strictness, not a new spectral point. |

## Result in one screen

Let `VSC(G)=∩_v conv(TH(G)∩{x_v=0} ∪ TH(G)∩{x_v=1})` be the variable-split closure of the theta body (the intersection of the one-variable splits). At `G=C7²` the exact symmetry-reduced SDP gives

    10 = alpha(C7²)  <=  t1(C7²)  <=  VSC(C7²) = 10.936722...  <  theta(C7)^2 = 11.006915699...

where `t1` is the full first split closure. Thus **the first split closure is strictly below theta²** at n=2 (gap 0.0701936, 0.638% of theta²). This answers the first live test of candidate W-1 positively at n=2.

**No all-n conclusion.** A single level is not a rate. VSC is not submultiplicative: VSC(C5)=2 < sqrt5, but VSC(C5²)=5 > 2². So the tempting `sqrt(10.936722)=3.3070715<theta(C7)` is NOT a bound on Theta(C7); the finite-level improvement neither proves Theta<theta nor refutes Theta=theta. The asymptotic question `lim_n VSC(C7^n)^{1/n}<theta?` is open.

## Definitions and exact SDP reduction

For a graph G on N vertices define the theta body

    TH(G)={x in R^N : exists symmetric F with diag(F)=x, F_ij=0 for ij in E,
            and  [[1,x^T],[x,F]] >> 0}.

For our vertex-transitive graphs the theta-body optimum equals the Lovász theta. Its maximum at C7² is 11.006915699... and at C7 is 3.317667207...

A split at a vertex v (integer disjunction x_v<=0 or x_v>=1) gives

    C_v = conv( TH(G)∩{x_v=0}  ∪  TH(G)∩{x_v=1} ),   VSC(G)=∩_v C_v.

Every independent-set incidence vector lies in VSC (it picks the correct branch at every v), so alpha(G) <= max VSC <= theta(G). The full first split closure over all integer (pi,pi0) has additional disjunctions; since the variable disjunctions are included, `t1(G) <= max VSC(G)`.

**Symmetry reduction (proved).** C7² is vertex-transitive. If x in VSC, average x over its automorphism group; the average is uniform, lies in VSC (convex and invariant), and has the same sum. For a uniform x=c1, translation symmetry identifies C_v for every v; so membership in every C_v is equivalent to membership in C_{v0} for one vertex. Therefore

    max VSC = N * max { c : c1 in C_{v0} }.

**Perspective SDP (exact, not a relaxation).** Membership `c1 in C_{v0}` is represented by two PSD matrices `U,W in S_+^{N+1}` and `0<=lam<=1`:

    U_00=lam, W_00=1-lam,
    diag(U[1:,1:]) = U[0,1:],  diag(W[1:,1:]) = W[0,1:],
    U[1:,1:] and W[1:,1:] vanish on the edges of G,
    U[0,1]=0,   W[0,1]=1-lam,
    U[0,1:]+W[0,1:] = c 1,
    maximize N*c.

Here U=lam R(a), W=(1-lam)R(b) for a in TH∩{x_{v0}=0}, b in TH∩{x_{v0}=1}; conversely any feasible U,W normalize to valid theta-body lifts (boundary lam in {0,1} is forced by PSD). The code uses this exact perspective formulation. [PROVED (elementary); independently reviewed in `verify.md`.]

## Numerical values

All values below are float64 SDP values. CLARABEL default and SCS default agree to their tolerances; the verifier repeated both independently. `theta_body` is the un-split theta-body SDP value (closed form in parentheses). `VSC` is the variable-split closure value.

| G | theta body | closed-form theta | VSC CLARABEL | VSC SCS | alpha |
| :--- | ---: | ---: | ---: | ---: | ---: |
| C5 | 2.236067977 | 2.236067977 | 2.000000084 | 2.000000903 | 2 |
| C7 | 3.317667204 | 3.317667207 | 3.000000012 | 3.000003024 | 3 |
| C5² | 5.000000002 | 5 | 5.000000005 | 5.000060448 | 5 |
| C7² | 11.006915672 | 11.006915699 | **10.936722073** | 10.936467658 | 10 |

The verified differences at C7²:

    theta² − VSC = 0.0701936   (0.6377% of theta²)
    VSC − alpha² = 0.936722
    sqrt(VSC) = 3.3070715   (finite level only; NOT a Theta bound)

At CLARABEL tolerance 1e-10 the C7² value is 10.936722069909104, with c=0.223198409590, lam=0.776801590410. The raw dual objective is 10.936722069949333 (gap 4.0e-11). The reconstruction has branch points a=U[0,1:]/lam, b=W[0,1:]/(1-lam) with `a_0≈0`, `b_0≈1`, `c1=lam a+(1-lam)b`, min eigenvalues of the lifts about −3e−11, and edge residuals ≤2.6e−12. Full detail is in `verify.md` §6.

For contrast, a single vertex split without intersection does not lower the maximum: the two branches have values theta(G−v) ≈ theta² and 1+theta(G−N[v])=10.747682..., so their convex hull still reaches theta². The reduction 10.9367 comes from intersecting all 49 variable splits (collapsed by symmetry), not from one cut. This corrects the earlier single-vertex split probe.

## What it means

* Candidate W-1 passed its first nontrivial test: the first split closure of TH(C7²) is not theta-tight at n=2. The strict gap is seven times larger than the numerical solver error and survives CLARABEL, SCS and a tighter-tolerance run.
* It is a finite-level relaxation result. `VSC` is neither a spectral point nor known to be submultiplicative. The direct counter-calibration is C5: VSC(C5)=2<sqrt5 while VSC(C5²)=5>2². Therefore no Fekete/theta-product argument is available, and sqrt(10.9367) must never be written as an upper bound on Theta(C7).
* The full first split closure is at least as strong as VSC, so `t1(C7²)≤10.936722`; the true t1 could be lower (≥alpha=10).
* Next question: does `lim_{n} VSC(C7^n)^{1/n} < theta(C7)`? The n=2 value alone gives no rate. This is the first data point for the W-1 hierarchy, and the next computation would be the n=3 variable-split closure or a structural/product theorem for VSC.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Symmetry reduction and perspective SDP exactly represent the uniform slice of the variable-split closure | proved (written proof, independently reviewed) | README derivation; `checks/split_closure_sdp.py` | `verify.md` §1–2 | vertex-transitive graphs; C5,C7,C5²,C7² checked |
| `VSC(C7²)=10.936722...` (CLARABEL; SCS reproduces 10.93647; tighter run 10.9367220699) | numerical | `checks/split_closure_results.json`; `verify.md` §3,§6 | independent implementation, both solvers | 10=alpha≤VSC<theta²=11.006916 |
| `10≤t1(C7²)≤VSC(C7²)<theta²`; first split closure strictly reduces the theta bound at n=2 | numerical (strict inequality robust by 0.07) | inclusion proof plus VSC value | verifier confirmed direction | t1=full split closure; alpha lower |
| All-n conclusion is absent: VSC(C5)=2<sqrt5 but VSC(C5²)=5>2², so VSC is not submultiplicative; sqrt(10.9367) is not a Theta bound | proved by the C5 calibration + numerical values | README result; `verify.md` §5 | verifier | C5 is the anti-overclaim control |
| A single variable split alone does not reduce the C7² maximum (branch theta(G−v)≈theta², other branch 10.747682) | numerical diagnostic | inline calculation; `verify.md` §4 | verifier notes the distinction | no all-n implication |
| Full first split closure rate λ1<theta (W-1) | open conjecture | no value of t1(C7³) or all-n bound | not applicable | W-1 from founding whiteboard |

Status vocabulary follows `CONTRIBUTING.md`. The campaign is a numerical SDP result plus an exact reduction proof; no exact rational interval certificate was produced. No corridor movement is claimed.

## Reproduce

```
cd research/08_open_exploration/2026-12-18_split-closure/checks
PYTHONPATH=/tmp/c7libs PYTHONDONTWRITEBYTECODE=1 python3 -B split_closure_sdp.py
```

The script builds the cycle strong powers from scratch, solves the diagonal-lift theta-body SDP and the perspective variable-split SDP with CLARABEL and SCS, and writes `split_closure_results.json`. `verify.md` is the independent reimplementation (all four cases, plus a nonsymmetrized all-49-splits spot check).

## Closing summary

The first variable-split closure of the theta body at C7² is 10.936722 < theta²=11.006916 but > alpha=10. So the W-1 candidate is no longer untested: first-level split cuts already bite at n=2. However a finite n=2 gap is not an all-n rate; VSC fails submultiplicativity already at C5, so nothing follows about Theta(C7). Next: n=3 VSC computation or a submultiplicativity/product theorem; do not treat sqrt of the n=2 value as a capacity bound.
