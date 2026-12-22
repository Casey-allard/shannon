# Pod E — Phase 54 brief (goal round 53): verify g(C)=α(−lnC)+β(1−C)≤φ(C) for α≈−0.8025,β≈2.4934 (LP candidate); evaluate at all known Rphi crystals; optimize αβ systematically; check rigorous pointwise inequality and margins

**Phase 54 · task-230 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim unless fully proved; EOH out of scope. Write ONLY under `runs/phase54/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Definitions / task

`φ(C)=min Shannon entropy H(q)` over distributions q on ≤7 symbols with collision `C=sum q_i^2`; equivalently two-level q with m=1..7,k=1..m−1,C≥1/m, a=1/m−(k/m)Δ,b=a+Δ, Δ=sqrt(((C−1/m)m)/(k(m−k))), H=−k b ln b−(m−k)a ln a; φ(1)=0, φ(1/7)=ln7, 0≤φ≤ln7, φ(C)≥−lnC; piecewise-smooth, not globally concave/convex (prior Phase47 w3 scripts/formula). C in [1/7,1] for valid distributions (C may exceed1/7; min collision1/7).

**Candidate:** α≈−0.8025, β≈2.4934; `g(C)=α(−ln C)+β(1−C)`. Need:
1. **Rigorous pointwise inequality g(C)≤φ(C)** for ALL C∈[1/7,1] (not just grid); check candidate feasibility and compute margins min_C (φ−g), location; find any violation. Rigorous means analytic/interval-certified proof or clearly stated high-precision numerical evidence if proof incomplete; no false overclaim. Note near C=1: g≈(α+β)(1−C); φ(C) behavior; near1/7; breakpoints/kinks at C=1/m; convexity of φ−g.
2. **Evaluate at all known Rphi crystals/minimizers** (latest Phase53 synthesis: n21 record `.998936099358` = D141opt×n9C1 product; old n21 1.011856; n18 `.859365582298`; n15 `.721743971163`; n12 `.569253308209`; n9 C1 `.429682791149`; n6 `.296847404346`; n3 line `.152490662954`; n9best `.516431574789`; D171/D149 negative-R2 witnesses Rphi .631184/.658238; other known crystals from prior runs). For each crystal obtain EC array (or full trie states) and target; compute actual Rphi=Σ Eφ−target; G=Σ E[g(C_i)]−target=α(R2+target)+β Σ(1−EC_i)−target; margin Rphi−G≥0; report min/max margins, per-crystal values. Check whether G>0/lowest G can yield proof route; no overclaim.
3. **Optimize αβ systematically:** formulate LP/minimax on constraints g(C_j)≤φ(C_j) over dense C grid (plus near1,1/7,breakpoints) for objectives e.g. maximize worst margin, maximize aggregate/min lower bound G across known crystals, maximize α+β near1 slope (≤φ'(1)?), or minimize negative; report feasible region/optima, candidate αβ status, margins. Check candidate near optimum or not.
4. Richer basis/counterexample if candidate violates; fix/certify; no overclaim.

## Tasks

1. **w1:** implement high-accuracy φ(C), g, margins over dense grid/breakpoints; check candidate feasibility; evaluate all known Rphi crystals EC arrays/margins/G; report tables/margins/timing.
2. **w2:** independent φ/g evaluator, exhaustive known crystals evaluation incl latest records; LP optimize αβ systematically (scipy linprog/analytic envelope); report candidate vs optimum/margins.
3. **w3:** theory rigorous pointwise inequality proof/obstruction; LP dual/concave-envelope interpretation; derive entropy lower bound/Rphi bound; conditions for positivity; no overclaim.
4. **w4:** independent rigorous interval/grid verification, optimize αβ, evaluate crystals, seek violation or best margins; report.
5. **w5:** PTC audit independent φ/g/candidate margins/crystal evaluations/LP optimum; PASS/FAIL.

## Deliverables

Root `PHASE54_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
