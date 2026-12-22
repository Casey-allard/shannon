# Pod E — Phase 44 brief (goal round 43): tensor-factorization tests of known n12/15/18/21 R2 minimizers; semigroup predictions; KKT/block-factorization proof attempt

**Phase 44 · task-200 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase44/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

**Test whether known n12/n15/n18/n21 R2 minimizers are literal tensor products of n6/n9 minimizers** (flattening ranks/mutual information); test semigroup predictions `2a,a+b,2b,2a+b` with `a=.021955432225` (n6 R2-min orbit), `b=.006290758767` (n9best); **attempt KKT/block-factorization argument or find non-product violation.** Deliver PHASE44_RESULTS/blocker/ledger.

## Known values / minimizers (locate exact rows in prior runs)

- n6 R2-min orbit: R2 `a=.021955432225`, Rphi `.327422050195` (different orbit from n6 Rphi-min `.296847404346`); n9best b `.006290758767`, Rphi `.516431574789`, K rows `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`.
- Semigroup predictions (tensor additive): n12 `2a=.04391086445`; n15 `a+b=.028246190992`; n18 `2b=.012581517534`; n21 `2a+b=.050201623218` (best known n21 R2). Check saved known minima values: Phase29/30 n12 best `.04391086`, n15 best `.028246190993`, n18 `.01258152`, Phase36 n21 min `.050201623218` at n9best+2×n6R2min (equiv n12best+n9best). Search prior run dirs for rows/construction (direct sums/n9best²/n12best etc).
- Direct sum `K=K1⊕K2≤F7^{n1+n2}` ⇒ `K⊥=K1⊥×K2⊥`, uniform `p=p1⊗p2` literal tensor product. Known direct-sum minimizers may be literal products; search whether a **non-block** crystal/state attains equal R2 or lower (non-product violation).
- Flattening test for density p arranged n=n1+n2: reshape p as matrix `M` shape7^n1×7^n2; literal product iff rank(M)=1 iff SVD gap/entropy `I=H(p1)+H(p2)−H(p) =0` (MI); also check flattening singular values/numerical rank, marginals/product residual `max|M−m1⊗m2|`, symmetric splits n12 6+6, n15 6+9, n18 9+9 (also 6+12), n21 9+12 (6+15). For support indicator K⊥ same rank test (product support rectangle). Uniform K⊥ entropy=ln|K⊥|; product marginals uniform on K_i⊥ if block direct sum.
- KKT/block-factorization: for P_n face, R2 sum conditional collisions; variational/KKT maybe forces block decomposition at minimizer? Analyze or state missing proof; no overclaim.

## Tasks

1. **w1:** locate exact known n12/15/18/21 R2 minimizer rows/densities and n6/n9 minimizers; verify values; compute flattening ranks/SVD/MI/product residuals for natural splits; test literal tensor product vs direct-sum vs non-block; report semigroup matches.
2. **w2:** independent flattening/MI computation (SVD, entropy, support rectangle) for known minimizers and tensor products; reconstruct p=uniform K⊥ from rows; test all splits; seek equal-value non-product alternatives; report.
3. **w3:** theory: direct sum K⊥ factorization/product; flattening rank/MI criterion; tensor additivity of R2/Rphi/RJ/Rfull/H−L; semigroup; KKT/block-factorization argument; whether optimality forces product; no overclaim.
4. **w4:** independent tests: verify known values/product ranks, search non-product crystals/states at n12/15/18/21 matching/beating semigroup prediction; report violation if any.
5. **w5:** PTC audit: independent values/flattening ranks/MI/product residual; audit w1–w4 claims.

## Deliverables

Root: `PHASE44_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
