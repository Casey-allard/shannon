# Errata adopted from the adversarial audit (2026-12-17)

1. `seats/entropy.md` §3: the theta corner giving Marton's lambda is TH(C7-bar), not TH(C7). The uncomplemented theta body gives |V|/theta=7/theta=2.109916..., while TH(C7-bar) gives theta=3.317667....
2. `seats/theta-stability.md` §2 and its script: the correct n=2 lower margin in the R0 bracket is delta - lambda2^2*eps, minimum 0.04070633952064889; the printed 0.02405323548 used lambda2*eps. The conclusion is unchanged.
3. `seats/wildcards.md` §1: lambda_k<theta is equivalent to a tail statement: exists eps>0, n0 such that for all n>=n0 t_k(C7^n)<(theta-eps)^n, not to a bound for every n>=1.

`seats/adversary.md` is the authoritative audit record. See `WHITEBOARD.md` for the corrected statements.