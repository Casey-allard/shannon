# w5_phase9_audit — Phase 9 independent collision-bound audit

**Worker:** `c7-s-w5` · **task-93** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase9/pod_s_spectral/w5_phase9_audit/`. Prior dirs and
other pods read-only.

## Files
- `scripts/collision_audit.py` — independent n=2 LP-vertex search, n=3 hyperplane/coset/product checks, vertex criterion/support ranks, face residuals; writes `outputs/verify_phase9_audit.json`.
- `scripts/supplement_audit.py` — verifies late Phase-9 w2 outputs and lead n3 candidate; updates the audit JSON.
- `outputs/verify_phase9_audit.json` + logs — PASS, discrepancies empty.

## Certified results
- **n=3 hyperplane p_H:** support49, collision `1/49=0.020408163265306117 = 7^{-2}` target; H=`ln49=2ln7=3.89182029811` target; max p=1/49≤θ^{-3}; Fourier residual `9.4e-17`; W^⊗3p−θ^{-3}1 residual `1.0e-17`; support-rank vertex criterion `rank([A_S;1])=49`; exact vertex.
- **n=2 candidates:** lead `n2_extreme_best.npy`: collision .0631731563, H 2.9013456641, face residual ~e-15; w2 best collision `best_collision_p`: collision .0613341677, H 2.9200413282, support25, rank25 vertex; w2 best entropy p: H 2.9043451069, collision .0601005205, support22, rank22 vertex. All in face numerically and below target .0746797084 / H above target 2.5945468654.
- **Independent n=2 search:** 250 random LP objectives (extreme points of P₂); max collision `0.0613628168` < target .0746797084; min H `2.9121351706` > target2.5945468654; all support/rank vertices true, face residual <1e-8; max atom below θ^{-2}. Sample only, not exhaustive global proof.
- **n=3 structured:** 100 random coset mixtures p(x)=w_{c(x)}/49: max collision .0118231546 ≤1/49; min H4.8049539649≥2ln7; formula collision matches to 3e-18; face residual ≤7e-16; all pass. Lead `n3_best_sparse.npy`: support125, collision .0141511377<.0204081633, H4.4524262221>3.8918202981, max p=.0273842934≤θ^{-3}, Fourier residual6.6e-14, W3 residual1.1e-14; in face, no violation. n=3 product candidates in w2 all pass H/collision targets.
- **Phase-8 w4 relaxation audit:** max-atom/autocorrelation LP values equal θ^{-n} and exceed 7^{-2n/3} at n=1,2,3 (e.g. n2 .090852 vs target .074680; n3 .027384 vs .020408), so linear relaxations do not imply collision bound; no valid SOS/dual collision proof existed in Phase-8/9 outputs at audit time.
- **w2 outputs:** structured products all pass; n3 collision ascent 13 starts best collision=1/49 (hyperplane p_H), `counterexample_found=false`; sparse support search tested n2 sizes15..25 and n3 sizes21..125 with no feasible nonnegative point (`feasible_nonneg=0`; n2 size25 best residual 1.2e-15 but nonnegative 0): random trials, not exhaustive.
- **Discrepancies:** none; no counterexample found n≤3; global collision bound remains open and no finite-only C7 claim.
