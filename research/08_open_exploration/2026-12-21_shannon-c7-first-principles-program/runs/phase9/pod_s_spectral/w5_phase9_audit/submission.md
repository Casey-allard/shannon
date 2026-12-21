# w5_phase9_audit — Phase 9 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-93** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only `runs/phase9/pod_s_spectral/w5_phase9_audit/`.

## Deliverables
`README.md`, `submission.md`; scripts `collision_audit.py`, `supplement_audit.py`;
output `verify_phase9_audit.json` + logs. PASS, discrepancies empty.

## Audit findings
- **n=3 hyperplane exact:** p_H support49, collision `1/49=7^{-2}` (target equality), H=`ln49=2ln7` (target equality), max p≤θ^{-3}, Fourier residual 9e-17, W³p−θ^{-3}1 residual 1e-17, vertex criterion rank([A_S;1])=49. Exact vertex.
- **n=2 candidates verified:** lead n2 collision .0631731563 (H2.9013456641); w2 collision candidate collision .0613341677 (H2.9200413282, support25 rank25 vertex); w2 min-entropy candidate H2.9043451069/collision .0601005205 (support22 rank22 vertex). All exactly/numerically in face and strictly below target .0746797084 (H above target2.5945468654).
- **Independent n=2 LP search:** 250 random objectives; max collision .0613628168<.0746797084; min H2.9121351706>2.5945468654; all support M ranks equal support sizes (vertices), face residual<1e-8. Sampled extreme points only, not exhaustive.
- **n=3 structured:** 100 coset mixtures max collision .0118231546≤1/49, min H4.8049539649≥ln49; formula match 3e-18; face residual<7e-16. Lead `n3_best_sparse.npy`: support125, collision .0141511377<.0204081633, H4.4524262221>3.8918202981, maxp=.0273842934≤θ^{-3}, Fourier residual6.6e-14, W3 residual1.1e-14; in face, no counterexample. w2 product candidates all pass floors/targets.
- **w2 outputs:** n3 collision ascent 13 starts best=1/49=p_H, counterexample_found=false; sparse support trials n2 sizes15–25, n3 sizes21–125 found no feasible nonnegative point (n2 size25 residual1.2e-15 but feasible_nonneg=0); random trials only, not exhaustive.
- **SOS/dual check:** Phase-8 w4 linear max-atom/autocorrelation bounds equal θ^{-n} and exceed target at n=1,2,3 (n2 .090852 vs .074680; n3 .027384 vs .020408), so they cannot imply collision bound; no valid SOS/dual collision proof present in Phase-8/9 outputs at audit time.
- **Calibration:** u1 hyperplane collision equality 1/49, H equality 2ln7, ratio .093411091947; no violation/counterexample n≤3. No finite-only C7 claim; global collision bound remains open.
