# Pod 3 worker assignments (23 direct workers + pod lead = 24)

All workers: read `COMMON_BRIEF.md` and the full Buckets 1–28 map before acting. Work only in your own directory under `runs/round1/pod3_globald/workers/p3-wNN/`. Do not read other pods. Do not spawn agents. Do not commit. Use `python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`.

Every worker writes `submission.json`, `script.py` (or `.py` scripts), `output.json`, and `README.md`. A numerical candidate needs a `manifest.json` with the exact Species 1 gate contract. Explicitly record input coordinates/paths, all parameters, and the smallest falsifier.

| Worker | Distinct assignment |
|---|---|
| p3-w01 | Locate and verify canonical record-code files for d=4 M=108, d=5 M=367, d=6 M=1109, d=7 M=3670 and M=3686; build a reusable read-only loader and emit verified stats. |
| p3-w02 | Recompute global Fourier/Bohr statistics for the canonical record codes and compare with the map's exp111 values (max |xhat|, B0/B1/B2/B3 mass, full rank). |
| p3-w03 | Formalize the local-conditioning baseline: show exactly where (3/7)^d comes from and produce a script that quantifies the decay at d=4..7. |
| p3-w04 | Define a global-in-d, higher-is-better certified margin M_d on P_d; make the definition non-tautological, coordinate-global, and checkable at d=4..7. |
| p3-w05 | Attack via additive energy / U^3 and clique coupling: compute across d=4..7 and test whether it beats (3/7)^d globally. |
| p3-w06 | Entropy-method / Shearer-global inequality candidate: derive and test a margin from all 7^d coordinates; kill if it is an O(1)-vertex or fixed-order local statement. |
| p3-w07 | Global Lp / reverse-hypercontractivity candidate on Z_7^d; derive a checkable margin and test scaling d=4..7. |
| p3-w08 | 2^d-subcube / clique-fiber coupling: compute a global margin from all subcubes or cliques and test it against local decay. |
| p3-w09 | Optimal-face Booleanity route: define a non-degree-2 global test on P_d beyond the closed Bucket 25/27 walls and test the strongest candidate you can certify at d=4..7. |
| p3-w10 | Fourier flat-spectrum obstruction candidate: derive a global bound that would rule out flat B>=1 spectra; test whether it is valid on C5 and the record codes. |
| p3-w11 | Try to refute any naive Bohr-concentration-upward claim using the d=4 M=95 flat record; produce exact diagnostics as a counterexample ledger. |
| p3-w12 | Build a flat-spectrum independent-set attack: search or construct d=4..7 codes with unusually flat Fourier spectrum to break proposed universal claims. |
| p3-w13 | d=5 specialist: reconstruct the d=5 record, compute global margin candidates, and test scale versus d=4. |
| p3-w14 | d=6 specialist: same for d=6, including local-search diagnostics and exact code verification. |
| p3-w15 | d=7 specialist: same for d=7, distinguishing M=3670 and M=3686 and verifying conflict counts. |
| p3-w16 | Three-point/correlation route beyond degree-2: derive a non-SDP global inequality (or an exact obstruction) and test at d=4..7. |
| p3-w17 | Independent adversarial checker: implement a separate evaluator of at least two candidate margins without importing their code; verify gate outputs and flag tautologies. |
| p3-w18 | Prior-art / Bucket 1–28 duplicate auditor for Pod 3's mechanisms; map every candidate to its closest closed bucket and test whether the new assumption is genuinely broken. |
| p3-w19 | Exact arithmetic/rigor: for the strongest candidate margin found or proposed, derive exact rational or interval bounds and residuals; no single-solver claims. |
| p3-w20 | Gate submission engineer: package the strongest qualifying Species 1 candidate with manifest.json, evaluate.py, output.json and gate_result.json; if no candidate qualifies, package the exact kill. |
| p3-w21 | Scaling/regression analyst: build tables of d=4..7 margins, baseline (3/7)^d, and ratios; identify whether any apparent gain is just a rescaling/size artifact. |
| p3-w22 | Extremal code structural diagnostics: profiles, fiber bounds, automorphism/rank data for record codes; test whether global-in-d constraints are visible in data. |
| p3-w23 | Red-team the Pod 3 gate contract: attempt to pass the Species 1 gate with a tautological or constant margin; document every loophole for Pod 6. |

The pod lead remains the 24th agent and aggregates worker outputs into `POD_REPORT.json` / `POD_REPORT.md`; the lead does not spawn more workers after this roster is announced.
