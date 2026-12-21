# Pod 3 — Round 2 aggregate report (ORD-8 reallocation)

**Pod:** pod3_globald · **tree:** c5f2cc0dd3e255de · **tasks:** r2-po1, r2-po2, r2-t4, reallocate, task-19  
**Generated (UTC):** 2026-12-21T00:33:51.907828+00:00  
**Official agents:** 23 = p3-w01..p3-w23 (split 8 PO-1 / 8 PO-2 / 7 T-4)

> Passing Species-1 gate v6 is provisional, never a proof; all-d proof is mandatory for survivor status.

## Refutation audit — gate v7 co-homomorphism certificates (PO-1/PO-2 redirected)

- Directory: `runs/round2/refutation_audit/contrib/<agent>/` — complete 8/8; incomplete: []
- Candidates: 0 (gate-passed: []; gate-failed: [])
- Status tally: {'computer-assisted (exact arithmetic)': 3, 'refuted': 3, 'proved (written proof)': 1, 'numerical': 1}

| agent | status | complete | candidate(s) |
|---|---|---|---|
| p3-w04 | computer-assisted (exact arithmetic) | Y | — |
| p3-w05 | computer-assisted (exact arithmetic) | Y | — |
| p3-w07 | refuted | Y | — |
| p3-w09 | refuted | Y | — |
| p3-w10 | proved (written proof) | Y | — |
| p3-w11 | computer-assisted (exact arithmetic) | Y | — |
| p3-w13 | numerical | Y | — |
| p3-w16 | refuted | Y | — |

## T-4 — fresh all-d global-in-d obstruction on all 7^d coordinates

- Directory: `runs/round2/t4_globald/contrib/<agent>/` — complete 15/15; incomplete: []
- Candidates: 3 (gate-passed: ['T4-ENTROPY-FOURIER', 'T4-BOHR-LINF-1118', 'T4-SHEARER-TC-1118']; gate-failed: [])
- Status tally: {'computer-assisted (exact arithmetic)': 3, 'numerical': 6, 'proved (written proof)': 2, 'computer-assisted (exact arithmetic) for coordinate/uniqueness/adjacency/autocorrelation and candidate record reruns; numerical (float64 FFT) for Fourier biases and canonical statistics': 1, 'killed': 2, 'computer-assisted (exact arithmetic) for integer/rational/cyclotomic certificates; finite-level numerical comparisons only; not a Theta(C7) bound': 1}

| agent | status | complete | candidate(s) |
|---|---|---|---|
| p3-w01 | computer-assisted (exact arithmetic) | Y | — |
| p3-w02 | numerical | Y | — |
| p3-w03 | numerical | Y | — |
| p3-w12 | numerical | Y | — |
| p3-w18 | numerical | Y | T4-ENTROPY-FOURIER |
| p3-w20 | computer-assisted (exact arithmetic) | Y | — |
| p3-w23 | computer-assisted (exact arithmetic) | Y | T4-BOHR-LINF-1118 |
| p3-w06 | numerical | Y | T4-SHEARER-TC-1118 |
| p3-w08 | proved (written proof) | Y | — |
| p3-w14 | computer-assisted (exact arithmetic) for coordinate/uniqueness/adjacency/autocorrelation and candidate record reruns; numerical (float64 FFT) for Fourier biases and canonical statistics | Y | — |
| p3-w15 | killed | Y | — |
| p3-w17 | proved (written proof) | Y | — |
| p3-w19 | computer-assisted (exact arithmetic) for integer/rational/cyclotomic certificates; finite-level numerical comparisons only; not a Theta(C7) bound | Y | — |
| p3-w21 | numerical | Y | — |
| p3-w22 | killed | Y | — |

## Exact paths

- PO-1: `runs/round2/po1_closedwalk_fcc/contrib/<agent>/`
- PO-2: `runs/round2/po2_msquad/contrib/<agent>/`
- T-4: `runs/round2/t4_globald/contrib/<agent>/`; `runs/round2/t4_globald/ROUND2_REPORT.{json,md}`
- Pod-3 aggregate: `runs/round2/pod3_globald/ROUND2_REPORT.{json,md}`
- Round-1 artifacts are frozen and unchanged.
