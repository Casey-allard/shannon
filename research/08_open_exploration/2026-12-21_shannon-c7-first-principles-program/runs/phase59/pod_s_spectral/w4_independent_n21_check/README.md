# Phase 59 / W4 — independent n21 n9phi²+H3 shear cross-check

**Worker:** `c7-pod-s/c7-s-w4` (task-237, tree-6be26c8968d658d3)
**Write scope:** `runs/phase59/pod_s_spectral/w4_independent_n21_check/` only.

## 0. Bottom line

- Implemented independent n21 shear evaluator from n18 n9bestRphi²+H3:
  D21=1681+2c(sA)c(sB), s∈F7⁶; D9 syndrome counts c range39–64;
  validated s=0 D5043, Rphi **`1.011856245252067`**, R2 `.604154186391844`,
  RJ `.48651035736401615`, Rfull `−.013037673952461581`,
  Ea=6.566823679618614,target=3.866956903557718,Cfull=.02119649948424904.
- **Sampled 2,138 independent shear candidates** (~124s,8-way multiprocessing):
  - all block-diagonal families sA=0/sB=0/sA=sB:1029;
  - low-c strata top15 c codes all225 pairs;
  - random1,000 (800 uniform F7⁶ +200 sparse1–4 coords);
  - local single-coordinate sweeps around s0 and w1 bestR2 (72).
- **Overlap cross-check with Phase53 w1:** **1,071 common s**, max absolute
  difference **Rphi=0.0, R2=0.0** against w1 rows; s0 and best R2
  ([0,0,0,1,4,5],D5945,R2 .5397811456913502) match exactly.
- **No n21 shear beat s0 `1.011856245252067`, n18 best `.859365582278`, or
  known n21 best `.998936099358`; no Rphi≤0/R2≤0.**
  - best Rphi = s0 above;
  - best R2 sampled = s=[0,0,0,1,4,5],D5945,R2 `.5397811456913502`,
    Rphi1.0980035482351953,RJ.4022549251185543,Rfull−.1756282838946026;
  - min D sampled = s=[3,6,0,3,6,0],D4723,Rphi1.188393036421,R2.746643468636
    (low D does not lower Rphi).
- All D/syndrome counts reproduce w1; no new lower candidate/counterexample.
  No finite-only Θ(C7) claim.

## 1. Method / construction

K9 n9bestRphi rows3×9; n18=K9⊕K9 blockdiag; n21 rows6 `[K18_i|φ_i]` plus
line `(0_18|1,2,3)`; effective s∈F7³×F7³ from φ·v, v=(1,1,6).
D21 parts: t=0 D9(K9=0)×D9(K9=0) (1681) + t=+1 pre(-sA)×pre(-sB),
d3=v + t=-1 pre(sA)×pre(sB), d3=-v; weights u1^wt.
Stats via Phase52 fast_stats vectorized D-trie validated on known s0; own
independent construction of D parts and candidate sampling.

Coverage counts: candidates2138 = block-diag1029 + low-c-pairs225 + random1000
+ local sweeps72 + s0/duplicates; evals2138; wall123.9s.
D range sampled4723–? JSON; D9 c range39–64.

## 2. Comparison with w1 / minima

| candidate | D | R2 | Rphi | RJ | Rfull |
|---|---:|---:|---:|---:|---:|
| s0 (best Rphi, D5043) | 5043 | .604154186392 | **1.011856245252** | .486510357364 | −.013037673952 |
| best R2 sampled [0,0,0,1,4,5] | 5945 | **.539781145691** | 1.098003548235 | .402254925119 | −.175628283895 |
| min D [3,6,0,3,6,0] | 4723 | .746643468636 | 1.188393036421 | .585722452587 | −.165757772660 |
| known n18 best n9phi² | 1681 | .522902975303 | .859365582278 | — | — |
| known n21 D141×n9phi | 5781 | .603040723333 | .998936099358 | — | — |

w1 overlap1071: maxdiff0.0 both metrics; w1 broad3354 included our block
families and best R2; independent sampling adds random/low-c coverage.
No new lower Rphi; no Rphi≤0; no counterexample. Other n18 bases not scanned
(D141×K6min n21 baseline known1.01859137550 higher).

## 3. Files / timings

- [scripts/01_n21_crosscheck.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase59/pod_s_spectral/w4_independent_n21_check/scripts/01_n21_crosscheck.py>)
- [outputs/01_n21_crosscheck.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase59/pod_s_spectral/w4_independent_n21_check/outputs/01_n21_crosscheck.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase59/pod_s_spectral/w4_independent_n21_check/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase59/pod_s_spectral/w4_independent_n21_check/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
