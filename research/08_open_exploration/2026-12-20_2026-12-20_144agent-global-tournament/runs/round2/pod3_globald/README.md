# Pod 3 — Round 2 lead aggregate (ORD-8)

**Lead:** `pod3-globald` · **tree:** `c5f2cc0dd3e255de` · **tasks:** r2-po1, r2-po2, r2-t4, reallocate, task-19
**Official agents:** 23 = p3-w01..p3-w23.

## ORD-8 execution (root update at ~19:22 EST)

1. **PO-1 / PO-2 redirected (16 agents).** Root announced gate v7 refutes both
   provisional Species-2 tables by co-homomorphism monotonicity; PO-1/PO-2
   obligations are moot. Eight agents (`p3-w04,w05,w07,w09,w10,w11,w13,w16`)
   independently verified the refutation under `runs/round2/refutation_audit/contrib/<agent>/`.
2. **T-4 (15 agents):** core `p3-w01,w02,w03,w12,w18,w20,w23` plus support
   `p3-w06,w08,w14,w15,p3-w17,w19,w21,w22`, all under
   `runs/round2/t4_globald/contrib/<agent>/`. Corrected d=6 **M=1118** used throughout.

## Outcome

- Refutation audit: 8/8 contributors complete; all four co-homomorphisms
  (`P3<=Kbar2`, `C4<=Kbar2`, `P6<=Kbar3`, `P6<=C7`) verified by exhaustive map
  search; `P2-W04-CLOSEDWALK-FCC` fails 4/4 and `P2-W22-MS-QUAD-47` fails
  `P6<=Kbar3` (+0.295082); gate v7 selftest 17/17; no rescue; Species-1 unchanged.
- T-4: 15/15 contributors complete. **No all-d Θ(C₇) upper bound proved; 0
  proof-verified survivors.** Three Species-1 gate-v7-passing finite-level
  candidates (all labelled numerical/gate-only):
  - `T4-BOHR-LINF-1118` — d4 0.684613, d5 0.674063, d6 0.643811, d7 0.692482
  - `T4-ENTROPY-FOURIER` — d4 0.082230, d5 0.071691, d6 0.082880, d7 0.079578
  - `T4-SHEARER-TC-1118` — d4 0.082128, d5 0.071536, d6 0.082189, d7 0.077506
- Proven all-d results (written proofs): p3-w08 clique–Fourier balance
  impossibility `mu_d=(3/7)^d-1/M`; p3-w17 `Q_d(rho)` nonempty iff `rho<=7/2`;
  p3-w06 Shearer/Bregman TC identity with product-code `TC=0`; p3-w15
  `S3=7^{2d}M` and F7-linear subgroup `eff=1` (rate 3.214096).
- Corrected d=6 M=1118 canonical: `max|xhat|/M = 0.643811`, b1 mass 37.21%,
  heavy b=1 count 64 rank 6/6, L4np 3.172360, spec entropy deficit 0.248339.

## Reproduce

```bash
cd runs/round2/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error build_round2_report.py
```

Reports: `runs/round2/pod3_globald/ROUND2_REPORT.{json,md}` and
`runs/round2/t4_globald/ROUND2_REPORT.{json,md}`.
