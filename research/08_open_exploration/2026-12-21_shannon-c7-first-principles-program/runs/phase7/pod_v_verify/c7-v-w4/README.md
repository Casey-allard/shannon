# c7-v-w4 — Phase-7 audit: weak-TRMI(beta), uniform beta, linear hit-property codes, closure

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-87`
Window 2026-12-21 15:39–15:48 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 10 candidates (`S7-01..S7-09`, `ALL7-01`) |
| [submission.md](submission.md) | full phase-7 audit report |
| `scripts/audit_weak_trmi.py` | conditional β-integration check, Δ≤F_s checks, ratio/beta constants |
| `scripts/audit_hitting_codes.py` | direct-sum hit codes k=1..5, polynomial degree checks |
| `scripts/audit_face_counterexample.py` etc | copied phase6 exact u1 counterexample/cert receipts |
| `outputs/` | captured stdout of checks |

## FINAL ANSWER
**No complete proof exists in audited Pod S/phase7 material.**
- **Any positive uniform `β>0` on `[u1,3/5]` ⇒ `Theta(C7)<θ` is VALID CONDITIONAL**:
  all `n`, all `s` in closed window, all **global minimizers**; via `Δ≤F_s(Λ)`,
  `I_q/n≥L1−Λln(1/s)`, `Λ≥x_β(s)>0`, R30-1 integration
  `Θ≤θexp(−∫x_β/s ds)<θ`. Hypothesis UNPROVED; bounds conditional only.
- **No positive uniform β proved for all global minimizers; no counterexample to all β>0.**
  Exact upper cap from u1 hyperplane: `β≤.093411091947`. Candidate `β=1/16` is **proved
  ONLY on u1 uniform-code global minimizers**: linear hit-property codes `K≤F7^n`
  have `k/n≤1/3` (Alon–Füredi degree `2n≥6k`), so `R≥.08172655709>1/16`; direct sums attain
  rate `1/3` and constant `R=.093411091947`. **Higher-rate linear K cannot drive ratio→0**
  (rate would need `ρ*=.383701>1/3`); no ratio→0 found; nonlinear u1 face and s>u1 global
  minimizers OPEN; face samples min R `.58015(n2)`/`.70048(n3)`; all known window candidates
  pass 1/16; outside-window crystals s=.7–.95 fail 1/16 (window essential).
- Sufficient entropy gap `H≥(17/16)L` or `H≥(2/3)nln7` (⇒`β0=.081726557`) unproved; holds
  on listed window candidates (equality at u1 hyperplane), fails outside crystals.
- **No unconditional Theta(C7) bound; corridor unchanged** `3.2588407547461085<Θ≤3.3176672073940954`.
- Pod S root `PHASE7_RESULTS` absent at cutoff 15:47:32; lead notes/w1–w5 audited, w5 audit
  PASS; minor lead arithmetic typos `.08196→.081726557` and `.098223→.0980115` corrected,
  no overclaim. Pod A phase7 absent. H3 unchanged: universal C open, no upper C; phase6
  rigorous lower `C≥1.444393409` (Paley13), `C≥1.304518791` (Q cert), no H3 F2(Q)<θ.
See `submission.md`.
