# c7-v-w4 — Phase-12 audit: rational interval B&B, Gibbs variational dual, Fourier-width wildcard, Pod A root

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-108`
Window 2026-12-21 16:49–16:56 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 9 candidates (`A12-01..A12-08`, `ALL12-01`) |
| [submission.md](submission.md) | full phase-12 audit report |
| `scripts/audit_w2_bnb_probe.py` | exact copy of w2 B&B + diagnostics (min open heap LB vs max seen) |
| `scripts/audit_fourier_width.py` | independent recompute of Fourier-width witness R/H2 |
| `scripts/audit_n2_kkt.py`, `audit_n2_rational_bound.py`, `audit_ce_uniform.py` etc | phase11 receipts copied |
| `outputs/` | captured stdout; `w2_bnb_probe.json`, `audit_fourier_width.out` |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited Pod A phase-12 material; no finite exact n=2 global cert, no entropy-gap proof, no certified counterexample.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; no unconditional Θ.

**MAJOR FINDING — B&B “certified global LB=1/16” INVALID:** w2/w5/root report `.0625` with gaps `.0287`; code takes **max LB seen**, not **min over open leaves**. Exact repro at60 nodes for all s=.56/.58/.60: `open_boxes=12`, **`min_open_heap_LB=0.0`**, `max_seen=.0625`. True B&B global LB remains **0**; retract 1/16 and `.0287` gaps. Overall “no finite certificate/naive box B&B too weak” stands (stronger). Per-box rational bound itself is valid: exact Fraction fractional-knapsack on `q(l+d)≥q(l)+2min(Al)ᵀd`, midpoint cover, valid pruning. Separate phase11 rational LB `m2≥.0908519569864053` valid but not from B&B.

**Gibbs local dual:** `D_f(p)=H+KL≥H`; `U_min(f)` is an **upper bound** on min H; cannot certify lower floor. n3 local best D `4.573–4.711>ln49=3.89182`; at p_H every class `D=ln343=5.83773`. No counterexample/no cert.

**Fourier-width wildcard REFUTED n3:** saved LP vector recompute: `S2=.0132909041`, **`R=.3722007922<1`**, `H2(q)=2.934231955>ln7`, `H2(p)=4.320675382>floor3.891820298`, sum `7.254907337≥ln343`; `S2<1/49`, so collision floor still holds on witness. Route dead; collision bound open. w3 stale `.4246/2.8025` notes superseded by vector `.3722/2.9342` (root notes).

**n2 global OPEN:** K1 gaps `8.26e-5/3.11e-4/4.92e-4`; B&B no cert; no counterexample. **Entropy gap OPEN:** no proof/no certified counterexample. Root mostly honest but repeats invalid B&B LB1/16; w2/w5 also; w2 open_boxes61 vs12 stale; w3 stale notes. H3/closure unchanged; no Θ bound. See `submission.md`.
