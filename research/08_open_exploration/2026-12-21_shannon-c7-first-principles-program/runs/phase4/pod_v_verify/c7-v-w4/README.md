# c7-v-w4 — Phase-4 audit: Pod E TRMI/RÉNYI, Pod S absence, new spectral-point claims

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-71`
Window 2026-12-21 14:31–14:49 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 17 candidates (`E4-01..E4-10`, `S4-01`, `T4-01`, `A4-01..A4-04`, `ALL4-01`): claims, laws, exact checks, verdicts, gaps |
| [submission.md](submission.md) | full phase-4 audit report |
| `scripts/audit_renyi32.py` | independent RENYI(3/2) ratio `8nΔ/D_{3/2}` at exact points/crystals |
| `scripts/audit_endpoint_mgf.py` | independent endpoint-MGF `U`, `D_conv`, ratios (all-`n` reduction arithmetic) |
| `scripts/verify_entropy_points.py`, `verify_conditional_improved.py`, `verify_crystal_s13.py` | exact TRMI/EOH ratios, conditional bounds, S13 crystals |
| `outputs/` | captured stdout of all checks |

## FINAL ANSWER
**NO complete proof exists in audited phase-4 material.** No all-`n` proof of
TRMI(1/8)/RENYI(3/2); no certified-global counterexample inside `[u1,3/5]`; no
new global certificate; no new admissible spectral point `H(T)<theta`; no
`Q(T)=3` or certified `Q~(T)<theta`; no multiplicative upper bound below
`theta(Q_H)`. Corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
EOH not revived; weighted-C5 not revived; no finite-only Theta overclaim.

**New proved fragment:** all-`n` endpoint-MGF sufficient reduction of RENYI(3/2):
`U=q0+A s^{1/2}+B s^{n/2}`, `A=[n(1−q0)−μ]/(n−1)`, `B=[μ−(1−q0)]/(n−1)`,
`D_conv:=2lnU−lnm`; `D_conv<=8nΔ` implies RENYI(3/2) and TRMI. Remaining entropy
lower bound unproved. Independently recomputed: n1 U=.948166592735 ratio
2.4604892478; n2 s=.6 U=.935120545726 ratio1.2977019348; p* U=.919007867403
Dconv=3.391108135775 ratio1.1521204023; crystals fail `.490878/.492454/.492481`.

**Key statuses:** RENYI(3/2) survives window (min 1.1532028558 p*; S62 1.0043896190,
S65 1.0819886889) but n2 root .6586512840 < TRMI root .6594985658; n3 ~.6151 vs
.61547246 (outside-window). PSD W_{s^1.5} holds; norm bound too weak. K1 n2 exact
lower bound .092765173 gap .527%; K1 n3/KKT-MILP/H40 incomplete; no global cert.
Pod S phase4 absent. Pod T: no new H<theta; Rényi flattening fails M1, F2 analytic
rank M3, Koszul-ratio M2; E77_9 Q≥4 accepted. Pod A: no upper <theta (box secant
rank5 Phi=6>theta, finite-level only; G_p best6.3984>theta; no Haemers rank≤5).
Pod E root PHASE4_RESULTS/BLOCKER absent at audit cutoff 14:49:04. See `submission.md`.
