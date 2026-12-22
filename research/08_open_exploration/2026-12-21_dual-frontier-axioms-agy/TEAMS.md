# Team Architecture — Dual-Frontier First-Principles Program

## 5-Team Operating Structure (Strict File Ownership & Independent Audit)

| Team | Program | Core Mandate | Output Directory | Write Scope |
|---|---|---|---|---|
| **1. `Alpha-Audit`** | Alpha | Re-audit historical proof gaps & float64 caveats: Bucket 41 (`w3+w5` `s_4/s_5` exact/high-precision feasibility) and Bucket 44 (coupled $\vartheta_3^{S_3}$ vs. $F_{\text{del}}$ failure, $H_d$-isotypic block contribution, explicit lift attempt on $C_7^{2,3,4}$). | `chunk1/alpha_audit/` | Strictly own dir (read-only elsewhere) |
| **2. `Alpha-Anatomy`** | Alpha | Solve `cl=True` 3-pt Terwilliger SDP on $P_4(\vartheta)$ and $P_4(3.30)$ with `CLARABEL` + 10-iter symmetric Ruiz congruence; extract the saturating pseudo-moment $M^*$ at `P_4(3.30)`; perform forensic comparison vs. `d=4 M=108`, `d=4` flat-spectrum (if found), and `C_5^4` nonlinear keyed-flat; derive 2–3 exact candidate global-in-$d$ axioms. | `chunk1/alpha_anatomy/` | Strictly own dir (read-only elsewhere) |
| **3. `Beta-InverseCone`** | Beta | Solve exact bare-axiom multi-graph feasibility polytope on $\mathcal{P}_{\min}$ (15 graphs incl. `H_8`, `C_13`, `Pet`, `G_27` + 14 diagonals of $C_7\boxtimes\overline{C_7}$); solve inverse PSD-incomparable generator $W \in \mathbb{S}^7 \setminus \mathcal{PSD}_7$ and stress-test $\mathcal{K}(W)$ on all products & pullbacks. | `chunk1/beta_inverse_cone/` | Strictly own dir (read-only elsewhere) |
| **4. `Beta-Audit-NonMatrix`** | Beta | Re-audit numerical-only & partial closures in Buckets 30 (cyclic/non-cyclic 4-tensors), 32 (`SAGE-3`/AGE/SONC), 38 (`S_{+,k}` for $k=4,5$ and factor-width intersections), and 43 (non-self-polar dual pairs $C(\overline{G}) \subsetneq C(G)^\circ$). | `chunk1/beta_audit_nonmatrix/` | Strictly own dir (read-only elsewhere) |
| **5. `Gamma-Verifier`** | Both | Independent red-team & coordinator verifier: re-runs all `script.py` files fresh under Python 3.15 (`CUDA_VISIBLE_DEVICES=""`), checks every `CLARABEL` receipt, calibration invariant, and `git status` isolation, and writes `chunk1/CHUNK1_SYNTHESIS.md`. | `chunk1/gamma_verifier/` | Strictly own dir + `chunk1/CHUNK1_SYNTHESIS.md` |

## Mandatory Handoff Schema (Every Team Delivery)
1. `script.py` — self-contained, runnable, zero warnings under `-W error`, no forbidden packages (`sympy`, `ortools`, `networkx`, `numba`), no GPU access.
2. `results.json` — exact numerical outputs, solver receipts (`status`, `min_dual_eig`, `max_eq_res`, `duality_gap`, Ruiz flag), calibration check results, and explicit `verdict` tags (`PROVED`, `EXACT_NUMERICAL`, `REFUTED`, `OPEN_SIGNAL`, `UNDECIDED`).
3. `REPORT.md` — concise first-principles findings, exact inequalities/obstructions discovered, explicit assumptions checked, and concrete recommended **Chunk 2** micro-problems.
